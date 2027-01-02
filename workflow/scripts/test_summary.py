#!/usr/bin/env python3
"""Generate a summary of test pipeline outputs for validation."""

import gzip
import hashlib
import json
import os
import sys
from pathlib import Path

import pandas as pd

# Subdirectory (under ``clade_founders/`` and ``pcps/``) holding the Spike
# outputs. Since #92, per-gene outputs use the gene symbol verbatim, so this is
# just ``S``. Kept as a named constant so the Spike-pinned summary/validation
# checks are greppable while #108/#109 generalize them over all proteins.
SPIKE_FOUNDER_DIRNAME = "S"


def get_file_stats(filepath):
    """Get basic statistics about a file."""
    if not os.path.exists(filepath):
        return None
    
    # For ``.csv.gz`` every recorded figure is about the *payload*, not the
    # container (#134): ``size`` is the decompressed length and ``checksum`` the
    # decompressed md5. Two reasons. It keeps these values unchanged across the
    # v8 -> v9 rename, so the fixture diff stays honest instead of a wholesale
    # re-baseline that could mask real drift. And a compressed size is an
    # implementation detail of whichever zlib build is installed -- pinning it
    # would turn a routine zlib update into a spurious validation failure.
    is_gzipped_csv = filepath.endswith('.csv.gz')
    if is_gzipped_csv:
        with gzip.open(filepath, 'rb') as f:
            payload = f.read()
        size = len(payload)
    else:
        payload = None
        size = os.path.getsize(filepath)

    stats = {
        'exists': True,
        'size': size,
        'lines': None,
        'checksum': None
    }

    # Get line count for text files. ``.csv.gz`` is decompressed rather than
    # skipped: otherwise the gzipped PCP outputs would silently lose their
    # ``lines`` regression signal, since ``.csv.gz`` does not end in ``.csv``.
    if filepath.endswith('.csv') or filepath.endswith('.txt'):
        with open(filepath, 'r') as f:
            stats['lines'] = sum(1 for _ in f)
    elif is_gzipped_csv:
        stats['lines'] = payload.count(b'\n')

    # Get checksum for small files (by payload size, so the 1MB cutoff means the
    # same thing compressed or not).
    if stats['size'] < 1024 * 1024:  # Less than 1MB
        if is_gzipped_csv:
            stats['checksum'] = hashlib.md5(payload).hexdigest()
        else:
            with open(filepath, 'rb') as f:
                stats['checksum'] = hashlib.md5(f.read()).hexdigest()

    return stats


def summarize_pcps(pcp_file):
    """Get summary statistics from the PCP file."""
    df = pd.read_csv(pcp_file)
    
    summary = {
        'total_pcps': len(df),
        'columns': list(df.columns),
        'num_columns': len(df.columns),
        'unique_child_clades': df['child_clade'].nunique() if 'child_clade' in df else None,
        'unique_parent_clades': df['parent_clade'].nunique() if 'parent_clade' in df else None,
    }
    
    # Sample first few rows (without full data)
    if len(df) > 0:
        summary['first_5_child_nodes'] = df['child_node'].head().tolist() if 'child_node' in df else None
    
    return summary


def summarize_clade_counts(clade_counts_file):
    """Get summary of clade counts."""
    df = pd.read_csv(clade_counts_file)

    return {
        'total_clades': len(df),
        'total_sequences': int(df['count'].sum()),
        'clades_with_adequate_samples': int(df['adequate_sample_counts'].sum()) if 'adequate_sample_counts' in df else None,
        'checksum': hashlib.md5(open(clade_counts_file, 'rb').read()).hexdigest()
    }


def summarize_rates_table(rates_file):
    """Get summary of rates_table.csv."""
    if not os.path.exists(rates_file):
        return None

    df = pd.read_csv(rates_file)

    return {
        'num_rows': len(df),
        'columns': list(df.columns),
        'mut_types': sorted(df['mut_type'].unique().tolist()) if 'mut_type' in df else None,
        'num_motifs': df['motif'].nunique() if 'motif' in df else None,
        'rate_sum': float(df['rate'].sum()) if 'rate' in df else None,
        'checksum': hashlib.md5(open(rates_file, 'rb').read()).hexdigest()
    }


def summarize_clade_founder_nts(founder_nts_file):
    """Get summary of clade_founder_nts.csv."""
    if not os.path.exists(founder_nts_file):
        return None

    df = pd.read_csv(founder_nts_file)

    return {
        'num_rows': len(df),
        'columns': list(df.columns),
        'clades': sorted(df['clade'].unique().tolist()) if 'clade' in df else None,
        'num_sites': df['site'].nunique() if 'site' in df else None,
        'checksum': hashlib.md5(open(founder_nts_file, 'rb').read()).hexdigest()
    }


def summarize_spike_founders(spike_founders_dir):
    """Summarize gene-sliced (spike) founder FASTAs.

    Records per-file md5s so ``validate_test.py`` can compare against the
    canonical cross-version sentinel (see ``SPIKE_19A_SENTINEL_MD5`` in
    ``validate_test.py``).

    NOTE: This test-harness helper stays intentionally Spike-pinned to the
    ``clade_founders/<SPIKE_FOUNDER_DIRNAME>/`` directory as the byte-stable
    regression sentinel, even though the pipeline now emits gene-sliced founders
    for every protein in ``pcp_genes`` (``clade_founders/<gene>/``). Keeping it
    Spike-only is deliberate (see the #94 single-gene-assumption audit); it is
    not a TODO.
    """
    if not os.path.exists(spike_founders_dir):
        return None

    fasta_files = sorted(
        f for f in os.listdir(spike_founders_dir) if f.endswith(".fa")
    )
    summary = {
        "num_files": len(fasta_files),
        "files": fasta_files,
        "checksums": {},
    }
    for fname in fasta_files:
        clade = os.path.splitext(fname)[0]
        path = os.path.join(spike_founders_dir, fname)
        with open(path, "rb") as f:
            summary["checksums"][clade] = hashlib.md5(f.read()).hexdigest()
    return summary


def _decompressed_md5(path):
    """md5 of a ``.csv.gz``'s *decompressed* bytes (#134).

    The DASM-ready md5s are cross-implementation sentinels against
    ``dasm2.preprocess_command.preprocess``, which writes plain CSV, so they
    have to be taken on the payload rather than the container. Hashing the
    compressed file would also be unstable for a second, independent reason:
    pandas sets the gzip FNAME flag, so the bytes embed the output filename.
    """
    with gzip.open(path, "rb") as handle:
        return hashlib.md5(handle.read()).hexdigest()


def _strip_csv_gz(filename):
    """``21J_pcps_dasm_ready.csv.gz`` -> ``21J_pcps_dasm_ready``.

    ``os.path.splitext`` alone would leave a trailing ``.csv``, silently
    changing the per-clade checksum *keys* and so making every clade read as
    missing rather than mismatched.
    """
    for suffix in (".csv.gz", ".csv"):
        if filename.endswith(suffix):
            return filename[: -len(suffix)]
    return os.path.splitext(filename)[0]


def _dasm_ready_content_md5(path):
    """md5 of a dasm-ready table with the node-name columns dropped.

    See ``validate_test.py::DASM_READY_ALL_SENTINEL_MD5``. Reproduce with::

        import pandas as pd, hashlib, io
        d = pd.read_csv(path).drop(columns=["parent_name", "child_name"])
        buf = io.StringIO()
        d.to_csv(buf, index=False, lineterminator="\n")
        hashlib.md5(buf.getvalue().encode()).hexdigest()
    """
    import io

    frame = pd.read_csv(path)
    frame = frame.drop(
        columns=[c for c in ("parent_name", "child_name") if c in frame.columns]
    )
    buf = io.StringIO()
    frame.to_csv(buf, index=False, lineterminator="\n")
    return hashlib.md5(buf.getvalue().encode()).hexdigest()


def summarize_dasm_ready_pcps(pcps_dir):
    """Summarize the DASM-ready PCP outputs (#80).

    Records md5s for the aggregate plus a quick check on the ``in_train``
    column. Asserts are deferred to ``validate_test.py``. Two md5s: the raw
    decompressed stream, a tripwire for any change at all, and a
    node-name-independent content hash, which is what the cross-implementation
    sentinel pins. The per-clade tier was retired in v14 (#169); the listing
    below stays so a reappearing file is reported rather than ignored.

    Since #134 these are ``.csv.gz``, and the md5s are over the decompressed
    stream -- see ``_decompressed_md5``.
    """
    if not os.path.exists(pcps_dir):
        return None

    aggregate = os.path.join(pcps_dir, "all_pcps_dasm_ready.csv.gz")
    if not os.path.exists(aggregate):
        return None

    agg_df = pd.read_csv(aggregate)
    per_clade_files = sorted(
        f for f in os.listdir(pcps_dir)
        if f.endswith("_pcps_dasm_ready.csv.gz") and not f.startswith("all_")
    )

    # Compute n_train / n_val via bool-equality (not ~) so a hypothetical
    # NaN in ``in_train`` surfaces as a count mismatch rather than a
    # TypeError; the empty-input path in curate_pcps_for_dasm.py writes a
    # header-only file so this branch may see zero rows.
    has_in_train = "in_train" in agg_df.columns
    n_train = int((agg_df["in_train"] == True).sum()) if has_in_train else None
    n_val = int((agg_df["in_train"] == False).sum()) if has_in_train else None

    summary = {
        "aggregate": {
            "num_rows": len(agg_df),
            "columns": list(agg_df.columns),
            "has_in_train": has_in_train,
            "n_train": n_train,
            "n_val": n_val,
            "checksum": _decompressed_md5(aggregate),
            # Node-name-independent content hash, which is what the
            # cross-implementation sentinel pins (#169). ``parent_name`` and
            # ``child_name`` are an artefact of which extraction numbered the
            # nodes -- the whole-tree pass numbers them differently from the
            # retired per-clade one -- while the claim being checked is about
            # filters 1-5 and the train/val RNG, which touch neither column.
            # Row order is *not* canonicalised: it is part of the claim,
            # because the train/val split is positional.
            "content_checksum": _dasm_ready_content_md5(aggregate),
        },
        "per_clade_files": per_clade_files,
        "per_clade_checksums": {
            _strip_csv_gz(f): _decompressed_md5(os.path.join(pcps_dir, f))
            for f in per_clade_files
        },
    }
    return summary


def summarize_aamut_fitness(aamut_fitness_dir):
    """Get summary of aamut_fitness outputs."""
    if not os.path.exists(aamut_fitness_dir):
        return None

    all_fitness_file = os.path.join(aamut_fitness_dir, 'all_aamut_fitness.csv')
    if not os.path.exists(all_fitness_file):
        return None

    df = pd.read_csv(all_fitness_file)

    # List per-clade files
    clade_files = [f for f in os.listdir(aamut_fitness_dir)
                   if f.endswith('_aamut_fitness.csv') and f != 'all_aamut_fitness.csv']

    summary = {
        'num_rows': len(df),
        'columns': list(df.columns),
        'clade_files': sorted(clade_files),
        'num_clade_files': len(clade_files),
    }

    # Add numerical summaries for key columns
    if 'expected_count' in df.columns:
        summary['expected_count_sum'] = float(df['expected_count'].sum())
    if 'actual_count' in df.columns:
        summary['actual_count_sum'] = float(df['actual_count'].sum())
    # The two v6 delta-fitness columns (#89): the primary pseudocount log-ratio
    # (delta_fitness_ratio) and the Bayesian estimate (delta_fitness_bayesian).
    # Both are GLM-derived -> loose tolerance in validate_test.py.
    if 'delta_fitness_ratio' in df.columns:
        summary['delta_fitness_ratio_sum'] = float(df['delta_fitness_ratio'].sum())
    if 'delta_fitness_bayesian' in df.columns:
        summary['delta_fitness_bayesian_sum'] = float(df['delta_fitness_bayesian'].sum())

    # Add checksum for the aggregated file
    summary['checksum'] = hashlib.md5(open(all_fitness_file, 'rb').read()).hexdigest()

    return summary


def main(results_dir):
    """Generate test summary for the given results directory."""
    results_path = Path(results_dir)
    mat_path = results_path / "mat"
    pcps_path = results_path / "pcps"
    # Spike PCP/DASM outputs live under pcps/S/ since #92 (per-gene layout).
    spike_pcps_path = pcps_path / SPIKE_FOUNDER_DIRNAME

    summary = {
        'results_directory': str(results_path),
        'files': {},
        'pcp_summary': None,
        'clade_counts_summary': None,
        'rates_table_summary': None,
        'clade_founder_nts_summary': None,
        'spike_founders_summary': None,
        'dasm_ready_pcps_summary': None,
        'aamut_fitness_summary': None
    }

    # Check key output files
    key_files = [
        spike_pcps_path / "all_pcps.csv.gz",
        mat_path / "clade_counts.csv",
        mat_path / "filtered_metadata.tsv.gz",
        mat_path / "filtered_tree_raw.pb"
    ]

    for filepath in key_files:
        summary['files'][str(filepath)] = get_file_stats(str(filepath))

    # Get PCP summary
    pcp_file = spike_pcps_path / "all_pcps.csv.gz"
    if pcp_file.exists():
        summary['pcp_summary'] = summarize_pcps(str(pcp_file))

    # Get clade counts summary
    clade_counts_file = mat_path / "clade_counts.csv"
    if clade_counts_file.exists():
        summary['clade_counts_summary'] = summarize_clade_counts(str(clade_counts_file))

    # Count clade-specific files
    clades_dir = mat_path / "clades"
    if clades_dir.exists():
        clade_files = list(clades_dir.glob("*_samples.txt"))
        summary['num_clade_sample_files'] = len(clade_files)

        # Check if all clades have non-empty sample files
        empty_clade_files = []
        for clade_file in clade_files:
            if os.path.getsize(clade_file) == 0:
                empty_clade_files.append(clade_file.name)
        summary['empty_clade_files'] = empty_clade_files

    # Get rates table summary
    rates_file = results_path / "rates_table.csv"
    summary['rates_table_summary'] = summarize_rates_table(str(rates_file))

    # Get clade founder nucleotides summary
    founder_nts_file = results_path / "clade_founder_nts.csv"
    summary['clade_founder_nts_summary'] = summarize_clade_founder_nts(str(founder_nts_file))

    # Get gene-sliced (spike) founder summary
    spike_founders_dir = results_path / "clade_founders" / SPIKE_FOUNDER_DIRNAME
    summary['spike_founders_summary'] = summarize_spike_founders(str(spike_founders_dir))

    # Get DASM-ready PCP summary (#80); Spike outputs live under pcps/S/.
    summary['dasm_ready_pcps_summary'] = summarize_dasm_ready_pcps(str(spike_pcps_path))

    # Get amino acid fitness summary
    aamut_fitness_dir = results_path / "aamut_fitness"
    summary['aamut_fitness_summary'] = summarize_aamut_fitness(str(aamut_fitness_dir))

    # Print summary in readable format
    print(json.dumps(summary, indent=2))

    return summary


if __name__ == "__main__":
    if len(sys.argv) != 2:
        print("Usage: python test_summary.py <results_directory>")
        sys.exit(1)
    
    main(sys.argv[1])