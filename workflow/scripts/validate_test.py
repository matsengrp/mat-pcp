#!/usr/bin/env python3
"""Validate test pipeline outputs against expected results."""

import filecmp
import glob
import json
import math
import os
import re
import sys
from pathlib import Path

def clade_code(label):
    """The bare Nextstrain code in a clade label, or None.

    ``matUtils extract -C`` spells a clade as ``20H (Beta)`` while
    ``clade_founder_nts.csv`` holds ``20H``; on the production tree 49 of 58
    labels carry a suffix and only 9 match a founder code exactly. Comparing
    the raw field against a founder code therefore skips most of the roster,
    which is how the root check below was silently covering 9 of 56 clades --
    and the test fixture's clades are all bare, so CI could not show it.
    Normalize through here rather than restating the pattern.
    """
    m = re.match(r"^([0-9]{2}[A-Z])( |$)", str(label))
    return m.group(1) if m else None


# Cross-version integrity sentinel for the gene-sliced 19A spike founder.
# 19A spike is byte-stable across SARS-CoV-2 mat-pcp cutoff dates because the
# Wuhan-Hu-1 reference founder for clade 19A doesn't change between runs.
# A mismatch here means either the slice math drifted, the reference FASTA
# changed, or the FASTA writer's header/wrap convention changed.
SPIKE_19A_SENTINEL_MD5 = "b948f2a1f20edbce64cfff1dc540c119"

# Cross-implementation byte-equivalence sentinel for the DASM-ready PCP output
# on the test dataset (#80). This md5 comes from running the reference
# implementation in ``dasm2.preprocess_command.preprocess`` (the same
# function that ``data-central/scripts/filter_viral_pcps.sh`` invokes) on
# the test pipeline's ``all_pcps.csv`` + the then-current
# ``S_codon_sites_to_mask.txt``, with the canonical seeds. A mismatch here
# means either the filter logic drifted from dasm2 or the train/val RNG call
# sequence changed.
#
# **What it covers narrowed at #158, and the value did not move.** dasm2's own
# masking is still codon-granular, so where a masked codon holds an unmasked
# mutated nucleotide the two implementations now deliberately disagree. The
# claim is therefore filters 1-5 plus the train/val RNG, not all six. The
# sentinel is unchanged because it never exercised filter 6 in either
# implementation: ``summarize_dasm_ready_pcps`` runs only on ``pcps/S/``
# (``test_summary.py``), where the codon filter dropped 0 of 8 valid PCPs, and
# the nucleotide filter drops the same 0. Do NOT re-baseline it on the strength
# of #158 -- a moved value would mean something else changed.
#
# Since #134 our side is gzipped while the reference writes plain CSV, so
# ``test_summary.py`` takes these md5s over the **decompressed** stream
# (``_decompressed_md5``). The sentinel value is therefore *unchanged* by
# compression -- which is the point: it still compares payload to payload. Do
# not re-baseline it to a compressed-file md5. That would silently retire the
# cross-implementation check, and it would not even be stable, since pandas
# embeds the output filename in the gzip header (FNAME) and, unless
# ``mtime=0`` is passed, the write time as well.
#
# **v14 (#169) re-pinned this once, to a node-name-independent hash.** The
# value was ``5e538bd088e676b485a11a04745221e9`` over the whole decompressed
# stream. #169 extracts PCPs from one whole tree per unit instead of one
# subtree per clade, and an extraction numbers its own nodes, so
# ``parent_name``/``child_name`` changed while nothing else did. That was
# verified rather than assumed: the pre-#169 pipeline was rebuilt at commit
# ``0094d68`` and its output compared column by column against the new one.
# ``clade``, ``parent``, ``child``, ``branch_length`` and ``in_train`` are
# identical, the same row is held out, and row order is unchanged -- only the
# two name columns differ, and the old build reproduces the old value exactly.
# The sentinel now pins ``content_checksum``, which drops those two columns,
# so it survives a renumbering instead of breaking on one. Row order is still
# part of what it pins, because the train/val split is positional. The claim
# is unchanged: filters 1-5 plus the train/val RNG match ``dasm2 preprocess``.
# Do NOT re-baseline it for any other reason.
DASM_READY_ALL_SENTINEL_MD5 = "cf132e1befe389a11eaadef5658e482c"


def is_close(actual, expected, rel_tol=1e-6, abs_tol=1e-9):
    """Check if two floats are close within tolerance."""
    if expected == 0:
        return abs(actual) <= abs_tol
    return abs(actual - expected) <= max(rel_tol * abs(expected), abs_tol)


def load_json(filepath):
    """Load JSON from file."""
    with open(filepath, 'r') as f:
        return json.load(f)


def compare_summaries(actual, expected):
    """Compare actual and expected summaries, returning differences."""
    differences = []

    # Check total PCPs
    if actual['pcp_summary']['total_pcps'] != expected['pcp_summary']['total_pcps']:
        differences.append(
            f"PCP count mismatch: expected {expected['pcp_summary']['total_pcps']}, "
            f"got {actual['pcp_summary']['total_pcps']}"
        )

    # Check columns
    actual_cols = set(actual['pcp_summary']['columns'])
    expected_cols = set(expected['pcp_summary']['columns'])
    if actual_cols != expected_cols:
        differences.append(
            f"Column mismatch: missing {expected_cols - actual_cols}, "
            f"extra {actual_cols - expected_cols}"
        )

    # Check clade counts
    if actual['clade_counts_summary']['total_clades'] != expected['clade_counts_summary']['total_clades']:
        differences.append(
            f"Clade count mismatch: expected {expected['clade_counts_summary']['total_clades']}, "
            f"got {actual['clade_counts_summary']['total_clades']}"
        )

    # Check total sequences
    if actual['clade_counts_summary']['total_sequences'] != expected['clade_counts_summary']['total_sequences']:
        differences.append(
            f"Total sequence count mismatch: expected {expected['clade_counts_summary']['total_sequences']}, "
            f"got {actual['clade_counts_summary']['total_sequences']}"
        )

    # Check clade counts checksum
    if actual['clade_counts_summary']['checksum'] != expected['clade_counts_summary']['checksum']:
        differences.append("Clade counts file has changed (checksum mismatch)")

    # Check for empty clade files
    if len(actual.get('empty_clade_files', [])) > 0:
        differences.append(f"Found empty clade files: {actual['empty_clade_files']}")

    # Check file existence (normalize paths by removing directory prefix)
    def normalize_path(path):
        """Strip the results directory prefix to compare relative paths."""
        # Remove results/test_data or results/test_data_v1 etc prefix
        return re.sub(r'^results/test_data[^/]*/', '', path)

    expected_normalized = {normalize_path(k): v for k, v in expected['files'].items()}
    actual_normalized = {normalize_path(k): v for k, v in actual['files'].items()}

    for filepath_norm, stats in expected_normalized.items():
        if filepath_norm not in actual_normalized:
            differences.append(f"Missing expected file: {filepath_norm}")
        elif actual_normalized[filepath_norm] is None:
            differences.append(f"Expected file does not exist: {filepath_norm}")

    # Check rates_table.csv
    if expected.get('rates_table_summary'):
        if not actual.get('rates_table_summary'):
            differences.append("rates_table.csv summary missing")
        else:
            exp_rates = expected['rates_table_summary']
            act_rates = actual['rates_table_summary']

            if act_rates['num_rows'] != exp_rates['num_rows']:
                differences.append(
                    f"rates_table row count mismatch: expected {exp_rates['num_rows']}, "
                    f"got {act_rates['num_rows']}"
                )
            if set(act_rates.get('mut_types', [])) != set(exp_rates.get('mut_types', [])):
                differences.append(
                    f"rates_table mutation types mismatch: expected {exp_rates['mut_types']}, "
                    f"got {act_rates['mut_types']}"
                )
            if act_rates.get('num_motifs') != exp_rates.get('num_motifs'):
                differences.append(
                    f"rates_table motif count mismatch: expected {exp_rates['num_motifs']}, "
                    f"got {act_rates['num_motifs']}"
                )
            # Check rate_sum with floating-point tolerance
            if 'rate_sum' in exp_rates and 'rate_sum' in act_rates:
                if not is_close(act_rates['rate_sum'], exp_rates['rate_sum'], rel_tol=1e-6):
                    differences.append(
                        f"rates_table rate_sum mismatch: expected {exp_rates['rate_sum']}, "
                        f"got {act_rates['rate_sum']}"
                    )

    # Check clade_founder_nts.csv
    if expected.get('clade_founder_nts_summary'):
        if not actual.get('clade_founder_nts_summary'):
            differences.append("clade_founder_nts.csv summary missing")
        else:
            exp_nts = expected['clade_founder_nts_summary']
            act_nts = actual['clade_founder_nts_summary']

            if act_nts['num_rows'] != exp_nts['num_rows']:
                differences.append(
                    f"clade_founder_nts row count mismatch: expected {exp_nts['num_rows']}, "
                    f"got {act_nts['num_rows']}"
                )
            if set(act_nts.get('clades', [])) != set(exp_nts.get('clades', [])):
                differences.append(
                    f"clade_founder_nts clades mismatch: expected {exp_nts['clades']}, "
                    f"got {act_nts['clades']}"
                )
            if act_nts['checksum'] != exp_nts['checksum']:
                differences.append("clade_founder_nts.csv has changed (checksum mismatch)")

    # Check gene-sliced (spike) founder FASTAs, including the cross-version
    # 19A integrity sentinel (see module-level ``SPIKE_19A_SENTINEL_MD5``).
    if expected.get('spike_founders_summary'):
        if not actual.get('spike_founders_summary'):
            differences.append("spike_founders_summary missing")
        else:
            exp_spike = expected['spike_founders_summary']
            act_spike = actual['spike_founders_summary']

            if act_spike.get('num_files') != exp_spike.get('num_files'):
                differences.append(
                    f"spike_founders file count mismatch: expected "
                    f"{exp_spike.get('num_files')}, got {act_spike.get('num_files')}"
                )
            if set(act_spike.get('files', [])) != set(exp_spike.get('files', [])):
                differences.append(
                    f"spike_founders files mismatch: expected "
                    f"{exp_spike.get('files')}, got {act_spike.get('files')}"
                )
            for clade, exp_md5 in exp_spike.get('checksums', {}).items():
                act_md5 = act_spike.get('checksums', {}).get(clade)
                if act_md5 != exp_md5:
                    differences.append(
                        f"spike_founders {clade} md5 mismatch: expected "
                        f"{exp_md5}, got {act_md5}"
                    )

            # Hard-coded cross-version sentinel: 19A spike slice must match
            # the canonical Wuhan-Hu-1 reference checksum.
            act_19a = act_spike.get('checksums', {}).get('19A')
            if act_19a and act_19a != SPIKE_19A_SENTINEL_MD5:
                differences.append(
                    f"19A spike sentinel md5 mismatch: expected "
                    f"{SPIKE_19A_SENTINEL_MD5}, got {act_19a}"
                )

    # Check DASM-ready PCP outputs (#80), including byte-equivalence sentinel
    # against the dasm2 reference implementation.
    if expected.get('dasm_ready_pcps_summary'):
        if not actual.get('dasm_ready_pcps_summary'):
            differences.append("dasm_ready_pcps_summary missing")
        else:
            exp_dasm = expected['dasm_ready_pcps_summary']
            act_dasm = actual['dasm_ready_pcps_summary']

            exp_agg = exp_dasm.get('aggregate', {})
            act_agg = act_dasm.get('aggregate', {})

            if act_agg.get('num_rows') != exp_agg.get('num_rows'):
                differences.append(
                    f"dasm_ready aggregate row count mismatch: expected "
                    f"{exp_agg.get('num_rows')}, got {act_agg.get('num_rows')}"
                )
            if not act_agg.get('has_in_train'):
                differences.append("dasm_ready aggregate missing in_train column")
            if act_agg.get('n_train') != exp_agg.get('n_train'):
                differences.append(
                    f"dasm_ready aggregate n_train mismatch: expected "
                    f"{exp_agg.get('n_train')}, got {act_agg.get('n_train')}"
                )
            # n_val asserted separately so a split bug that flips
            # membership without changing total count is caught even if
            # row count and n_train both happen to match.
            if act_agg.get('n_val') != exp_agg.get('n_val'):
                differences.append(
                    f"dasm_ready aggregate n_val mismatch: expected "
                    f"{exp_agg.get('n_val')}, got {act_agg.get('n_val')}"
                )
            if act_agg.get('checksum') != exp_agg.get('checksum'):
                differences.append(
                    f"dasm_ready aggregate md5 mismatch: expected "
                    f"{exp_agg.get('checksum')}, got {act_agg.get('checksum')}"
                )

            # Hard-coded cross-implementation sentinel: the aggregate md5
            # must equal the dasm2 reference output (proves byte-equivalence
            # to filter_viral_pcps.sh). Taken on the decompressed stream since
            # #134, so the expected value is unchanged by compression.
            act_content = act_agg.get('content_checksum')
            if act_content and act_content != DASM_READY_ALL_SENTINEL_MD5:
                differences.append(
                    f"dasm_ready aggregate sentinel md5 mismatch: expected "
                    f"{DASM_READY_ALL_SENTINEL_MD5}, got {act_content}"
                )
            elif not act_content:
                differences.append(
                    "dasm_ready aggregate has no content_checksum; the "
                    "cross-implementation sentinel cannot be checked"
                )

            # #169 retired the per-clade dasm-ready tier, so the assertion
            # inverts: these files must NOT exist. Their checksums are gone
            # from the fixture; any that reappear mean a rule was restored.
            stale = act_dasm.get('per_clade_checksums', {})
            if stale:
                differences.append(
                    f"per-clade dasm_ready files still produced: "
                    f"{sorted(stale)} -- #169 retired that tier"
                )

    # Check aamut_fitness outputs
    if expected.get('aamut_fitness_summary'):
        if not actual.get('aamut_fitness_summary'):
            differences.append("aamut_fitness summary missing")
        else:
            exp_aa = expected['aamut_fitness_summary']
            act_aa = actual['aamut_fitness_summary']

            if act_aa['num_rows'] != exp_aa['num_rows']:
                differences.append(
                    f"aamut_fitness row count mismatch: expected {exp_aa['num_rows']}, "
                    f"got {act_aa['num_rows']}"
                )
            if act_aa['num_clade_files'] != exp_aa['num_clade_files']:
                differences.append(
                    f"aamut_fitness clade file count mismatch: expected {exp_aa['num_clade_files']}, "
                    f"got {act_aa['num_clade_files']}"
                )
            if set(act_aa.get('clade_files', [])) != set(exp_aa.get('clade_files', [])):
                differences.append(
                    f"aamut_fitness clade files mismatch: expected {exp_aa['clade_files']}, "
                    f"got {act_aa['clade_files']}"
                )

            # Check numerical sums with appropriate tolerances
            # Integer-like sums (actual_count) use tight tolerance
            for key in ['actual_count_sum']:
                if key in exp_aa and key in act_aa:
                    if not is_close(act_aa[key], exp_aa[key], rel_tol=1e-6):
                        differences.append(
                            f"aamut_fitness {key} mismatch: expected {exp_aa[key]}, "
                            f"got {act_aa[key]}"
                        )
            # Floating-point sums can vary more across platforms, use looser tolerance
            for key in ['expected_count_sum', 'delta_fitness_ratio_sum',
                        'delta_fitness_bayesian_sum']:
                if key in exp_aa and key in act_aa:
                    if not is_close(act_aa[key], exp_aa[key], rel_tol=0.01):
                        rel_diff = (
                            abs(act_aa[key] - exp_aa[key]) / abs(exp_aa[key])
                            if exp_aa[key] else float('inf')
                        )
                        differences.append(
                            f"aamut_fitness {key} mismatch: expected {exp_aa[key]}, "
                            f"got {act_aa[key]} (rel_diff={rel_diff:.4f})"
                        )

    return differences


def validate_root_to_tip_cloud(output_dir):
    """The RTT cloud, the report row and the figure all describe the same regression.

    The scatter (#146) exists because ``chronumental_qc``'s aggregate check divides
    by chronumental's pre-fit root-to-tip slope, and that slope is the only
    *independent* reference in the QC. Three things a run can check that the unit
    tests cannot, because they are cross-*file* properties:

    1. ``node_dates_qc.tsv``'s ``root_to_tip_regression`` slope equals a
       recomputation from ``node_dates_rtt.csv``. The figure recomputes from that
       CSV too, so this is what makes "the figure cannot disagree with the report"
       an assertion rather than a design intention.
    2. The cloud's tips reconcile with the tips in ``node_dates_residuals.csv``.
       Both are the day-resolution set, and the cloud additionally requires the
       strain to be a node in *this* tree -- so the cloud may be smaller, never
       larger. A silently *larger* cloud would mean the strain->node mapping is
       matching something it should not.
    3. Divergence is non-negative and its own maximum is plausible. A negative
       value means the accumulation ran the wrong way down the tree, which the
       scatter would render as a mirrored cloud that still looks like a cloud.

    Deliberately **not** asserted: that the recomputed slope equals chronumental's
    logged one. The two regressions run over different tip sets (see
    ``node_date_qc.root_to_tip_histogram``), so equality is false in general -- the
    report states both and flags only a gross gap. It happens to hold to 0.1% on the
    test data, where every tip is day-resolution, and reading that as a guarantee is
    what would make this check fail on the production trees.
    """
    import pandas as pd

    cloud_path = os.path.join(output_dir, "mat", "node_dates_rtt.csv")
    report_path = os.path.join(output_dir, "mat", "node_dates_qc.tsv")
    plot_path = os.path.join(output_dir, "mat", "node_dates_rtt_scatter.png")
    if not os.path.exists(cloud_path):
        return [], f"SKIPPED: no {cloud_path}"

    differences = []
    cloud = pd.read_csv(cloud_path, parse_dates=["observed_date"])
    if not os.path.exists(plot_path) or os.path.getsize(plot_path) == 0:
        differences.append(
            f"root-to-tip: {plot_path} is missing or empty, so the cloud was "
            f"computed but never rendered"
        )

    if cloud.empty:
        # Legitimate only if there were no day-resolution tips at all.
        return differences, "root-to-tip: cloud is empty (no day-resolution tips)"

    if (cloud["rtt_mutations"] < 0).any():
        differences.append(
            f"root-to-tip: {int((cloud['rtt_mutations'] < 0).sum())} cell(s) have "
            f"negative divergence, which means the path accumulation ran the wrong "
            f"way; the scatter would still look like a cloud"
        )
    if (cloud["n_tips"] < 1).any():
        differences.append("root-to-tip: a cell holds fewer than 1 tip")

    n_cloud_tips = int(cloud["n_tips"].sum())
    residuals_path = os.path.join(output_dir, "mat", "node_dates_residuals.csv")
    if os.path.exists(residuals_path):
        n_residual_tips = sum(1 for _ in open(residuals_path)) - 1
        if n_cloud_tips > n_residual_tips:
            differences.append(
                f"root-to-tip: the cloud holds {n_cloud_tips} tips but only "
                f"{n_residual_tips} day-resolution tips exist; it can be smaller "
                f"(strains absent from this tree) but never larger"
            )

    # The report's own number, against a recomputation from the file it names.
    slope_reported = None
    if os.path.exists(report_path):
        report = pd.read_csv(report_path, sep="\t")
        row = report[report["check"] == "root_to_tip_regression"]
        if row.empty:
            differences.append(
                f"root-to-tip: no root_to_tip_regression row in {report_path}"
            )
        else:
            match = re.search(
                r"recomputed slope ([-\d.]+) subs/yr", str(row.iloc[0]["detail"])
            )
            if not match:
                differences.append(
                    f"root-to-tip: could not read the slope out of the report "
                    f"detail: {row.iloc[0]['detail']!r}"
                )
            else:
                slope_reported = float(match.group(1))

    if slope_reported is not None:
        qc = _load_node_date_qc_module()
        days = cloud["observed_date"].to_numpy(dtype="datetime64[D]").astype("float64")
        recomputed = qc.weighted_linregress(
            days,
            cloud["rtt_mutations"].to_numpy(dtype="float64"),
            cloud["n_tips"].to_numpy(dtype="float64"),
        )
        if recomputed["slope"] is None:
            differences.append(
                "root-to-tip: the cloud gives no slope but the report printed one"
            )
        else:
            per_year = recomputed["slope"] * qc.DAYS_PER_YEAR
            # The report rounds to 2 dp, so compare at that resolution.
            if abs(per_year - slope_reported) > 0.02:
                differences.append(
                    f"root-to-tip: the report says {slope_reported} subs/yr but "
                    f"{os.path.basename(cloud_path)} gives {per_year:.2f}. The "
                    f"figure regresses this same file, so the report and the "
                    f"figure are describing different regressions."
                )

    # 4. The figure's anchor for the fitted-clock line, against the root date the
    #    report states. Same script writes both, but they are read by different
    #    audiences -- the sidecar by the plot, the report by a person -- so a
    #    divergence would anchor the model-implied line somewhere nobody can see,
    #    and the line would still look like a line.
    anchor_path = os.path.join(output_dir, "mat", "node_dates_rtt_anchor.csv")
    anchor_note = "no anchor sidecar"
    if not os.path.exists(anchor_path):
        differences.append(
            f"root-to-tip: {anchor_path} is missing, so the fitted-clock line has "
            f"no root to start from"
        )
    else:
        anchor = pd.read_csv(anchor_path)
        if len(anchor) != 1:
            differences.append(
                f"root-to-tip: {anchor_path} holds {len(anchor)} rows, expected "
                f"exactly 1 (one root)"
            )
        else:
            anchor_date = pd.to_datetime(anchor["root_fitted_date"].iloc[0])
            anchor_note = f"anchor {anchor_date.date() if pd.notna(anchor_date) else 'blank'}"
            if os.path.exists(report_path):
                root_row = report[report["check"] == "root_date_plausible"]
                match = re.search(
                    r"dated (\d{4}-\d{2}-\d{2})", str(root_row.iloc[0]["detail"])
                ) if not root_row.empty else None
                if match and pd.notna(anchor_date):
                    if str(anchor_date.date()) != match.group(1):
                        differences.append(
                            f"root-to-tip: the anchor sidecar says the root is dated "
                            f"{anchor_date.date()} but check 7 reported "
                            f"{match.group(1)}; the figure's fitted-clock line is "
                            f"anchored somewhere the report does not describe"
                        )
            if pd.notna(anchor_date):
                # The root cannot postdate the earliest sample beneath it, so its
                # anchor sits at or left of the cloud. Inside the cloud would make
                # the model-implied line start partway up the y-axis at zero
                # divergence, which is not a rendering problem but a dating one.
                earliest = cloud["observed_date"].min()
                if anchor_date.normalize() > earliest:
                    differences.append(
                        f"root-to-tip: the root is dated {anchor_date.date()}, after "
                        f"the earliest tip in the cloud ({earliest.date()})"
                    )

    return differences, (
        f"root-to-tip cloud: {n_cloud_tips} tips in {len(cloud)} exact cells, "
        f"max divergence {int(cloud['rtt_mutations'].max())}, report slope "
        f"{slope_reported} subs/yr reproduced from the cloud, {anchor_note}"
    )


def _load_node_date_qc_module():
    """Import ``workflow/modules/node_date_qc.py`` by path (no package install)."""
    import importlib.util
    scripts_dir = os.path.dirname(os.path.abspath(__file__))
    module_path = os.path.join(
        os.path.dirname(scripts_dir), "modules", "node_date_qc.py"
    )
    if not os.path.exists(module_path):
        raise ImportError(f"Cannot find module 'node_date_qc' at {module_path}")
    spec = importlib.util.spec_from_file_location("node_date_qc", module_path)
    module = importlib.util.module_from_spec(spec)
    sys.modules["node_date_qc"] = module
    spec.loader.exec_module(module)
    return module


def _load_masking_module():
    """Import ``workflow/modules/masking.py`` by path (no package install).

    Mirrors the established ``load_workflow_module`` helper used by the pipeline
    scripts (e.g. ``aamut_fitness.py``): guards on a missing module file and
    registers the module in ``sys.modules``.
    """
    import importlib.util
    scripts_dir = os.path.dirname(os.path.abspath(__file__))
    module_path = os.path.join(
        os.path.dirname(scripts_dir), "modules", "masking.py"
    )
    if not os.path.exists(module_path):
        raise ImportError(f"Cannot find module 'masking' at {module_path}")
    spec = importlib.util.spec_from_file_location("masking", module_path)
    module = importlib.util.module_from_spec(spec)
    sys.modules["masking"] = module
    spec.loader.exec_module(module)
    return module


def _load_founder_base_fn(output_dir):
    """Build ``founder_nt(clade, site)`` from the run's reference + founders.

    Founder base = the reference nt at the site, overridden by the clade's own
    nucleotide substitutions (Neher primary, Roemer fallback) -- mirroring
    ``clade_founder_fasta.py``. Reads the FASTA by hand so no biopython dep is
    needed. Returns ``None`` if the required run outputs aren't present, and the
    lookup returns ``None`` for clades absent from both founder sources.
    """
    neher_path = os.path.join(output_dir, "clade_founders", "clade_founders_neher.json")
    roemer_path = os.path.join(output_dir, "clade_founders", "clade_founders_roemer.json")
    ref = _read_reference(output_dir)
    if ref is None or not os.path.exists(neher_path):
        return None

    with open(neher_path) as f:
        neher = json.load(f)
    roemer = {}
    if os.path.exists(roemer_path):
        with open(roemer_path) as f:
            roemer = json.load(f)

    def clade_subs(clade):
        info = neher.get(clade)
        if info is not None:
            return info.get("nuc") or info.get("mutations") or info.get("nuc_mutations") or []
        info = roemer.get(clade)
        if info is not None:
            return info.get("nucSubstitutions") or info.get("substitutions") or []
        return None

    def founder_nt(clade, site):
        subs = clade_subs(clade)
        if subs is None or site < 1 or site > len(ref):
            return None
        base = ref[site - 1]
        for mut in subs:
            try:
                pos = int(mut[1:-1])
            except (ValueError, IndexError):
                continue
            if pos == site:
                base = mut[-1]
        return base

    return founder_nt


def validate_usher_mutation_masking(output_dir, yaml_path="data/usher_masked_sites.yaml"):
    """Validate per-clade mutation masking in ``masking.compute_exclusions``.

    The pipeline's test clades (19A/19B/20A) carry no per-clade ``mutations:``
    masks, so ``counts_all.csv`` never exercises that path. This drives
    ``compute_exclusions`` directly against the committed UShER yaml with a
    witness reversion that must be:

      * masked in the clade that lists it (both ``exclude`` and
        ``masked_in_usher``),
      * NOT masked in a clade that lists neither the mutation nor its site
        (proves masking is clade-specific), and
      * masked at the mutation level, not the whole site: a *different*
        destination base at the same site, in the same clade, must stay
        unmasked (proves the mask is directional).

    The witness is chosen so the reversion is a genuine founder-relative grid
    row in *both* clades -- i.e. each clade's founder base at the site equals
    the mutation's "from" base -- so it is a real, countable mutation excluded
    in one clade but not the other, not merely a synthetic row. This requires
    the run's reference + founder outputs under ``output_dir``; if they are
    missing, or no founder-valid witness exists, the check fails (there is no
    weaker fallback).

    Returns ``(differences, summary)`` where ``summary`` describes the witness
    when the check passes (``None`` on failure).
    """
    if not os.path.exists(yaml_path):
        return [f"UShER masked-sites yaml not found at {yaml_path}"], None
    try:
        import pandas as pd
    except ImportError:
        return ["pandas unavailable; cannot validate mutation masking"], None

    masking = _load_masking_module()
    sites, muts = masking.load_usher_masks(yaml_path)

    if not any(muts.values()):
        return (
            [f"No per-clade `mutations:` masks found in {yaml_path}; "
             "mutation-level masking is unverified"],
            None,
        )

    def site_of(mut):
        return int(mut[1:-1])

    founder_nt = _load_founder_base_fn(output_dir)
    if founder_nt is None:
        return (
            [f"Reference/clade-founder outputs not found under {output_dir}; "
             "cannot verify mutation masking (need ref/ref.fa and "
             "clade_founders/clade_founders_neher.json)"],
            None,
        )
    all_clades = sorted(set(sites) | set(muts))

    def find_witness():
        """First founder-valid (clade_A, mut, site, clade_B), sorted for stability.

        clade_A lists the mutation but not its site; clade_B masks neither the
        mutation nor its site; and both clades' founder base at the site equals
        the mutation's "from" base, so the reversion is a real founder-relative
        grid row in each.
        """
        for ca in sorted(muts):
            for mut in sorted(muts[ca]):
                s = site_of(mut)
                frm = mut[0]
                if s in sites.get(ca, set()) or founder_nt(ca, s) != frm:
                    continue
                for cb in all_clades:
                    if cb == ca or mut in muts.get(cb, set()) or s in sites.get(cb, set()):
                        continue
                    if founder_nt(cb, s) != frm:
                        continue
                    return (ca, mut, s, cb)
        return None

    witness = find_witness()
    if witness is None:
        return (
            ["Could not find a founder-valid mutation-mask witness (a reversion "
             "that is a founder-relative grid row in both a clade that masks it "
             "and one that does not); mutation masking unverified"],
            None,
        )

    ca, mut, site, cb = witness
    from_nt, to_nt = mut[0], mut[-1]

    # A different destination base at the same site, avoiding any base that is
    # itself masked for clade_A at that site (in case of multiple reversions).
    masked_tos = {m[-1] for m in muts.get(ca, set()) if site_of(m) == site}
    other_to = next(
        (n for n in "ACGT" if n != from_nt and n not in masked_tos), None
    )

    rows = {
        "clade": [ca, cb],
        "nt_site": [site, site],
        "nt_mutation": [mut, mut],
    }
    if other_to is not None:
        other_mut = f"{from_nt}{site}{other_to}"
        rows["clade"].append(ca)
        rows["nt_site"].append(site)
        rows["nt_mutation"].append(other_mut)

    df = pd.DataFrame(rows)
    # reference_nt="N" disables the (separately-tested) founder->reference
    # reversion path so this check isolates the UShER mutation-mask mechanism.
    df["reference_nt"] = "N"
    exclude, masked = masking.compute_exclusions(
        df,
        sites_to_exclude=[],
        vcf_masked_sites=[],
        usher_clade_sites=sites,
        usher_clade_mutations=muts,
        site_include_range={"start": 266, "end": 29674},
    )
    exclude = [bool(x) for x in exclude]
    masked = [bool(x) for x in masked]

    differences = []
    # Row 0: masked in the clade that lists the mutation.
    if not (exclude[0] and masked[0]):
        differences.append(
            f"mutation mask: {mut} should be masked in {ca} "
            f"(exclude={exclude[0]}, masked_in_usher={masked[0]})"
        )
    # Row 1: not masked in a clade that lists neither the mutation nor its site.
    if exclude[1] or masked[1]:
        differences.append(
            f"mutation mask: {mut} should NOT be masked in {cb} "
            f"(exclude={exclude[1]}, masked_in_usher={masked[1]})"
        )
    # Row 2: a different destination base at the same site must stay unmasked
    # in clade_A (mutation masks are directional, not whole-site).
    if other_to is not None and (exclude[2] or masked[2]):
        differences.append(
            f"mutation mask: {other_mut} should NOT be masked in {ca}; "
            f"per-clade mutation masks must be directional, not whole-site "
            f"(exclude={exclude[2]}, masked_in_usher={masked[2]})"
        )

    summary = None if differences else (
        f"{mut} masked in {ca}, not in {cb} (founder-valid grid row in both)"
    )
    return differences, summary


def validate_usher_site_masking(yaml_path="data/usher_masked_sites.yaml"):
    """Validate per-clade UShER *site* masking in ``compute_exclusions``.

    Complements the mutation-level check: a whole-site mask must apply in the
    clade(s) that list it and not in a clade that does not. Founder identity is
    irrelevant here -- a site mask hits every mutation at the site -- so this
    drives ``compute_exclusions`` with an arbitrary mutation at the witness site
    and asserts the site is excluded (``exclude`` + ``masked_in_usher``) in one
    clade but not another.

    Returns ``(differences, summary)`` (``summary`` is ``None`` on failure).
    """
    if not os.path.exists(yaml_path):
        return [f"UShER masked-sites yaml not found at {yaml_path}"], None
    try:
        import pandas as pd
    except ImportError:
        return ["pandas unavailable; cannot validate site masking"], None

    masking = _load_masking_module()
    sites, muts = masking.load_usher_masks(yaml_path)

    if not any(sites.values()):
        return (
            [f"No per-clade `sites:` masks found in {yaml_path}; "
             "site-level masking is unverified"],
            None,
        )

    RANGE = {"start": 266, "end": 29674}
    all_clades = sorted(set(sites) | set(muts))

    # Witness: a site masked in clade_A but not in clade_B, kept inside the
    # include range so the range filter can't confound clade_B's result.
    witness = None
    for ca in sorted(sites):
        for s in sorted(sites[ca]):
            if not (RANGE["start"] <= s <= RANGE["end"]):
                continue
            for cb in all_clades:
                if cb == ca or s in sites.get(cb, set()):
                    continue
                witness = (ca, s, cb)
                break
            if witness:
                break
        if witness:
            break

    if witness is None:
        return (
            ["Could not find a site masked in one clade but not another; "
             "site masking unverified"],
            None,
        )

    ca, site, cb = witness
    # Any mutation at the site works; pick one that is not itself a mutation
    # mask in either clade so only the site mask can drive exclusion.
    mut = next(
        f"{a}{site}{b}"
        for a in "ACGT" for b in "ACGT"
        if a != b
        and f"{a}{site}{b}" not in muts.get(ca, set())
        and f"{a}{site}{b}" not in muts.get(cb, set())
    )

    df = pd.DataFrame(
        {"clade": [ca, cb], "nt_site": [site, site], "nt_mutation": [mut, mut]}
    )
    # reference_nt="N" disables the founder->reference reversion path so this
    # check isolates the whole-site UShER mask mechanism.
    df["reference_nt"] = "N"
    exclude, masked = masking.compute_exclusions(
        df,
        sites_to_exclude=[],
        vcf_masked_sites=[],
        usher_clade_sites=sites,
        usher_clade_mutations=muts,
        site_include_range=RANGE,
    )
    exclude = [bool(x) for x in exclude]
    masked = [bool(x) for x in masked]

    differences = []
    if not (exclude[0] and masked[0]):
        differences.append(
            f"site mask: site {site} should be masked in {ca} "
            f"(exclude={exclude[0]}, masked_in_usher={masked[0]})"
        )
    if exclude[1] or masked[1]:
        differences.append(
            f"site mask: site {site} should NOT be masked in {cb} "
            f"(exclude={exclude[1]}, masked_in_usher={masked[1]})"
        )

    summary = None if differences else f"site {site} masked in {ca}, not in {cb}"
    return differences, summary


def _read_reference(output_dir):
    """Read the run's reference FASTA (single record) as a plain string."""
    ref_path = os.path.join(output_dir, "ref", "ref.fa")
    if not os.path.exists(ref_path):
        return None
    seq = []
    with open(ref_path) as f:
        for line in f:
            if not line.startswith(">"):
                seq.append(line.strip())
    return "".join(seq)


def validate_reversion_masking(output_dir):
    """Every founder->reference reversion in counts_all.csv must be excluded.

    A reversion is a grid row whose destination base equals the reference base
    at that site (``nt_mutation[-1] == reference_nt``). Checked against the real
    ``counts_all.csv`` (the test clades DO have clade-defining sites, e.g. 20A,
    so reversions are present). Also guards against vacuity (not every row is
    excluded, and reversions actually exist).
    """
    import pandas as pd

    counts_path = os.path.join(output_dir, "counts_all.csv")
    if not os.path.exists(counts_path):
        return [f"counts_all.csv not found under {output_dir}"], None
    ref = _read_reference(output_dir)
    if ref is None:
        return [f"ref/ref.fa not found under {output_dir}"], None

    df = pd.read_csv(counts_path)
    ref_nt = df["nt_site"].map(lambda s: ref[int(s) - 1])
    is_reversion = df["nt_mutation"].str[-1] == ref_nt
    n_rev = int(is_reversion.sum())
    if n_rev == 0:
        return ["no founder->reference reversion rows in counts_all.csv; "
                "reversion masking unverified"], None

    excluded = df["exclude"] == True  # noqa: E712
    leaked = df[is_reversion & ~excluded]
    differences = []
    if len(leaked):
        ex = leaked.iloc[0]
        differences.append(
            f"reversion masking: {len(leaked)} founder->reference reversion "
            f"row(s) are not excluded (e.g. clade {ex['clade']} {ex['nt_mutation']})"
        )
    if bool(excluded.all()):
        differences.append("reversion check is vacuous: every counts_all.csv row is excluded")

    summary = None if differences else (
        f"{n_rev} founder->reference reversion rows, all exclude=True"
    )
    return differences, summary


def validate_global_mask_all_clades(output_dir):
    """Every PCP gene's nucleotide mask equals the sites excluded in ALL clades.

    The independent re-derivation of *which* sites are masked, kept from the
    v12 ``validate_spike_mask_all_clades`` and fanned over every gene rather
    than hardcoded to S. It re-derives the expected set from
    ``counts_all.csv``'s all-clades rule -- a ``nt_site`` qualifies iff every
    row at it has ``exclude == True`` -- which reaches that flag through
    ``masking.compute_exclusions``, not through
    ``masking.global_masked_site_reasons``. So a regression to per-clade
    masking, which would add clade-specific sites, still fails here.

    **Compared in genomic coordinates, deliberately.** The obvious alternative
    is to assert the emitted ``nt_index`` set equals
    ``genomic_to_pcp_indices(blocks, s)`` over the expected sites, but that
    needs the CDS inversion -- either re-implemented here, which is the second
    implementation ``validate_masked_nt_sites`` refuses on principle, or called
    from the same module the rule calls, which checks the inversion against
    itself. ``nt_site`` needs no inversion, and the index side is covered
    twice over in ``validate_masked_nt_sites``: against the founder slice
    length, and against ``censored_mutations.csv``'s independently produced
    indices for every shared site.

    **One direction is universal and the other is not, and the difference is
    #133.** Every emitted site must be all-clades-excluded in the count table:
    that holds for any gene and is checked for all of them. The converse --
    that no all-clades-excluded site of the gene is missing from the mask --
    needs to know which grid rows belong to the gene, and a gene reaching
    ``pcp_genes`` only through ``pcp_gene_cds_blocks`` (ORF1b) never appears in
    ``counts_all.csv``'s GTF-derived ``gene`` column at all. Filtering on the
    name there matched zero rows, which is exactly how ORF1b shipped an empty
    codon mask at exit 0 in #133 -- so a validator that quietly took an empty
    expectation as agreement would repeat that defect in the checker. Genes
    where the converse could not run are named in the summary.
    """
    import pandas as pd

    counts_path = os.path.join(output_dir, "counts_all.csv")
    pcps_root = os.path.join(output_dir, "pcps")
    if not os.path.exists(counts_path):
        return [f"counts_all.csv not found under {output_dir}"], None
    if not os.path.isdir(pcps_root):
        return [], f"SKIPPED: no {pcps_root}, so no nucleotide masks to check"

    genes = sorted(
        name for name in os.listdir(pcps_root)
        if os.path.isfile(os.path.join(pcps_root, name, "masked_nt_sites.csv"))
    )
    if not genes:
        return [], f"SKIPPED: no masked_nt_sites.csv under {pcps_root}"

    df = pd.read_csv(counts_path, usecols=["nt_site", "gene", "exclude"])
    all_excluded = (df["exclude"] == True).groupby(  # noqa: E712
        df["nt_site"].astype(int)
    ).all()
    site_all_excluded = set(all_excluded.index[all_excluded].astype(int))

    # Exact gene membership (#114): split compound cells (e.g. "S;ORF3a") on
    # ";" so a gene symbol cannot bleed into a longer one -- ORF1a is a
    # substring of ORF1ab.
    gene_members = df["gene"].astype(str).str.split(";")

    differences = []
    per_gene = []
    for gene in genes:
        table = pd.read_csv(
            os.path.join(pcps_root, gene, "masked_nt_sites.csv")
        )
        emitted = set(int(site) for site in table["nt_site"])

        unexpected = sorted(emitted - site_all_excluded)
        if unexpected:
            differences.append(
                f"{gene}: {len(unexpected)} masked nt_site(s) are NOT excluded "
                f"in every clade of counts_all.csv: {unexpected[:10]}. The "
                f"nucleotide mask carries only clade-independent reasons, so a "
                f"clade-specific mask has leaked into it."
            )

        in_gene = gene_members.apply(
            lambda members: gene in [name.strip() for name in members]
        )
        gene_sites = set(df.loc[in_gene, "nt_site"].astype(int))
        if not gene_sites:
            # A pcp_gene_cds_blocks-only gene. Say so; do not read the empty
            # expectation as agreement.
            per_gene.append(f"{gene} {len(emitted)}s (one direction only)")
            continue
        missing = sorted((site_all_excluded & gene_sites) - emitted)
        if missing:
            differences.append(
                f"{gene}: {len(missing)} nt_site(s) excluded in every clade of "
                f"counts_all.csv are absent from masked_nt_sites.csv: "
                f"{missing[:10]}. Those positions would be trained on as live."
            )
        per_gene.append(f"{gene} {len(emitted)}s")

    summary = None if differences else (
        "Global nucleotide masks reconcile with counts_all.csv: "
        + ", ".join(per_gene)
    )
    return differences, summary


_STOP_CODONS = {"TAA", "TAG", "TGA"}


def validate_orf1ab_founder(output_dir):
    """The ORF1ab gene-sliced founder must be a valid in-frame CDS.

    Confirms the two-block frameshift reconstruction (the GTF's ORF1ab CDS
    blocks share nt 13468, read twice): the 19A ORF1ab founder slice is 21288
    nt (7096 codons) and translates with no internal stop codon. Skips only when
    ORF1ab is not among ``pcp_genes`` (its founder subdir is absent), so
    Spike-only configs still pass; if the subdir exists but the file is missing
    that is a real failure, not a silent skip.

    Translation uses a hand-rolled codon table (stdlib only) since this script
    runs in an environment without biopython.
    """
    gene_dir = os.path.join(output_dir, "clade_founders", "ORF1ab")
    if not os.path.isdir(gene_dir):
        # ORF1ab not among pcp_genes for this run: nothing to validate.
        return [], None
    path = os.path.join(gene_dir, "19A.fa")
    if not os.path.exists(path):
        return [f"ORF1ab founder expected at {path} but missing "
                "(clade_founders/ORF1ab/ exists, so ORF1ab was configured)"], None

    with open(path) as f:
        seq = "".join(line.strip() for line in f if not line.startswith(">")).upper()

    differences = []
    if len(seq) % 3 != 0:
        differences.append(f"ORF1ab founder length {len(seq)} not divisible by 3")
    if len(seq) != 21288:
        differences.append(f"ORF1ab founder length {len(seq)} != expected 21288")
    stops = [
        (i // 3) + 1
        for i in range(0, len(seq) - len(seq) % 3, 3)
        if seq[i : i + 3] in _STOP_CODONS
    ]
    if stops:
        differences.append(
            f"ORF1ab founder translation has internal stop codon(s) at codon {stops[:5]}"
        )

    summary = None if differences else (
        f"ORF1ab founder in-frame: {len(seq)} nt = {len(seq) // 3} codons, no internal stop"
    )
    return differences, summary


def validate_orf1b_founder_slice(output_dir):
    """Every ORF1b founder must be exactly its clade's ORF1ab codons 4393-7096.

    ORF1b (nsp12-nsp16) is a PCP-only gene whose coordinates come from
    ``pcp_gene_cds_blocks`` rather than the reference GTF (#133). Its blocks,
    ``[[13442, 13468], [13468, 21552]]``, share nt 13468 exactly as ORF1ab's do,
    so a correct slice is byte-identical to the interior of the ORF1ab founder
    the pipeline builds independently. That makes this the cheapest available
    cross-check on the frameshift handling: the two founders are produced by the
    same code from different coordinates, and any frame error moves one and not
    the other.

    Checked for **every** clade, not just 19A, because a coordinate error would
    be identical across clades while a founder-construction error need not be.

    Skips when ORF1b is not among ``pcp_genes``. If ORF1b is present but ORF1ab
    is not, the identity cannot be checked; the frame checks still run and the
    summary says so rather than implying the comparison happened.
    """
    orf1b_dir = os.path.join(output_dir, "clade_founders", "ORF1b")
    if not os.path.isdir(orf1b_dir):
        # A visible SKIPPED, not a silent None: returning no summary makes a skip
        # indistinguishable from a pass in the "All validation checks passed"
        # block, which is how a check stops covering anything without anyone
        # noticing.
        #
        # ORF1b genuinely is optional in pcp_genes, so a skip can be correct --
        # but the *reason* is checked rather than asserted. If sibling gene
        # directories exist while ORF1b's does not, the run did request per-gene
        # founders and ORF1b's are missing, which is a failure and not a skip.
        founders_root = os.path.join(output_dir, "clade_founders")
        siblings = sorted(
            name for name in os.listdir(founders_root)
            if os.path.isdir(os.path.join(founders_root, name))
        ) if os.path.isdir(founders_root) else []
        if siblings:
            return [], (
                f"SKIPPED: no {orf1b_dir}; ORF1b is not among pcp_genes "
                f"(per-gene founders present for {', '.join(siblings)})"
            )
        return [], (
            f"SKIPPED: no per-gene founder directories under {founders_root} at "
            f"all, so ORF1b's absence is not evidence about pcp_genes"
        )
    orf1ab_dir = os.path.join(output_dir, "clade_founders", "ORF1ab")

    def read_seq(path):
        with open(path) as f:
            return "".join(
                line.strip() for line in f if not line.startswith(">")
            ).upper()

    differences = []
    fastas = sorted(f for f in os.listdir(orf1b_dir) if f.endswith(".fa"))
    if not fastas:
        return [f"clade_founders/ORF1b/ exists but holds no .fa files"], None

    n_compared = 0
    for name in fastas:
        clade = name[: -len(".fa")]
        seq = read_seq(os.path.join(orf1b_dir, name))
        if len(seq) != 8112:
            differences.append(
                f"ORF1b founder {clade} is {len(seq)} nt, expected 8112 "
                f"(2704 codons)"
            )
        stops = [
            (i // 3) + 1
            for i in range(0, len(seq) - len(seq) % 3, 3)
            if seq[i : i + 3] in _STOP_CODONS
        ]
        if stops:
            differences.append(
                f"ORF1b founder {clade} has internal stop codon(s) at "
                f"codon {stops[:5]}"
            )
        orf1ab_path = os.path.join(orf1ab_dir, name)
        if os.path.exists(orf1ab_path):
            orf1ab_seq = read_seq(orf1ab_path)
            expected = orf1ab_seq[13176:21288]
            if seq != expected:
                differences.append(
                    f"ORF1b founder {clade} != ORF1ab[13176:21288] "
                    f"({len(seq)} nt vs {len(expected)} nt); the frameshift "
                    f"reconstruction disagrees between the two coordinate sets"
                )
            else:
                n_compared += 1

    if differences:
        return differences, None
    if n_compared:
        summary = (
            f"ORF1b founders: {len(fastas)} clades, 8112 nt = 2704 codons, no "
            f"internal stop; {n_compared} byte-equal ORF1ab[13176:21288]"
        )
    else:
        summary = (
            f"ORF1b founders: {len(fastas)} clades in frame at 8112 nt, but "
            f"ORF1ab is not in pcp_genes so the slice identity was not checked"
        )
    return differences, summary


def validate_serving_model(output_dir):
    """``era_fit_summary.csv`` says which model serves each era's clades (#167).

    A cutoff before ``neutral_model_era_split_from`` serves every clade from its
    own pooled fit, while still fitting and shipping the per-era tables that
    ``neutral_model_drift.csv`` measures. So the per-era tables being *present*
    says nothing about whether they are the ones to use, and ``serving_model``
    is the only place that distinction is written down. A downstream trainer
    reads it to decide which neutral archive to build, which makes it a
    published contract rather than a diagnostic.

    Four properties, each silent on its own:

    1. **The column exists in every summary**, so a consumer never has to guess
       what its absence means on an older tree.
    2. **It is empty exactly when the era has no clades.** An era with clades and
       no serving model is a hole; an empty era with one names a model for
       nothing.
    3. **The full tree never says ``pooled``.** Pooling is a response to a thin
       cutoff; the full tree is the thing cutoffs are thin *relative to*, so a
       pooled full tree means the cutoff test leaked onto the full-tree path.
    4. **One cutoff speaks with one voice.** The choice is a property of the
       cutoff, not of an era, so two eras of one cutoff disagreeing means it was
       derived per-era somewhere instead of from ``serves_pooled``.

    Then the anti-vacuity check that matters: **both values must appear across
    the run**. ``config_test_data.yaml`` sets the key so that ``2021-06-01`` is
    pooled and ``2022-06-01`` is not, so a run where every row says ``own_era``
    means the config key never reached the DAG -- which is exactly how this
    feature would fail, since on this single-era tree the pooled and per-era
    curated tables are byte-identical and no output would move.
    """
    import pandas as pd

    diffs = []
    summaries = {}
    full = os.path.join(output_dir, "glm/era_fit_summary.csv")
    if os.path.isfile(full):
        summaries["full_tree"] = full
    glm_dir = os.path.join(output_dir, "glm")
    if os.path.isdir(glm_dir):
        for name in sorted(os.listdir(glm_dir)):
            if not name.startswith("upto_"):
                continue
            path = os.path.join(glm_dir, name, "era_fit_summary.csv")
            if os.path.isfile(path):
                summaries[name] = path
    if not summaries:
        return [], ""

    ALLOWED = {"own_era", "pooled", ""}
    seen = set()
    for label, path in summaries.items():
        df = pd.read_csv(path, keep_default_na=False)
        if "serving_model" not in df.columns:
            diffs.append(
                f"{label}: era_fit_summary.csv has no serving_model column, so "
                f"a consumer cannot tell which neutral model this cutoff's "
                f"clades are served by"
            )
            continue
        values = [str(v) for v in df["serving_model"]]
        bad = sorted({v for v in values if v not in ALLOWED})
        if bad:
            diffs.append(
                f"{label}: serving_model carries {bad}, not one of "
                f"{sorted(ALLOWED)}"
            )
        for _, row in df.iterrows():
            has_clades = int(row["n_clades"]) > 0
            served = str(row["serving_model"])
            if has_clades and not served:
                diffs.append(
                    f"{label}: era {row['era']!r} has {row['n_clades']} clades "
                    f"but no serving_model, so nothing says which fit serves them"
                )
            if not has_clades and served:
                diffs.append(
                    f"{label}: era {row['era']!r} has no clades yet names "
                    f"serving_model {served!r}"
                )
        non_empty = {v for v in values if v}
        if len(non_empty) > 1:
            diffs.append(
                f"{label}: eras disagree on serving_model ({sorted(non_empty)}). "
                f"The choice is a property of the cutoff, so it must be the same "
                f"for every era of one summary"
            )
        if label == "full_tree" and "pooled" in non_empty:
            diffs.append(
                "the full tree's era_fit_summary.csv says serving_model "
                "'pooled'. Pooling answers a thin cutoff; the full-tree path "
                "must always split by era"
            )
        seen |= non_empty

    note = (
        f"{len(summaries)} era summary/summaries, serving_model values "
        f"{sorted(seen) if seen else 'none'}"
    )
    if len(summaries) > 1 and seen and seen != {"own_era", "pooled"}:
        diffs.append(
            f"glm/era_fit_summary.csv carries serving_model values "
            f"{sorted(seen)} across {len(summaries)} summaries; both own_era "
            f"and pooled must appear or this run does not distinguish the "
            f"pooled path from the per-era one -- a config that stopped "
            f"setting neutral_model_era_split_from, or a serves_pooled that "
            f"stopped returning True, looks exactly like this"
        )
    return diffs, note


def validate_era_rate_tables(output_dir):
    """Check the per-era neutral rate tables against the run's own era summary.

    The era split (#137) fits one model per era and skips an era with no clades.
    Both halves of that are silent failures on their own: a missing
    ``master_table_{era}.csv`` looks the same whether the era was legitimately
    absent or was dropped by a wiring mistake, and a table that *is* present
    proves nothing about whether it was fitted on the right clades.

    ``glm/era_fit_summary.csv`` is the run's own record of which eras it fitted,
    so this reconciles it against what is actually on disk in both directions:
    every era marked ``fitted`` must have its two tables, and no era marked
    skipped may have them. A one-directional check would pass on a run that wrote
    every era's table and mislabelled the summary.

    On a single-era tree (every shipped test config, and the BA.2/JN.1/XFG trees)
    the era table must additionally be **identical** to the pooled one -- ISSUE-137
    criterion 5, single-era degeneracy, which is the guard that the split did not
    move the pre-existing fit. ``tests/test_era_rate_dispatch.py`` covers the
    two-era dispatch as a unit test, since no shipped config exercises it.
    """
    import csv

    differences = []
    summary_path = Path(output_dir) / 'glm' / 'era_fit_summary.csv'
    if not summary_path.exists():
        # The GLM stage may not have run at all (partial pipeline target).
        if (Path(output_dir) / 'glm' / 'master_table.csv').exists():
            differences.append(
                f"{summary_path} is missing although glm/master_table.csv exists, "
                "so which eras were fitted and which were skipped cannot be "
                "verified (#137)"
            )
        return differences, None

    with open(summary_path, newline='') as f:
        rows = list(csv.DictReader(f))
    if not rows:
        differences.append(f"{summary_path} has no rows")
        return differences, None

    fitted, skipped = [], []
    for row in rows:
        era = row['era']
        is_fitted = row['fitted'].strip().lower() == 'true'
        master = Path(output_dir) / 'glm' / f'master_table_{era}.csv'
        rates = Path(output_dir) / f'rates_table_{era}.csv'
        if is_fitted:
            fitted.append(era)
            for path in (master, rates):
                if not path.exists():
                    differences.append(
                        f"era {era} is marked fitted in {summary_path.name} but "
                        f"{path} does not exist"
                    )
            if int(row['n_clades']) == 0:
                differences.append(
                    f"era {era} is marked fitted with 0 clades, which cannot be "
                    "fitted"
                )
        else:
            skipped.append(era)
            for path in (master, rates):
                if path.exists():
                    differences.append(
                        f"era {era} is marked skipped in {summary_path.name} but "
                        f"{path} exists -- the summary and the output tree "
                        f"disagree about which eras were fitted"
                    )
            if int(row['n_clades']) != 0:
                differences.append(
                    f"era {era} is marked skipped but claims "
                    f"{row['n_clades']} clades"
                )

    # Single-era degeneracy (ISSUE-137 criterion 5): with one era, that era's
    # tables must equal the pooled ones exactly. This is the check that the
    # refactor did not move the v9 fit.
    if len(fitted) == 1 and not differences:
        era = fitted[0]
        for pooled_rel, era_rel in (
            (Path('glm') / 'master_table.csv', Path('glm') / f'master_table_{era}.csv'),
            (Path('rates_table.csv'), Path(f'rates_table_{era}.csv')),
        ):
            pooled = Path(output_dir) / pooled_rel
            per_era = Path(output_dir) / era_rel
            if not (pooled.exists() and per_era.exists()):
                continue
            if pooled.read_bytes() != per_era.read_bytes():
                differences.append(
                    f"this tree has only the {era} era, so {era_rel} must be "
                    f"identical to {pooled_rel} (ISSUE-137 criterion 5: "
                    f"single-era degeneracy). They differ, which means the era "
                    f"path is not the degenerate pooled path."
                )

    n_clades = sum(int(row['n_clades']) for row in rows)
    summary = (
        f"{len(fitted)} era(s) fitted ({', '.join(fitted) or 'none'}), "
        f"{len(skipped)} skipped ({', '.join(skipped) or 'none'}), "
        f"{n_clades} clades partitioned"
    )
    if len(fitted) == 1:
        summary += "; single-era tables byte-equal the pooled ones"
    return differences, summary


def validate_glm_synonymous_training(output_dir):
    """Check the GLM neutral model was trained on synonymous mutations only.

    ``glm/curated_counts.csv`` deliberately carries every mutation class -- the
    synonymous restriction is applied by ``modules/load.py::load_curated_muts``
    when ``master_table.py`` reads that file, not by ``curate_counts.py``. So
    the file's own composition proves nothing; what matters is how many rows the
    GLM actually consumed, which ``master_table.py`` logs.

    Non-synonymous and nonsense mutations are under purifying selection, so
    training on them biases the "neutral" rates downward and makes any
    actual-vs-expected fitness a comparison against average selection rather
    than against neutrality (#126).

    ``tests/test_glm_reference_equivalence.py`` covers the same contract as a
    unit test on a frozen fixture; this is the end-to-end counterpart that
    confirms the real pipeline run behaved.
    """
    import csv

    differences = []
    counts_path = Path(output_dir) / 'glm' / 'curated_counts.csv'
    log_path = Path(output_dir) / 'log' / 'master_table.log'

    # Skip only when the GLM stage never ran at all (partial pipeline target).
    # If the curated table exists, master_table must have run too, and a missing
    # log is a real problem: without it there is nothing to reconcile against,
    # so silently passing would make this check unenforceable.
    if not counts_path.exists():
        return differences, None
    if not log_path.exists():
        differences.append(
            f"{counts_path} exists but {log_path} does not, so the GLM's "
            "synonymous-only training cannot be verified (#126)"
        )
        return differences, None

    n_total = 0
    n_synonymous = 0
    with open(counts_path, newline='') as f:
        reader = csv.DictReader(f)
        if 'synonymous' not in (reader.fieldnames or []):
            differences.append(
                f"{counts_path} has no 'synonymous' column, so the GLM's "
                "synonymous-only filter cannot be verified (#126)"
            )
            return differences, None
        for row in reader:
            n_total += 1
            if row['synonymous'].strip().lower() == 'true':
                n_synonymous += 1

    with open(log_path) as f:
        log_text = f.read()
    match = re.search(r'Loaded (\d+) curated mutations for training', log_text)
    if not match:
        differences.append(
            f"{log_path} does not report how many mutations the GLM trained on; "
            "cannot verify the synonymous-only filter (#126)"
        )
        return differences, None
    n_trained = int(match.group(1))

    if n_trained != n_synonymous:
        differences.append(
            f"GLM trained on {n_trained} mutations but {counts_path.name} has "
            f"{n_synonymous} synonymous rows (of {n_total}). The neutral rate "
            "model must be trained on synonymous mutations only (#126)."
        )

    # If the curated table were somehow synonymous-only, the check above would
    # pass even with the filter removed. Flag that rather than pass vacuously.
    if n_synonymous == n_total:
        differences.append(
            f"{counts_path.name} is entirely synonymous ({n_total} rows), so it "
            "cannot distinguish a synonymous-only fit from a pooled one; the "
            "upstream curation or counting step has changed (#126)"
        )

    if differences:
        return differences, None
    return differences, (
        f"GLM trained on {n_trained}/{n_total} curated mutations, all synonymous"
    )


def validate_founder_codon_background(output_dir):
    """Check ``counts_all.csv`` holds exactly one row per (clade, nt_mutation).

    The grid enumerates every possible mutation from each clade founder, so this
    is a hard structural invariant, not a statistical one. It broke because the
    join carried no ``codon_change``: observations of the same nucleotide
    substitution on an already-mutated codon were relabelled onto the founder
    codon and kept as extra rows, corrupting both fitness estimators in opposite
    directions (#130). Nothing else could see it -- the phantom rows are
    byte-identical to the real ones in every emitted column.

    ``tests/test_founder_codon_background.py`` pins the filter itself on
    synthetic fixtures. This is the dataset-level counterpart, and it is the
    only one of the two that can speak about a *real* run.

    Note the test dataset has no off-founder-background observations at all, so
    a pass here confirms the invariant holds but does not exercise the filter;
    the reported summary says which case actually occurred.
    """
    import csv

    differences = []
    counts_path = Path(output_dir) / 'counts_all.csv'
    if not counts_path.exists():
        # A *difference*, not a skip: counts_all.csv is an unconditional output of
        # build_count_table for every tree, so there is no config under which it
        # is legitimately absent. Reporting SKIPPED here would pass the run on a
        # missing headline output.
        differences.append(
            f"{counts_path} does not exist, but build_count_table writes it for "
            f"every tree -- this is a missing output, not an inapplicable check"
        )
        return differences, None

    seen = set()
    duplicates = []
    n_rows = 0
    with open(counts_path, newline='') as f:
        reader = csv.DictReader(f)
        missing = [c for c in ('clade', 'nt_mutation') if c not in (reader.fieldnames or [])]
        if missing:
            differences.append(
                f"{counts_path.name} has no {missing} column(s), so the "
                "one-row-per-mutation invariant cannot be checked (#130)"
            )
            return differences, None
        for row in reader:
            n_rows += 1
            key = (row['clade'], row['nt_mutation'])
            if key in seen:
                if len(duplicates) < 5:
                    duplicates.append(key)
            else:
                seen.add(key)

    if duplicates:
        differences.append(
            f"{counts_path.name} has duplicated (clade, nt_mutation) rows -- "
            f"{n_rows} rows for {len(seen)} distinct mutations. Each mutation "
            "must appear exactly once per clade; extra rows mean observations "
            "from non-founder codon backgrounds were counted (#130). First "
            f"{len(duplicates)}: {duplicates}"
        )
        return differences, None

    # How many observations the filter actually removed, so a pass is not read
    # as "the filter was exercised" when the dataset had nothing to remove.
    log_path = Path(output_dir) / 'log' / 'build_count_table.log'
    dropped = 'log not found'
    if log_path.exists():
        match = re.search(
            r'dropped (\d+) rows mutated codon background', log_path.read_text()
        )
        dropped = f"{match.group(1)} dropped" if match else "none dropped"

    return differences, (
        f"Count table: {n_rows} rows, one per (clade, nt_mutation); "
        f"off-founder-background observations: {dropped}"
    )


def _actual_count_total(path):
    """``sum(actual_count)`` over a curated-counts or expected-counts table.

    Both carry the column, and for the same reason: each is a grid of candidate
    mutations with the observed count attached, so summing it is the one
    quantity that is monotone in the corpus (#167).

    Not the row count, which #165's test plan predicted would shrink at a
    truncating cutoff. Measured: it does not. ``curated_counts.csv`` is a
    *grid* -- one row per (site, mutation) that passed the site filters, pooled
    over clades -- so its length is a function of the clade roster and the
    reference genome, not of how many samples were collected. On the test tree
    it is 87,777 rows at the full tree and at both cutoffs. What truncating the
    corpus moves is the counts *in* the grid: 57 observed mutations at the full
    tree, 54 at ``2021-06-01``, 57 again at the degenerate ``2022-06-01``.
    """
    import pandas as pd

    return int(pd.read_csv(path, usecols=["actual_count"])["actual_count"].sum())


def validate_neutral_model_drift(output_dir, degenerate, truncating):
    """``neutral_model_drift.csv`` moves at a truncating cutoff and not at a
    degenerate one (#165).

    A check that passed on both would measure nothing: it is the *contrast*
    that says the drift columns are computed from each cutoff's own refit
    rather than from one table compared with itself. ``pearson_r == 1`` at a
    degenerate cutoff is implied by the byte-equality asserted above, so the
    informative half is the truncating one.
    """
    path = os.path.join(output_dir, "glm/neutral_model_drift.csv")
    if not os.path.isfile(path):
        # Not a skip: this is only reached from validate_cutoff_pcps, which has
        # already returned early when no cutoff summary exists. So cutoffs ARE
        # configured, and the file's absence means the #165 measurement was
        # never built -- a target dropped from cutoff_targets() -- rather than
        # that there was nothing to measure.
        return [
            "glm/neutral_model_drift.csv is missing although cutoffs are "
            "configured (this run produced a cutoff summary), so the #165 "
            "neutral-model comparison went unchecked rather than passing"
        ], "MISSING: glm/neutral_model_drift.csv"

    import pandas as pd

    drift = pd.read_csv(path)
    diffs = []
    required = {
        "cutoff", "era", "source", "pearson_r", "spearman_r",
        "max_abs_log2_fold_change", "n_params_over_2x",
    }
    missing = required - set(drift.columns)
    if missing:
        return [f"glm/neutral_model_drift.csv is missing columns {sorted(missing)}"], ""

    if not (drift["source"].isin({"refit", "absent"})).all():
        bad = sorted(set(drift["source"]) - {"refit", "absent"})
        diffs.append(
            f"glm/neutral_model_drift.csv has source values {bad}; a cutoff "
            f"refits every era present and substitutes nothing, so the only "
            f"values are refit and absent"
        )

    refit = drift[drift["source"] == "refit"]
    for cutoff in degenerate:
        rows = refit[refit["cutoff"].astype(str) == cutoff]
        if rows.empty:
            continue
        moved = rows[
            (rows["pearson_r"] != 1.0) | (rows["max_abs_log2_fold_change"] != 0.0)
        ]
        if not moved.empty:
            diffs.append(
                f"{cutoff} selected every sample, so its refit must reproduce "
                f"the full tree's rates exactly; drift rows say otherwise:\n"
                f"{moved.to_string(index=False)}"
            )

    n_moved = 0
    for cutoff in truncating:
        rows = refit[refit["cutoff"].astype(str) == cutoff]
        if rows.empty:
            continue
        if (rows["max_abs_log2_fold_change"] == 0.0).all():
            diffs.append(
                f"{cutoff} truncates the corpus, yet every rate in its refit "
                f"matches the full tree's to the digit -- the drift table is "
                f"comparing the full tree with itself"
            )
        else:
            n_moved += 1

    if truncating and not n_moved and not diffs:
        diffs.append(
            "no truncating cutoff produced a drift row, so the measurement "
            "this issue exists to produce went unchecked"
        )

    absent = drift[drift["source"] == "absent"]
    note = (
        f"{len(refit)} refit + {len(absent)} absent (cutoff, era) cell(s); "
        f"{n_moved} truncating cutoff(s) moved, {len(degenerate)} degenerate "
        f"cutoff(s) did not"
    )
    return diffs, note


def validate_cutoff_pcps(output_dir):
    """The date-cutoff PCP families reconcile with their roster, in both directions.

    Four properties, each of which fails silently without a check (#149).

    **The skip is real, not just recorded.** ``pcps/cutoff_summary.csv`` names
    every (cutoff, clade) pair with ``included`` true/false, and a false row must
    have *no* per-clade files while a true row must have all of them. Checking
    only the true rows would pass a run that also published a clade the
    checkpoint said to skip -- a subtree below ``min_clade_size``, or empty.
    Checking only the file tree would pass a run whose roster omitted a clade it
    built, which is the ambiguity ("no clade yet" vs "wiring mistake") the roster
    exists to resolve.

    **No cutoff PCP may involve a sample collected after its cutoff.** This is
    the property the whole feature is for, and nothing else here can see it: a
    date filter applied one comparison operator off, or against the wrong column,
    still yields plausible per-clade counts. Only leaf children can be checked --
    internal node names are not in the metadata -- but leaves are where the dates
    live.

    **No published sample is predicted well past its cutoff.** The
    reported-date check above cannot see the case the filter exists for: a metadata
    ``date`` that is simply wrong, which passes every date comparison because
    the comparison is against that same wrong value. So the published sample
    lists are re-checked against ``mat/node_dates.tsv`` using the bound the
    roster itself records, which is a recomputation rather than a re-reading of
    the count. Unlike the degenerate byte-equality below, this stays
    non-vacuous on production, where it is the only end-to-end statement that
    the filter did what the roster claims.

    **The degenerate arm is byte-identical to the full tree.** An arm where every
    clade's ``n_samples_upto`` equals its ``n_samples_full`` selected everything,
    so it must reproduce the full-tree aggregates exactly. That is detected from
    the summary rather than read from the config, so this function needs no
    knowledge of ``pcp_date_cutoffs``. Byte-equality (not row-equality) is the
    available check because ``pcpio.PCP_CSV_COMPRESSION`` pins ``mtime=0``
    (pattern 9); asserting only equal row counts would miss a reordering, and
    order is exactly what ``clades_w_adequate_counts_upto`` is written to
    preserve.

    If every arm turns out degenerate the result is reported as such rather than
    as a success, for #133's reason: "all cutoffs agreed" is true of a comparison
    that truncated nothing.
    """
    import pandas as pd

    summary_path = os.path.join(output_dir, "pcps", "cutoff_summary.csv")
    if not os.path.isfile(summary_path):
        return [], (
            f"SKIPPED: no {summary_path}; this config sets no pcp_date_cutoffs"
        )

    diffs = []
    summary = pd.read_csv(summary_path)
    expected_cols = {
        "cutoff", "clade", "output_subdir", "n_samples_full", "n_samples_upto",
        "n_predicted_late_dropped", "n_undated_kept", "max_predicted_days_past_cutoff",
        "adequate_sample_counts", "included",
    }
    missing_cols = expected_cols - set(summary.columns)
    if missing_cols:
        return [
            f"cutoff_summary.csv is missing column(s) {sorted(missing_cols)}"
        ], None
    if summary.empty:
        return [f"{summary_path} has no rows, but the file was requested"], None

    pcps_root = os.path.join(output_dir, "pcps")
    genes = sorted(
        name for name in os.listdir(pcps_root)
        if os.path.isdir(os.path.join(pcps_root, name))
    )
    if not genes:
        return [f"no per-gene PCP directories under {pcps_root}"], None

    # Directories on disk vs cutoffs in the roster, both ways. An orphan
    # ``upto_*`` directory is a stale output tree from a config that listed a
    # cutoff since removed, and its files would look as current as any other.
    roster_dirs = set(summary["output_subdir"])
    for gene in genes:
        on_disk = {
            name for name in os.listdir(os.path.join(pcps_root, gene))
            if name.startswith("upto_")
            and os.path.isdir(os.path.join(pcps_root, gene, name))
        }
        for orphan in sorted(on_disk - roster_dirs):
            diffs.append(
                f"pcps/{gene}/{orphan}/ exists but {orphan} is not in "
                f"cutoff_summary.csv (stale output tree from a removed cutoff?)"
            )
        for absent in sorted(roster_dirs - on_disk):
            diffs.append(
                f"cutoff_summary.csv names {absent} but pcps/{gene}/{absent}/ "
                f"does not exist"
            )

    # Sample dates, for the after-the-cutoff check below.
    meta_path = os.path.join(output_dir, "mat", "filtered_metadata.tsv.gz")
    strain_dates = None
    if os.path.isfile(meta_path):
        meta = pd.read_csv(
            meta_path, sep="\t", usecols=["strain", "date"], low_memory=False
        )
        strain_dates = dict(zip(meta["strain"], pd.to_datetime(meta["date"])))

    n_checked_pcps = 0
    n_late = 0
    _unit_pcp_cache = {}
    for _, row in summary.iterrows():
        cutoff, clade, subdir = row["cutoff"], row["clade"], row["output_subdir"]
        included = bool(row["included"])
        if int(row["n_samples_upto"]) > int(row["n_samples_full"]):
            diffs.append(
                f"{cutoff}/{clade}: n_samples_upto "
                f"{row['n_samples_upto']} exceeds n_samples_full "
                f"{row['n_samples_full']}, which is arithmetically impossible"
            )

        # ``mat/clades/``, not ``mat/cutoffs/``: the cutoff's sample list moved
        # onto the hook ``mat_clade_subset`` already reads, which is what let
        # ``mat_clade_subset_upto`` be deleted (#163).
        samples_path = os.path.join(
            output_dir, "mat", "clades", subdir, f"{clade}_samples.txt"
        )
        if included:
            if not os.path.isfile(samples_path):
                diffs.append(f"{cutoff}/{clade}: included but {samples_path} absent")
            else:
                with open(samples_path) as handle:
                    n_lines = sum(1 for line in handle if line.strip())
                if n_lines != int(row["n_samples_upto"]):
                    diffs.append(
                        f"{cutoff}/{clade}: sample list has {n_lines} strains but "
                        f"cutoff_summary.csv says {row['n_samples_upto']}"
                    )
        elif os.path.isfile(samples_path):
            # The same "recorded but not performed" test as the PCP check below,
            # one stage earlier. Checking only the PCP files leaves a whole class
            # of stale intermediate invisible: when the v12 production run first
            # mis-scored adequacy, the excluded clades' subtrees and sample lists
            # were built before the failure and survived the re-run that dropped
            # them, so the output tree described a fan-out that no longer existed.
            diffs.append(
                f"{cutoff}/{clade}: recorded included=False, yet "
                f"{samples_path} exists -- a stale intermediate from an "
                f"earlier fan-out, not a skip"
            )
        # Since #169 there is one table per (cutoff, gene) carrying a ``clade``
        # column, so inclusion is read off that column rather than off the
        # existence of a per-clade file. The "recorded but not performed" test
        # survives unchanged in meaning: an excluded clade must contribute no
        # rows. The reverse does not hold -- an included clade may legitimately
        # contribute none, since every one of its branches can fail QC -- and
        # the old check could not see that either, because it only required the
        # file to exist, not to be non-empty.
        for gene in genes:
            unit_table = os.path.join(pcps_root, gene, subdir, "all_pcps.csv.gz")
            if not os.path.isfile(unit_table):
                if included:
                    diffs.append(
                        f"{cutoff}/{clade}: included but {unit_table} absent"
                    )
                continue
            table = _unit_pcp_cache.get((subdir, gene))
            if table is None:
                table = pd.read_csv(
                    unit_table, usecols=["clade", "child_name"]
                )
                _unit_pcp_cache[(subdir, gene)] = table
            if not included and (table["clade"] == clade).any():
                diffs.append(
                    f"{cutoff}/{clade}: recorded included=False, yet "
                    f"{int((table['clade'] == clade).sum())} of its rows were "
                    f"published in {unit_table} -- the skip was recorded but "
                    f"not performed"
                )

    # The collection-date leak check, once per (cutoff, gene) rather than once
    # per (cutoff, clade, gene): #169 left one table per unit, so sweeping it
    # whole covers every clade including any the roster failed to mention.
    if strain_dates is not None:
        for (subdir, gene), table in sorted(_unit_pcp_cache.items()):
            cutoff = subdir[len("upto_"):] if subdir.startswith("upto_") else subdir
            bound = pd.Timestamp(cutoff)
            for name, clade in zip(table["child_name"], table["clade"]):
                date = strain_dates.get(name)
                if date is not None and date > bound:
                    n_late += 1
                    if n_late <= 5:
                        diffs.append(
                            f"{cutoff}/{clade}/{gene}: PCP child {name!r} was "
                            f"collected {date.date()}, after the cutoff"
                        )
            n_checked_pcps += len(table)

    # Independent recomputation of the predicted-date filter over what was actually
    # published. Reads the bound from the roster, so it cannot drift from the
    # config, and skips silently only when chronumental's output is absent --
    # which is reported, not swallowed.
    n_predicted_checked = 0
    n_predicted_late_published = 0
    node_dates_path = os.path.join(output_dir, "mat", "node_dates.tsv")
    predicted = None
    if os.path.isfile(node_dates_path):
        nd = pd.read_csv(
            node_dates_path,
            sep="\t",
            usecols=["strain", "predicted_date"],
            low_memory=False,
        )
        predicted = dict(
            zip(nd["strain"], pd.to_datetime(nd["predicted_date"]).dt.normalize())
        )
    for _, row in summary.iterrows():
        if not bool(row["included"]) or pd.isna(row["max_predicted_days_past_cutoff"]):
            continue
        if predicted is None:
            diffs.append(
                f"cutoff_summary.csv records a bound of "
                f"{row['max_predicted_days_past_cutoff']} days but "
                f"{node_dates_path} is absent, so nothing can check that the "
                f"published sets honour it"
            )
            break
        bound = pd.Timestamp(row["cutoff"]) + pd.Timedelta(
            days=int(row["max_predicted_days_past_cutoff"])
        )
        samples_path = os.path.join(
            output_dir, "mat", "clades", row["output_subdir"],
            f"{row['clade']}_samples.txt",
        )
        if not os.path.isfile(samples_path):
            continue
        with open(samples_path) as handle:
            for line in handle:
                strain = line.strip()
                if not strain:
                    continue
                date = predicted.get(strain)
                if date is None:
                    continue
                n_predicted_checked += 1
                if date > bound:
                    n_predicted_late_published += 1
                    if n_predicted_late_published <= 5:
                        diffs.append(
                            f"{row['cutoff']}/{row['clade']}: published sample "
                            f"{strain!r} is predicted {date.date()}, more than "
                            f"{int(row['max_predicted_days_past_cutoff'])} days "
                            f"past the cutoff -- the filter did not remove it"
                        )

    n_late_total = int(summary["n_predicted_late_dropped"].sum())
    n_undated_total = int(summary["n_undated_kept"].sum())
    bounds = sorted(set(summary["max_predicted_days_past_cutoff"].dropna().astype(int)))
    if len(bounds) > 1:
        diffs.append(
            f"cutoff_summary.csv records more than one predicted-date bound "
            f"{bounds}; the config carries a single scalar, so the roster "
            f"mixes rows from different runs"
        )
    if n_late_total and not bounds:
        diffs.append(
            f"cutoff_summary.csv reports {n_late_total} predicted-late "
            f"drop(s) but no max_predicted_days_past_cutoff, so nothing records the bound "
            f"that produced the published sets"
        )
    grace_bound = bounds[0] if bounds else "none"

    # The degenerate arm(s), detected from the roster rather than the config.
    #
    # "Degenerate" means the *cutoff date* excluded nothing, which is not the
    # same as ``n_samples_upto == n_samples_full`` once the predicted-date
    # filter (#149) can also remove samples. Comparing the totals directly would
    # reclassify a degenerate arm as truncating the moment one predicted-late sample
    # was dropped, and the byte-equality check below -- the one check that says
    # the cutoff machinery left the ordinary path alone -- would simply stop
    # running. A check that silently stops running is pattern 10's vacuity.
    degenerate, truncating = [], []
    for cutoff, arm in summary.groupby("cutoff"):
        reached_cutoff = arm["n_samples_upto"] + arm["n_predicted_late_dropped"]
        if (reached_cutoff == arm["n_samples_full"]).all():
            degenerate.append(str(cutoff))
        else:
            truncating.append(str(cutoff))

    n_byte_equal = 0
    n_filter_confirmed = 0
    n_counts_checked = 0
    n_counts_expected = 0
    n_counts_byte_equal = 0
    for cutoff in degenerate:
        subdir = f"upto_{cutoff}"
        arm = summary[summary["cutoff"].astype(str) == cutoff]
        n_dropped = int(arm["n_predicted_late_dropped"].sum())

        # The counting chain (#163), held to the same standard as the PCPs
        # below. A cutoff that excluded nothing must reproduce the full tree's
        # counts byte-for-byte, because both are produced by the same rule
        # bodies reached through the optional ``{cut_dir}`` prefix -- that
        # identity is the whole argument for the wildcard over a second set of
        # duplicated rules, so it is the thing worth checking. Checking only
        # the PCPs would leave the counting half of a cutoff unverified.
        # ``sample_dependent`` says whether dropping a sample can move the
        # file. The two founder tables are functions of the clade *roster*
        # alone -- ``clade_founder_nts`` reads the per-clade founder FASTAs,
        # which carry no ``{cut_dir}``, and ``annotate_counts`` derives its
        # founder table from that plus the reference clade -- so they stay
        # byte-identical however many samples a cutoff removes. Requiring them
        # to differ when the filter bites would fail a correct run.
        pairs = (
            (
                "mutation_counts/aggregated.csv",
                f"mutation_counts/{subdir}/aggregated.csv",
                True,
            ),
            ("clade_founder_nts.csv", f"{subdir}/clade_founder_nts.csv", False),
            ("counts_all.csv", f"{subdir}/counts_all.csv", True),
            ("glm/annotated_counts.csv", f"glm/{subdir}/annotated_counts.csv", True),
            (
                "glm/clade_founder_annotated.csv",
                f"glm/{subdir}/clade_founder_annotated.csv",
                False,
            ),
            # The neutral model refit (#165). Byte-equality here is the whole
            # claim that a cutoff fits the *same* model on the *same* rows when
            # the cutoff excludes nothing -- which is in turn what makes a
            # difference at a truncating cutoff attributable to the corpus
            # rather than to the wiring. It also subsumes the numeric check:
            # byte-equal rates tables give pearson_r exactly 1.0 and zero fold
            # change in neutral_model_drift.csv, asserted below.
            ("glm/curated_counts.csv", f"glm/{subdir}/curated_counts.csv", True),
            ("glm/master_table.csv", f"glm/{subdir}/master_table.csv", True),
            ("rates_table.csv", f"{subdir}/rates_table.csv", True),
            # Counts-based fitness (#167), the last chain to be keyed by
            # cutoff. Three files rather than one because they are the three
            # places the chain could silently stay on the full tree: the
            # estimate itself, the nucleotide aggregate, and the amino-acid
            # aggregate, which reaches the clade fan-out through a different
            # helper branch. All sample-dependent -- a dropped sample moves the
            # observed counts, hence the expectation's ``evol_time``
            # normalization, hence every fitness value below it.
            (
                "fitness/expected_counts_by_clade.csv",
                f"fitness/{subdir}/expected_counts_by_clade.csv",
                True,
            ),
            (
                "fitness/ntmut_fitness_aggregated.csv",
                f"fitness/{subdir}/ntmut_fitness_aggregated.csv",
                True,
            ),
            (
                "aamut_fitness/all_aamut_fitness.csv",
                f"aamut_fitness/{subdir}/all_aamut_fitness.csv",
                True,
            ),
        )
        n_counts_expected += len(pairs)
        for full_rel, cut_rel, sample_dependent in pairs:
            full = os.path.join(output_dir, full_rel)
            cut = os.path.join(output_dir, cut_rel)
            if not (os.path.isfile(full) and os.path.isfile(cut)):
                continue
            n_counts_checked += 1
            with open(full, "rb") as a, open(cut, "rb") as b:
                identical = a.read() == b.read()
            if n_dropped == 0 or not sample_dependent:
                if not identical:
                    reason = (
                        "selected every sample and dropped none as predicted-late"
                        if n_dropped == 0
                        else f"dropped {n_dropped} sample(s) as predicted-late, "
                        "which cannot move a roster-only table"
                    )
                    diffs.append(
                        f"{cutoff} {reason}, so {cut_rel} must byte-equal "
                        f"{full_rel}; it does not"
                    )
                else:
                    n_byte_equal += 1
                    n_counts_byte_equal += 1
            elif identical:
                # Same converse as the PCPs, and only for the tables a sample
                # can reach: a bound that removed samples changes the induced
                # subtree every count is read off, so it cannot leave the count
                # tables bit-for-bit unchanged.
                diffs.append(
                    f"{cutoff} dropped {n_dropped} sample(s) as predicted-late, "
                    f"yet {cut_rel} byte-equals {full_rel} -- the filter was "
                    f"recorded but did not reach the counting chain"
                )
            else:
                n_filter_confirmed += 1

        for gene in genes:
            for name in ("all_pcps.csv.gz", "all_pcps_dasm_ready.csv.gz"):
                full = os.path.join(pcps_root, gene, name)
                cut = os.path.join(pcps_root, gene, subdir, name)
                if not (os.path.isfile(full) and os.path.isfile(cut)):
                    continue
                with open(full, "rb") as a, open(cut, "rb") as b:
                    identical = a.read() == b.read()
                if n_dropped == 0:
                    if not identical:
                        diffs.append(
                            f"{cutoff} selected every sample and dropped none as "
                            f"predicted-late, so pcps/{gene}/{subdir}/{name} "
                            f"must byte-equal pcps/{gene}/{name}; it does not"
                        )
                    else:
                        n_byte_equal += 1
                elif identical:
                    # The converse direction, and the only end-to-end evidence
                    # that the filter reaches the extraction rather than merely
                    # being counted in the roster: a bound that removed samples
                    # cannot leave the outputs bit-for-bit unchanged.
                    diffs.append(
                        f"{cutoff} dropped {n_dropped} sample(s) as "
                        f"predicted-late, yet pcps/{gene}/{subdir}/{name} "
                        f"byte-equals pcps/{gene}/{name} -- the filter was "
                        f"recorded but did not reach the extraction"
                    )
                else:
                    n_filter_confirmed += 1

    # The loop above ``continue``s on a missing file, so an output the run never
    # built is indistinguishable from one that matched. Counting only the
    # all-absent case (``n_counts_checked == 0``) could not fire while any one
    # pair was present, which meant a forgotten ``cutoff_targets()`` entry would
    # leave its rows unasserted and the run green -- precisely the failure mode
    # #167 introduced three new pairs into. Require every pair instead.
    if n_counts_checked != n_counts_expected:
        missing = n_counts_expected - n_counts_checked
        diffs.append(
            f"{missing} of {n_counts_expected} per-cutoff counting/fitness "
            f"output pair(s) over {len(degenerate)} degenerate cutoff arm(s) "
            f"had no file to compare, so those rows went unchecked rather than "
            f"passing -- a target missing from cutoff_targets() looks exactly "
            f"like this"
        )

    # Truncating arms must actually shrink something, or the after-the-cutoff
    # check above ran over sets identical to the full tree's.
    n_curated_compared = 0
    n_fitness_compared = 0
    for cutoff in truncating:
        arm = summary[summary["cutoff"].astype(str) == cutoff]
        lost_to_date = (
            arm["n_samples_upto"] + arm["n_predicted_late_dropped"]
            < arm["n_samples_full"]
        )
        if not lost_to_date.any():
            diffs.append(
                f"{cutoff} is classed as truncating but no clade lost a sample "
                f"to the cutoff date itself"
            )

        # The GLM's training set must shrink with the corpus (#165). This is a
        # separate loop from the byte-comparison above on purpose: that one
        # runs over ``degenerate``, and its ``elif identical`` converse fires
        # only on a degenerate cutoff that dropped predicted-late samples --
        # never on a truncating one. Without this, a ``curate_counts`` still
        # pinned to the full tree's annotated counts would leave every
        # per-cutoff "refit" training on the full corpus, and nothing above
        # would notice.
        subdir = f"upto_{cutoff}"
        full_curated = os.path.join(output_dir, "glm/curated_counts.csv")
        cut_curated = os.path.join(output_dir, f"glm/{subdir}/curated_counts.csv")
        if os.path.isfile(full_curated) and os.path.isfile(cut_curated):
            n_curated_compared += 1
            n_full = _actual_count_total(full_curated)
            n_cut = _actual_count_total(cut_curated)
            if n_cut >= n_full:
                diffs.append(
                    f"{cutoff} truncates the corpus, so its GLM training set "
                    f"glm/{subdir}/curated_counts.csv must carry fewer observed "
                    f"mutations than the full tree's ({n_cut} vs {n_full}) -- "
                    f"the refit is reading the full tree's counts"
                )

        # The same statement one chain further down (#167). Two checks, because
        # the fitness estimate has two inputs and either could still be pinned
        # to the full tree: the file must *differ*, and its observed counts must
        # *shrink*.
        #
        # Deliberately not "expected counts are strictly smaller". The
        # expectation is ``T x rate`` with ``T = N_mut / (gen_comp @ rate)`` per
        # clade, and a cutoff's refitted rates move up as well as down -- by as
        # much as 2^3.96 at the earliest public-tree rungs -- so individual
        # expectations can legitimately rise even as the corpus shrinks. Only
        # ``actual_count``, which is the observed grid itself, is monotone.
        full_exp = os.path.join(output_dir, "fitness/expected_counts_by_clade.csv")
        cut_exp = os.path.join(
            output_dir, f"fitness/{subdir}/expected_counts_by_clade.csv"
        )
        if os.path.isfile(full_exp) and os.path.isfile(cut_exp):
            n_fitness_compared += 1
            with open(full_exp, "rb") as a, open(cut_exp, "rb") as b:
                if a.read() == b.read():
                    diffs.append(
                        f"{cutoff} truncates the corpus, yet "
                        f"fitness/{subdir}/expected_counts_by_clade.csv "
                        f"byte-equals the full tree's -- the fitness chain is "
                        f"still reading the full tree"
                    )
            a_cut = _actual_count_total(cut_exp)
            a_full = _actual_count_total(full_exp)
            if a_cut >= a_full:
                diffs.append(
                    f"{cutoff} truncates the corpus, so "
                    f"fitness/{subdir}/expected_counts_by_clade.csv must carry "
                    f"fewer observed mutations than the full tree's "
                    f"({a_cut} vs {a_full}) -- the expectation was refitted but "
                    f"applied to the full tree's counts"
                )

    if not truncating:
        note = (
            f"VACUOUS: all {len(degenerate)} cutoff arm(s) selected every sample, "
            f"so nothing was truncated and the after-the-cutoff check compared "
            f"the full tree with itself"
        )
    else:
        skipped = summary[~summary["included"].astype(bool)]
        note = (
            f"{len(truncating)} truncating + {len(degenerate)} degenerate arm(s) "
            f"over {len(genes)} gene(s); {n_checked_pcps} PCP(s) checked, "
            f"{n_late} collected after their cutoff; {len(skipped)} "
            f"(cutoff, clade) pair(s) skipped and recorded; "
            f"{n_byte_equal} degenerate file(s) byte-equal the full tree "
            f"({n_counts_byte_equal} of {n_counts_checked} counting-chain "
            f"pair(s), the rest PCP files); "
            f"{n_late_total} sample(s) dropped as predicted-late "
            f"(bound {grace_bound}), {n_undated_total} kept undated; "
            f"{n_predicted_checked} published sample(s) re-checked against "
            f"node_dates, {n_predicted_late_published} still late"
            + (
                f"; {n_filter_confirmed} degenerate file(s) differ as the "
                f"filter requires"
                if n_filter_confirmed
                else ""
            )
            + f"; {n_curated_compared} GLM training set(s) compared for size"
            + f"; {n_fitness_compared} fitness estimate(s) compared"
        )

    # The truncating arm needs the same completeness guard as the degenerate one
    # above, and needs it more: on the shipped test config the only truncating
    # cutoff is also the only POOLED one, so without this the pooled serving
    # path has no output-level assertion at all.
    if truncating and (
        n_curated_compared != len(truncating) or n_fitness_compared != len(truncating)
    ):
        diffs.append(
            f"over {len(truncating)} truncating cutoff(s), {n_curated_compared} "
            f"GLM training set(s) and {n_fitness_compared} fitness estimate(s) "
            f"had a file to compare; both must equal {len(truncating)} or those "
            f"rows went unchecked rather than passing"
        )

    # The neutral-model half of the same deliverable (#165), folded in here
    # rather than registered separately because it needs this function's
    # degenerate/truncating split and re-deriving that split would be a second
    # place for the two to disagree.
    drift_diffs, drift_note = validate_neutral_model_drift(
        output_dir, degenerate, truncating
    )
    diffs.extend(drift_diffs)
    if drift_note:
        note = f"{note}; {drift_note}"
    return diffs, note


def validate_whole_pcps(output_dir):
    """Each unit has one PCP table, and the per-clade tier is gone (#169).

    Three things are asserted, and they are the ones step 5 can break:

    * ``all_pcps.csv.gz`` exists per (unit, gene), carries a ``clade`` column,
      and has a unique ``child_name``.  Uniqueness is criterion 1 and the
      property the withheld set is projected onto -- a repeated name means one
      name standing for two branches, and a row-level holdout cannot separate
      them.
    * No ``{clade}_pcps.csv.gz``, ``{clade}_pcps_dasm_ready.csv.gz`` or
      ``{clade}_filtered_branches.csv`` survives anywhere under ``pcps/``.
    * ``all_pcps_dasm_ready.csv.gz`` and ``pcp_curation_report.txt`` do exist
      for every unit.  Retiring the per-clade tier must not take the training
      input or the QC report with it, and those two are what downstream reads.

    Criterion 6 is checked in the two places it can be checked without a tree
    parser, which this script does not have:

    * Every ``clade`` value in the table has founder rows in
      ``clade_founder_nts.csv``.  This is the failure the whole-tree path
      introduced and the roster restriction fixed: a branch labelled with a
      clade outside the roster has no founder, ``founders_by_clade.get()``
      returns ``None``, and ``max_reversions_to_clade_founder`` is skipped for
      that branch without a word.  A clade in the table but not the founder
      table means the filter ran on nothing.
    * Where a clade's own root node from ``mat/whole/{cut_dir}clades.tsv``
      appears as a ``child_name``, that row's ``clade`` is that clade.  The
      table and the PCP rows are written from the same tree object but by
      different code, and this is the branch where the two must agree most --
      the founder branch, which decides the clade of everything below it.

    **The duplication numbers are reported, not asserted.** This tree is small
    enough that every shared backbone branch is dropped as ``identical_slice``
    before it can be duplicated, so cross-clade pairs and in-clade repeats are
    expected to be zero here and say nothing about the fix.  On the public
    tree they are 5,559 and 291,201; see ``measure_pcp_duplication.py``.
    """
    import pandas as pd

    differences = []
    pcp_root = os.path.join(output_dir, "pcps")
    if not os.path.isdir(pcp_root):
        return [], ""

    retired = ("_pcps.csv.gz", "_pcps_dasm_ready.csv.gz",
               "_filtered_branches.csv")
    leftovers = [
        os.path.relpath(os.path.join(dirpath, name), pcp_root)
        for dirpath, _, names in os.walk(pcp_root)
        for name in names
        if name.endswith(retired) and not name.startswith("all_")
    ]
    if leftovers:
        differences.append(
            f"per-clade PCP files still present under pcps/: "
            f"{len(leftovers)} file(s), e.g. {sorted(leftovers)[:3]}"
        )

    # Clades that have a founder, for criterion 6's first half. Read once:
    # it is one file per unit and the same for every gene.
    founder_clades = {}
    for unit in [""] + sorted(
        u for u in os.listdir(output_dir)
        if u.startswith("upto_") and os.path.isdir(os.path.join(output_dir, u))
    ):
        fn = os.path.join(output_dir, unit, "clade_founder_nts.csv")
        if os.path.exists(fn):
            founder_clades[unit] = set(
                pd.read_csv(fn, usecols=["clade"])["clade"].unique()
            )

    checked = 0
    xclade = repeated = 0
    founder_checks = root_checks = 0
    seen_by_unit = {}
    for gene in sorted(os.listdir(pcp_root)):
        gdir = os.path.join(pcp_root, gene)
        if not os.path.isdir(gdir):
            continue
        units = [""] + sorted(
            u for u in os.listdir(gdir)
            if u.startswith("upto_") and os.path.isdir(os.path.join(gdir, u))
        )
        for unit in units:
            label = f"{gene}/{unit or 'full tree'}"
            table = os.path.join(gdir, unit, "all_pcps.csv.gz")
            if not os.path.exists(table):
                differences.append(f"{label}: no all_pcps.csv.gz")
                continue
            for needed in ("all_pcps_dasm_ready.csv.gz",
                           "pcp_curation_report.txt"):
                if not os.path.exists(os.path.join(gdir, unit, needed)):
                    differences.append(f"{label}: no {needed}")

            table_df = pd.read_csv(table)
            checked += 1

            if "clade" not in table_df.columns:
                differences.append(
                    f"{label}: all_pcps.csv.gz has no clade column"
                )
                continue

            seen_by_unit.setdefault(unit, set()).update(
                table_df["clade"].unique()
            )

            n_dup = int(table_df["child_name"].duplicated().sum())
            if n_dup:
                differences.append(
                    f"{label}: {n_dup} duplicate child_name(s); a branch must "
                    f"appear once per unit"
                )

            # Criterion 6, first half: every labelled clade has a founder, so
            # the reversion filter had something to run against.
            if unit in founder_clades:
                orphans = sorted(
                    set(table_df["clade"].unique()) - founder_clades[unit]
                )
                if orphans:
                    differences.append(
                        f"{label}: clade(s) {orphans} appear in all_pcps.csv.gz "
                        f"but have no rows in clade_founder_nts.csv, so "
                        f"max_reversions_to_clade_founder was skipped for them"
                    )
                else:
                    founder_checks += 1

            # Criterion 6, second half: a clade's own root node, where it is a
            # child in this table, carries that clade.
            #
            # Only for roster clades, and this restriction is the rule rather
            # than a convenience.  ``clades.tsv`` is whatever ``matUtils -C``
            # found on the tree, which is a superset twice over: it carries
            # pango lineages beside Nextstrain clades (``B.20``, ``A.1``), and
            # it carries Nextstrain clades that ``max_clades`` or
            # ``clades_to_exclude`` left out of the run.  A branch under an
            # off-roster clade is *meant* to read as its nearest roster
            # ancestor -- on this tree 20C's root is labelled 20A -- because
            # that is the founder its reversion filter used.  Checking the
            # superset would assert the opposite of the intended behaviour.
            clades_tsv = os.path.join(
                output_dir, "mat/whole", unit, "clades.tsv"
            )
            if os.path.exists(clades_tsv) and unit in founder_clades:
                roots = pd.read_csv(clades_tsv, sep="\t")
                by_child = dict(zip(table_df["child_name"], table_df["clade"]))
                for raw_clade, node in zip(roots["clade"], roots["root_id"]):
                    clade = clade_code(raw_clade)
                    if clade is None or clade not in founder_clades[unit]:
                        continue
                    if node in by_child:
                        root_checks += 1
                        if by_child[node] != clade:
                            differences.append(
                                f"{label}: {clade}'s root node {node} is a row "
                                f"labelled {by_child[node]!r}"
                            )

            pair = table_df.groupby(["parent_name", "child_name"])[
                "clade"
            ].nunique()
            xclade += int((pair > 1).sum())
            grp = table_df.groupby(["clade", "parent", "child"]).size()
            repeated += int((grp - 1)[grp > 1].sum())

    # Criterion 6, third part: no roster clade may vanish from a unit.
    #
    # The root check above cannot see this.  A clade whose MAT annotation sits
    # on the wrong node still *has* a root, that root's row still carries its
    # own clade, and the clade can still be absent from the corpus entirely.
    # On the public v14 tree `21F (Iota)` is annotated on a 3-leaf node four
    # branches below the 37,650-leaf node whose leaf set is exactly 21F's, so
    # every real 21F branch resolved to 20C and 21F had zero rows in all six
    # genes while every check here stayed green.
    #
    # Checked per unit over the union of its genes, not per (gene, unit): on a
    # small tree a clade can legitimately carry no branch with a mutation in
    # one gene's slice -- on this fixture S and E carry 20A alone, and 19A and
    # 19B arrive only through ORF1ab and ORF1b.
    vanish_checks = 0
    for unit, seen in sorted(seen_by_unit.items()):
        clades_tsv = os.path.join(output_dir, "mat", "whole", unit, "clades.tsv")
        if not (os.path.exists(clades_tsv) and unit in founder_clades):
            continue
        annotated = {
            code
            for code in (
                clade_code(c)
                for c in pd.read_csv(clades_tsv, sep="\t")["clade"]
            )
            if code
        }
        expected = annotated & founder_clades[unit]
        if not expected:
            continue
        vanish_checks += 1
        vanished = sorted(expected - seen)
        if vanished:
            differences.append(
                f"{unit or 'full tree'}: roster clade(s) {vanished} have a "
                f"root in {os.path.relpath(clades_tsv, output_dir)} but no row "
                f"in any gene's all_pcps.csv.gz -- a clade the unit's tree "
                f"carries cannot have an empty PCP corpus"
            )

    if not checked:
        return differences, ""
    summary = (
        f"{checked} (unit, gene) table(s); child_name unique in every one; "
        f"per-clade tier absent; dasm-ready and curation report present; "
        f"every clade has a founder in {founder_checks} table(s), "
        f"{root_checks} clade-root row(s) carry their own clade"
        f"{' -- VACUOUS on this tree, no roster clade root survives as a PCP' if not root_checks else ''}; "
        f"no roster clade vanishes in {vanish_checks} unit(s)"
        f"{' -- VACUOUS, no unit had both a clade table and a roster' if not vanish_checks else ''}; "
        f"{xclade} cross-clade pair(s), {repeated} repeated in-clade row(s) "
        f"(both expected to be 0 on this tree)"
    )
    return differences, summary


def validate_whole_unit_trees(output_dir):
    """Each unit's whole tree holds exactly the samples its clades do (#169).

    The whole tree is what makes a shared branch appear once instead of once
    per clade, and what the withheld set is projected into. Both properties
    rest on it being the union of the unit's own per-clade sample lists and on
    its clade table naming roots in *its* namespace, so those are what this
    asserts -- against the clade lists on disk rather than against a recomputed
    date filter, since a second filter here could drift from the one the
    pipeline ran.

    The clade table is a superset of the roster, not a match: ``matUtils``
    annotates every clade the tree carries, including ones ``max_clades`` or
    ``clades_to_exclude`` left out (4 Nextstrain clades against a 3-clade
    roster here, 58 against 56 on the public tree). Checking containment the
    other way -- every roster clade has a root -- is the direction that
    matters, because that is what a consumer looks up.
    """
    differences = []
    root = os.path.join(output_dir, "mat", "whole")
    if not os.path.isdir(root):
        return ["mat/whole/ is missing: no whole-tree extraction ran"], ""

    clade_dir = os.path.join(output_dir, "mat", "clades")
    units = [""] + sorted(
        d for d in os.listdir(root)
        if d.startswith("upto_") and os.path.isdir(os.path.join(root, d))
    )
    checked = []
    for unit in units:
        sub = os.path.join(root, unit)
        label = unit or "full tree"
        paths = {n: os.path.join(sub, n) for n in
                 ("samples.txt", "tree.pb", "clades.tsv")}
        missing = [n for n, q in paths.items() if not os.path.exists(q)]
        if missing:
            differences.append(f"{label}: mat/whole is missing {missing}")
            continue

        with open(paths["samples.txt"]) as fh:
            union = {l.strip() for l in fh if l.strip()}
        src = os.path.join(clade_dir, unit)
        lists = sorted(glob.glob(os.path.join(src, "*_samples.txt")))
        if not lists:
            differences.append(f"{label}: no per-clade sample lists under {src}")
            continue
        expected = set()
        for q in lists:
            with open(q) as fh:
                expected |= {l.strip() for l in fh if l.strip()}
        if union != expected:
            differences.append(
                f"{label}: mat/whole/samples.txt is not the union of its "
                f"{len(lists)} clade lists "
                f"({len(union - expected)} extra, {len(expected - union)} missing)"
            )

        roster = {os.path.basename(q)[: -len("_samples.txt")] for q in lists}
        annotated = set()
        with open(paths["clades.tsv"]) as fh:
            header = fh.readline()
            if not header.startswith("clade\t"):
                differences.append(
                    f"{label}: clades.tsv header is {header.strip()!r}, "
                    f"expected a 'clade' first column"
                )
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) >= 2 and parts[1]:
                    code = clade_code(parts[0])
                    if code:
                        annotated.add(code)
        unrooted = roster - annotated
        if unrooted:
            differences.append(
                f"{label}: roster clade(s) {sorted(unrooted)} have no annotated "
                f"root in mat/whole/clades.tsv"
            )
        checked.append(f"{label}: {len(union)} samples over {len(roster)} clade(s)")

    # A cutoff at or past the tree's last leaf must reproduce the full tree
    # exactly, the same construction guarantee the counting chain already
    # carries -- and it is the only check here that would catch a
    # non-deterministic extraction.
    degenerate = 0
    with open(os.path.join(root, "samples.txt")) as fh:
        full_samples = {l.strip() for l in fh if l.strip()}
    for unit in units[1:]:
        with open(os.path.join(root, unit, "samples.txt")) as fh:
            same_samples = {l.strip() for l in fh if l.strip()}
        if same_samples != full_samples:
            continue
        degenerate += 1
        for name in ("tree.pb", "clades.tsv"):
            if not filecmp.cmp(
                os.path.join(root, name), os.path.join(root, unit, name), shallow=False
            ):
                differences.append(
                    f"{unit}: holds the full tree's samples but its {name} "
                    f"differs byte-for-byte"
                )

    summary = (
        f"{len(checked)} unit(s) -- " + "; ".join(checked)
        + f"; {degenerate} degenerate unit(s) byte-equal the full tree"
    )
    return differences, summary


def validate_subsample_arms(output_dir):
    """The subsampling arms reconcile with their roster, in both directions.

    Five properties, each of which fails silently without a check (#151).

    ``correlation_summary.csv`` is the roster. Its ``thinned`` column comes from
    ``Snakefile: _arm_roster_param`` -- the function that actually drove the
    fan-out -- so checking against it is not a second evaluation of the sizing
    arithmetic, which is what makes a fan-out that thinned the wrong clade
    visible here at all. **One case is no longer covered**: a unit clade thinned
    below ``min_clade_size`` is excluded from the arm and contributes no row, so
    it is indistinguishable from a clade a wiring mistake dropped. That branch
    is covered by ``tests/test_clade_subsamples.py`` alone. It is unreachable
    from every production config, which sets ``min_clade_size: 0``, and from the
    test config, whose caps all exceed it.

    **An arm's samples are a subset of the clade's, of exactly the right size.**
    Set containment over the emitted lists, no duplicates, and the retained
    count against ``min(n_full, max_samples)``. This is check 1 of the issue,
    and it is the only statement that the sampler drew from the list it was
    pointed at.

    **An arm carries only clades strictly above its cap.** A clade at or
    below the cap is untouched, so an arm directory holding it would claim a
    thinning that did not happen and would turn one of the arm's own controls
    into an arm row. An arm that thins *nothing* (a cap at or above every
    clade's size) is legitimate: it must have no ``mat/clades/{arm}/`` directory
    at all, and being byte-identical to the full tree everywhere is the whole of
    its content.

    **A non-unit clade's per-clade files are the full tree's, byte-for-byte.**
    An arm re-aggregates every clade but re-counts only its unit, so the
    non-unit rows of ``mutation_counts/{arm}/aggregated.csv`` come from files
    that were never rewritten. Asserting the arm directory contains *only* unit
    clades is what makes that true by construction rather than by inspection --
    and it is what would catch a fan-out that routed an untouched clade through
    the sampler.

    **A degenerate arm is byte-identical to the full tree.** An arm that thinned
    no clade selected everything, so its aggregates must reproduce the full-tree
    ones exactly. Byte-equality rather than row-equality because
    ``pcpio.PCP_CSV_COMPRESSION`` pins ``mtime=0`` (pattern 9), and because
    order is exactly what the draw's sort and ``arm_clades``' ordering are
    written to preserve -- equal row counts would miss a reordering.

    **The GLM was not refit.** No arm may have its own ``curated_counts*.csv``,
    ``master_table*.csv`` or ``rates_table*.csv``. The dependency chain
    ``annotate_counts -> curate_counts -> master_table -> rates_table`` makes
    refitting the default, so the cut has to be asserted rather than assumed:
    a refit arm would still produce well-formed tables, and its expected counts
    would silently be normalized against neutral rates fitted to the thinned
    data.

    If every arm turns out degenerate the result is reported as such rather than
    as a success, for #133's reason: "every arm agreed" is true of a comparison
    that thinned nothing.
    """
    import pandas as pd

    corr_path = os.path.join(output_dir, "correlation_summary.csv")
    if not os.path.isfile(corr_path):
        return [], (
            f"SKIPPED: no {corr_path}; this config sets no clade_subsamples"
        )

    diffs = []
    corr = pd.read_csv(corr_path)
    expected_cols = {
        "arm", "seed", "max_samples", "clade", "thinned",
        "estimator", "population", "n_mutations", "count_fraction",
        "pearson_r", "rmse", "max_actual_count_full",
    }
    missing_cols = expected_cols - set(corr.columns)
    if missing_cols:
        return [
            f"correlation_summary.csv is missing column(s) {sorted(missing_cols)}"
        ], None
    if corr.empty:
        return [f"{corr_path} has no rows, but the file was requested"], None

    # One row per (arm, clade, estimator, population) collapses to the roster.
    roster = corr.drop_duplicates(subset=["arm", "clade"])
    clades_root = os.path.join(output_dir, "mat", "clades")
    n_thinned = 0
    n_controls = 0
    # Two kinds of arm, kept distinct because they support different claims: a
    # *degenerate* arm thinned nothing and so must be byte-identical to the full
    # tree, while a *truncating* arm actually thinned something and is the only
    # kind that says the machinery does the thing it exists for. Collapsing them
    # would let a run where nothing was ever thinned report success.
    degenerate_arms = []
    truncating_arms = set()
    arms = sorted(roster["arm"].unique())

    for arm in arms:
        arm_rows = roster[roster["arm"] == arm]
        unit = sorted(
            {str(c) for c in arm_rows.loc[arm_rows["thinned"], "clade"]}
        )
        arm_samples_dir = os.path.join(clades_root, arm)
        n_controls += int((~arm_rows["thinned"]).sum())

        if not unit:
            # An arm that thins nothing: legitimate, and its whole content is
            # that it must not have drawn anything.
            if os.path.isdir(arm_samples_dir):
                diffs.append(
                    f"{arm}: no clade is marked thinned, but "
                    f"{arm_samples_dir} exists"
                )
            degenerate_arms.append(arm)
            continue

        for _, row in arm_rows[arm_rows["thinned"]].iterrows():
            clade = str(row["clade"])
            samples_path = os.path.join(arm_samples_dir, f"{clade}_samples.txt")
            if not os.path.isfile(samples_path):
                diffs.append(
                    f"{arm}/{clade}: marked thinned but {samples_path} "
                    f"is missing"
                )
                continue

            n_thinned += 1
            full_path = os.path.join(clades_root, f"{clade}_samples.txt")
            with open(full_path) as f:
                full = [line.strip() for line in f if line.strip()]
            with open(samples_path) as f:
                drawn = [line.strip() for line in f if line.strip()]

            if not set(drawn) <= set(full):
                extra = sorted(set(drawn) - set(full))[:3]
                diffs.append(
                    f"{arm}/{clade}: drew {len(set(drawn) - set(full))} sample(s) "
                    f"not in the clade's list, e.g. {extra}"
                )
            if len(set(drawn)) != len(drawn):
                diffs.append(f"{arm}/{clade}: the drawn list has duplicates")

            cap = int(row["max_samples"])
            expected_n = min(len(full), cap)
            how = f"min({len(full)}, {cap})"
            # Strictly above the cap: a clade at or below it is untouched, so
            # its presence here means the arm claimed a clade it did not thin --
            # and that clade is no longer a control.
            if len(full) <= cap:
                diffs.append(
                    f"{arm}/{clade}: cap {cap} but the clade has only "
                    f"{len(full)} samples, so it is not thinned and must "
                    f"not appear in the arm"
                )
            if len(drawn) != expected_n:
                diffs.append(
                    f"{arm}/{clade}: drew {len(drawn)} samples, expected "
                    f"{how} = {expected_n}"
                )
            if len(drawn) != len(full):
                truncating_arms.add(arm)

        # Only unit clades may have arm-local per-clade files. A non-unit clade
        # appearing here means the fan-out thinned a clade the config never
        # named, and its "unchanged" rows are not.
        if os.path.isdir(arm_samples_dir):
            present = sorted(
                name[: -len("_samples.txt")]
                for name in os.listdir(arm_samples_dir)
                if name.endswith("_samples.txt")
            )
            off_unit = [c for c in present if c not in unit]
            if off_unit:
                diffs.append(
                    f"{arm}: {arm_samples_dir} holds sample lists for non-unit "
                    f"clade(s) {off_unit}; only {unit} should be thinned"
                )

    # The GLM must not be refit per arm.
    for arm in arms:
        glm_arm_dir = os.path.join(output_dir, "glm", arm)
        if os.path.isdir(glm_arm_dir):
            refit = sorted(
                name for name in os.listdir(glm_arm_dir)
                if name.startswith(("curated_counts", "master_table", "rates_table"))
            )
            if refit:
                diffs.append(
                    f"{arm}: glm/{arm}/ holds {refit}, so the neutral model was "
                    f"refit on the thinned data. An arm must read the full "
                    f"tree's fit unchanged."
                )

    # Check 5: grid invariance. `build_count_table` enumerates the full mutation
    # grid from `clade_founder_nts.csv` and fills 0, so an arm's grid must differ
    # from the full tree's in the *count* columns and in nothing else. Comparing
    # every other column row-for-row catches a clade dropping out of the grid, a
    # founder changing, `site_include_range` applied differently -- and, because
    # `exclude` and `masked_in_usher` are among the compared columns, it is also
    # the check that shows the shared codon mask is a no-op rather than a leak.
    #
    # Restricted to the clades the arm kept: an arm that excluded a clade
    # thinned below `min_clade_size` legitimately has fewer, and comparing the
    # whole file would report that intended difference as a grid corruption.
    COUNT_COLUMNS = [
        "actual_count",
        "count_terminal",
        "count_non_terminal",
        "mean_log_size",
    ]
    GRID_KEY = ["clade", "subset", "nt_site", "nt_mutation", "gene"]
    n_grids = 0
    full_grid_path = os.path.join(output_dir, "counts_all.csv")
    for arm in arms:
        arm_grid_path = os.path.join(output_dir, arm, "counts_all.csv")
        if not (os.path.isfile(full_grid_path) and os.path.isfile(arm_grid_path)):
            continue
        full_grid = pd.read_csv(full_grid_path)
        arm_grid = pd.read_csv(arm_grid_path)
        kept = set(arm_grid["clade"].unique())
        full_kept = full_grid[full_grid["clade"].isin(kept)]
        compare_cols = [c for c in full_grid.columns if c not in COUNT_COLUMNS]
        if list(arm_grid.columns) != list(full_grid.columns):
            diffs.append(
                f"{arm}: counts_all.csv columns differ from the full tree's "
                f"({list(arm_grid.columns)} vs {list(full_grid.columns)})"
            )
            continue
        if len(arm_grid) != len(full_kept):
            diffs.append(
                f"{arm}: counts_all.csv has {len(arm_grid)} rows over its "
                f"{len(kept)} clade(s), but the full tree has {len(full_kept)} "
                f"rows over the same clades. The grid is enumerated from the "
                f"founders and filled with 0, so it must not depend on "
                f"sampling depth."
            )
            continue
        n_grids += 1
        left = full_kept[compare_cols].sort_values(GRID_KEY).reset_index(drop=True)
        right = arm_grid[compare_cols].sort_values(GRID_KEY).reset_index(drop=True)
        unequal = [
            c for c in compare_cols
            if not left[c].equals(right[c])
            and not (left[c].isna() & right[c].isna() | (left[c] == right[c])).all()
        ]
        if unequal:
            first = unequal[0]
            bad = left.index[left[first] != right[first]]
            where = left.loc[bad[0], GRID_KEY].to_dict() if len(bad) else {}
            diffs.append(
                f"{arm}: counts_all.csv differs from the full tree's outside the "
                f"count columns, in {unequal}. First disagreement at {where}: "
                f"full={left.loc[bad[0], first] if len(bad) else '?'!r} vs "
                f"arm={right.loc[bad[0], first] if len(bad) else '?'!r}."
            )

    # Check 4: the per-clade normalization identity. `evol_time` is set so that
    # total expected synonymous count equals total observed synonymous count at
    # the training sites, and `genome_composition` counts *grid* rows -- which
    # check 5 just established are invariant to sampling depth. So
    # `K = sum(expected) / sum(actual)` over each clade's synonymous training
    # rows is a property of the grid and the shared rates alone, and must not
    # move with the cap. It is asserted per clade rather than
    # pooled: pooling lets one clade's K rise while another's falls.
    #
    # This is what makes an arm's fitness effects comparable to full depth at
    # all. A K that moved would mean the arm's expected counts were normalized
    # against a different total, so every `delta_fitness_ratio` would be shifted
    # by a factor no correlation against full depth could attribute.
    n_identities = 0
    full_exp_path = os.path.join(output_dir, "fitness", "expected_counts_by_clade.csv")

    def _clade_K(path):
        d = pd.read_csv(path)
        syn = d[(d["synonymous"] == True) & (d["exclude"] == False)]  # noqa: E712
        grouped = syn.groupby("clade")[["expected_count", "actual_count"]].sum()
        return {
            clade: row["expected_count"] / row["actual_count"]
            for clade, row in grouped.iterrows()
            if row["actual_count"] > 0
        }

    if os.path.isfile(full_exp_path):
        full_K = _clade_K(full_exp_path)
        for arm in arms:
            arm_exp_path = os.path.join(
                output_dir, "fitness", arm, "expected_counts_by_clade.csv"
            )
            if not os.path.isfile(arm_exp_path):
                continue
            arm_K = _clade_K(arm_exp_path)
            for clade, k_arm in sorted(arm_K.items()):
                if clade not in full_K:
                    diffs.append(
                        f"{arm}: clade {clade} has a normalization constant but "
                        f"the full tree does not, so the two cannot be compared"
                    )
                    continue
                k_full = full_K[clade]
                n_identities += 1
                if abs(k_arm - k_full) > 1e-10 * max(abs(k_full), 1.0):
                    diffs.append(
                        f"{arm}, clade {clade}: normalization constant "
                        f"sum(expected)/sum(actual) over synonymous training "
                        f"rows is {k_arm!r} against the full tree's {k_full!r} "
                        f"(relative difference "
                        f"{abs(k_arm - k_full) / abs(k_full):.3e}). The grid is "
                        f"invariant to sampling depth and the rates are shared, "
                        f"so this must not move."
                    )

    # A degenerate arm's aggregates must be byte-identical to the full tree's.
    n_compared = 0
    for arm in sorted(set(degenerate_arms)):
        pairs = [
            (os.path.join(output_dir, "mutation_counts", "aggregated.csv"),
             os.path.join(output_dir, "mutation_counts", arm, "aggregated.csv")),
            (os.path.join(output_dir, "counts_all.csv"),
             os.path.join(output_dir, arm, "counts_all.csv")),
            (os.path.join(output_dir, "aamut_fitness", "all_aamut_fitness.csv"),
             os.path.join(output_dir, "aamut_fitness", arm, "all_aamut_fitness.csv")),
        ]
        pcps_root = os.path.join(output_dir, "pcps")
        if os.path.isdir(pcps_root):
            for gene in sorted(os.listdir(pcps_root)):
                gene_dir = os.path.join(pcps_root, gene)
                if not os.path.isdir(gene_dir):
                    continue
                for name in ("all_pcps.csv.gz", "all_pcps_dasm_ready.csv.gz"):
                    pairs.append((
                        os.path.join(gene_dir, name),
                        os.path.join(gene_dir, arm, name),
                    ))
        for full_path, arm_path in pairs:
            if not (os.path.isfile(full_path) and os.path.isfile(arm_path)):
                continue
            n_compared += 1
            with open(full_path, "rb") as f:
                full_bytes = f.read()
            with open(arm_path, "rb") as f:
                arm_bytes = f.read()
            if full_bytes != arm_bytes:
                diffs.append(
                    f"degenerate arm {arm}: {os.path.relpath(arm_path, output_dir)} "
                    f"is not byte-identical to "
                    f"{os.path.relpath(full_path, output_dir)} "
                    f"({len(arm_bytes)} vs {len(full_bytes)} bytes)"
                )

    # correlation_summary.csv is the headline deliverable, and the two things a
    # run can check about it are that every arm appears and that its
    # coefficients rest on a population the reader can see. A coefficient
    # reported over an unstated n is the failure this table was designed against.
    #
    # Every row must carry its n, including the empty ones: a row with a
    # coefficient and no n is unreadable, and a row silently dropped for having
    # an empty population is indistinguishable from one never asked.
    if corr["n_mutations"].isna().any():
        diffs.append(
            "correlation_summary.csv has row(s) with no n_mutations; a "
            "coefficient is not interpretable without the population it "
            "was computed on"
        )
    has_coef = corr["pearson_r"].notna()
    if (has_coef & (corr["n_mutations"].fillna(0) < 3)).any():
        bad = corr[has_coef & (corr["n_mutations"].fillna(0) < 3)]
        diffs.append(
            f"correlation_summary.csv reports {len(bad)} coefficient(s) "
            f"over fewer than 3 mutations, where Pearson r is undefined"
        )
    # A control clade reproducing full depth is the end-to-end evidence that
    # an arm did not reach a clade its config never named.
    control_moved = corr[(~corr["thinned"]) & (corr["rmse"].fillna(0) > 0)]
    if len(control_moved):
        diffs.append(
            f"correlation_summary.csv shows {len(control_moved)} control "
            f"row(s) (clades outside an arm's unit) whose fitness effects "
            f"differ from full depth: the arm reached a clade the config "
            f"never named"
        )
    thinned_rows = corr[corr["thinned"] & (corr["n_mutations"] > 0)]
    n_corr_thinned = len(thinned_rows)
    maxcount = int(corr["max_actual_count_full"].max()) if len(corr) else 0
    if not n_corr_thinned:
        corr_note = (
            f"{len(corr)} row(s) but VACUOUS -- no thinned (arm, clade) "
            f"pair retained a scored mutation to compare"
        )
    else:
        corr_note = (
            f"{len(corr)} row(s), {n_corr_thinned} populated thinned "
            f"row(s), {n_controls} control (arm, clade) pair(s) all matching "
            f"full depth"
        )
        if maxcount <= 1:
            corr_note += (
                f"; NOT A NOISE MEASUREMENT -- max full-depth actual_count "
                f"is {maxcount}, so the coefficients are arithmetic"
            )

    n_arms = len(arms)
    if not truncating_arms:
        note = (
            f"VACUOUS: none of the {n_arms} arm(s) thinned a clade, so "
            f"nothing here compares a subsampled arm against full depth "
            f"({len(degenerate_arms)} degenerate)"
        )
    elif not degenerate_arms:
        note = (
            f"{n_arms} arm(s): {len(truncating_arms)} truncating, but none "
            f"degenerate -- no arm pins the byte-identity of the ordinary path "
            f"({n_thinned} thinned (arm, clade) pair(s))"
        )
    else:
        note = (
            f"{n_arms} arm(s): {len(truncating_arms)} truncating, "
            f"{len(degenerate_arms)} degenerate "
            f"({n_compared} file(s) byte-compared); {n_thinned} thinned "
            f"(arm, clade) pair(s); {n_grids} grid(s) invariant "
            f"outside the count columns; {n_identities} per-clade "
            f"normalization constant(s) unmoved; correlations: {corr_note}"
        )
    return diffs, note


def validate_gzip_reproducibility(output_dir):
    """Every gzip this pipeline *writes* carries mtime=0, not mtime=now.

    pandas' default gzip output embeds the wall-clock time, so an unchanged
    re-run yields different bytes -- and `data-central` manifests pin md5/xxh3
    per file, so that reads as a data change. `modules/pcpio.py` defines the
    policy; this checks the artifacts rather than the writers, which is the
    whole point: it covers any future writer that forgets, including one added
    to a rule nobody thought of as a compression call site.

    That is not a hypothetical failure mode. v12 shipped
    `mat/filtered_metadata.tsv.gz` with mtime=now baked in -- the released
    public tree's copy reads 1787704712 -- because the policy lived at the PCP
    call sites and this one writer never adopted it. Nothing could see it: the
    payload is correct, every consumer reads the decompressed stream, and no
    output-level check compared bytes across runs.

    **Symlinks are skipped, and that exclusion is load-bearing.** `link_inputs`
    symlinks the upstream MAT and its metadata into `mat/` as `.pb.gz` /
    `.tsv.gz`; those are external inputs whose headers this pipeline does not
    control, so asserting on them would fail for reasons no change here could
    fix. Only regular files -- the ones a rule actually wrote -- are checked.
    """
    import datetime
    import struct

    differences = []
    checked = 0
    skipped_links = 0
    for path in sorted(Path(output_dir).rglob("*.gz")):
        if path.is_symlink():
            skipped_links += 1
            continue
        if not path.is_file():
            continue
        with open(path, "rb") as handle:
            header = handle.read(8)
        if len(header) < 8 or header[:2] != b"\x1f\x8b":
            differences.append(
                f"{path.relative_to(output_dir)} ends in .gz but has no gzip "
                f"magic, so it is not the file its name claims"
            )
            continue
        checked += 1
        mtime = struct.unpack("<I", header[4:8])[0]
        if mtime != 0:
            stamp = datetime.datetime.utcfromtimestamp(mtime)
            differences.append(
                f"{path.relative_to(output_dir)} embeds gzip mtime={mtime} "
                f"({stamp} UTC) rather than 0, so an unchanged re-run of the "
                f"rule that wrote it produces a different md5; it needs "
                f"compression=pcpio.REPRODUCIBLE_GZIP"
            )

    summary = (
        f"Gzip reproducibility: {checked} written .gz file(s) all carry "
        f"mtime=0"
        + (f", {skipped_links} symlinked input(s) skipped" if skipped_links else "")
        if checked
        else "Gzip reproducibility: no written .gz files found (VACUOUS)"
    )
    return differences, summary


def validate_masked_nt_sites(output_dir):
    """Every PCP gene's clade-independent nucleotide mask is well formed.

    The other half of #144's coordinate contract (#153). Unlike the censor
    table, this one is **non-empty on the test data** -- 23 rows for S, 104 for
    ORF1ab, 39 for ORF1b, 1 for E on the v12 test tree -- so a run can check the
    rows themselves rather than only the wrapper.

    Two things here are not restatements of the script's own guards, because
    they are properties of the output *tree* rather than of one rule's inputs.
    Through v12 there were three: the pair on disk against
    ``{gene}_codon_sites_to_mask.txt``, which #158 retired. The over-mask factor
    below is still reported, and is now derived from this file alone rather than
    from a counterparty.

    * ``nt_index`` is in range for the sequence the consumer actually gets.
      Checked against the length of this gene's founder slices, which is the
      coordinate system the PCP columns are in -- a file whose indices were
      right for a *different* gene's CDS would pass every check inside the rule
      and be unusable.
    * The two mask files share one coordinate space. Their ``nt_index`` columns
      have to mean the same thing, since a training run applies both, so every
      ``nt_site`` the two files share must get the same ``nt_index`` set from
      each -- the bound check alone would pass two files built from different
      CDS blocks for one gene. The sites themselves are *not* asserted disjoint
      (see ``validate_censor_table``). Vacuous on the test data, where the
      censor table is empty for every gene, and reported as such rather than as
      a clean intersection.

    Deliberately does **not** re-derive which sites should be masked. That would
    be a second implementation of ``masking.global_masked_site_reasons``
    agreeing with itself; the independent derivation already runs inside the
    rule, against ``counts_all.csv``.
    """
    import pandas as pd

    pcps_root = os.path.join(output_dir, "pcps")
    if not os.path.isdir(pcps_root):
        return [], f"SKIPPED: no {pcps_root}, so no nucleotide masks to validate"

    genes = sorted(
        name for name in os.listdir(pcps_root)
        if os.path.isdir(os.path.join(pcps_root, name))
    )
    if not genes:
        return [], f"SKIPPED: no per-gene PCP directories under {pcps_root}"

    valid_reasons = {"sites_to_exclude", "vcf_masked_sites", "site_include_range"}
    expected_columns = ["nt_site", "nt_index", "reason"]

    def founder_slice_length(gene):
        """Length of this gene's founder slices, or None if unavailable.

        Also reports a disagreement *between* slices, which would mean the
        founders themselves are inconsistent -- worth catching here since this
        is the only place the mask and the founders are compared.
        """
        gene_founders = os.path.join(output_dir, "clade_founders", gene)
        if not os.path.isdir(gene_founders):
            return None, None
        lengths = set()
        for name in sorted(os.listdir(gene_founders)):
            if not name.endswith(".fa"):
                continue
            with open(os.path.join(gene_founders, name)) as f:
                sequence = "".join(
                    line.strip() for line in f if not line.startswith(">")
                )
            lengths.add(len(sequence))
        if not lengths:
            return None, None
        if len(lengths) > 1:
            return None, sorted(lengths)
        return lengths.pop(), None

    differences = []
    per_gene = []
    total_masked_nt = 0
    total_codon_nt = 0
    for gene in genes:
        table_path = os.path.join(pcps_root, gene, "masked_nt_sites.csv")

        if not os.path.isfile(table_path):
            differences.append(f"nucleotide mask missing for {gene}: {table_path}")
            continue

        table = pd.read_csv(table_path)
        if list(table.columns) != expected_columns:
            differences.append(
                f"{gene} nucleotide mask columns are {list(table.columns)}, "
                f"expected {expected_columns}"
            )
            continue

        unknown = set(table["reason"]) - valid_reasons
        if unknown:
            differences.append(
                f"{gene} nucleotide mask has reasons outside the closed "
                f"vocabulary {sorted(valid_reasons)}: {sorted(unknown)}"
            )

        total_masked_nt += int(table["nt_index"].nunique())
        total_codon_nt += 3 * len({int(index) // 3 + 1 for index in table["nt_index"]})

        keys = list(zip(table["nt_index"], table["reason"]))
        if keys != sorted(keys):
            differences.append(
                f"{gene} nucleotide mask is not sorted by (nt_index, reason); "
                f"the sort is what makes the file byte-reproducible"
            )
        if len(set(keys)) != len(keys):
            differences.append(
                f"{gene} nucleotide mask repeats an (nt_index, reason) pair, so "
                f"its sort key is not a total order"
            )

        # #158 retired {gene}_codon_sites_to_mask.txt, so the check that used
        # to sit here -- that widening this file reproduced that one, as the
        # two now sat on disk -- has no counterparty. Its absence must be
        # visible rather than merely gone: a stale codon file left behind by an
        # older run would be read by nothing and would silently reassure
        # anybody who looked at the directory.
        stale_codon_mask = os.path.join(
            output_dir, f"{gene}_codon_sites_to_mask.txt"
        )
        if os.path.isfile(stale_codon_mask):
            differences.append(
                f"{gene} still has {stale_codon_mask}. #158 retired the codon "
                f"mask; a surviving copy is a stale artifact of an older run, "
                f"and no rule reads it or keeps it in step with "
                f"masked_nt_sites.csv."
            )

        # nt_index must index the sequence the consumer is handed.
        slice_length, mixed = founder_slice_length(gene)
        if mixed is not None:
            differences.append(
                f"{gene}'s founder slices have differing lengths {mixed}, so the "
                f"nucleotide mask's index range cannot be checked against them"
            )
        elif slice_length is None:
            differences.append(
                f"{gene} has a nucleotide mask but no clade_founders/{gene}/*.fa, "
                f"so its nt_index range cannot be checked against the sequence "
                f"a consumer indexes into"
            )
        elif len(table) and (
            table["nt_index"].min() < 0 or table["nt_index"].max() >= slice_length
        ):
            differences.append(
                f"{gene} nucleotide mask has nt_index outside "
                f"[0, {slice_length}) -- the length of its founder slices, which "
                f"is the coordinate system the PCP sequences use: min "
                f"{table['nt_index'].min()}, max {table['nt_index'].max()}"
            )

        # One coordinate space across the two mask files. Two checks, because
        # the bound alone is a weak proxy: it would pass two files whose
        # nt_index columns were computed from *different* CDS blocks for the
        # same gene, which is the realistic staleness (rebuilding one rule
        # after a `pcp_gene_cds_blocks` change and not the other). So for every
        # nt_site the two files share, their nt_index sets must be equal --
        # both invert the same blocks, and the censor table repeats a site per
        # clade with the same indices.
        censor_path = os.path.join(pcps_root, gene, "censored_mutations.csv")
        censor_note = ""
        if os.path.isfile(censor_path):
            censored = pd.read_csv(censor_path, keep_default_na=False)
            if not len(censored):
                # Legitimate and the CI case: the test clades carry no UShER
                # yaml block, so the censor table is empty for every gene and
                # the agreement below compares nothing. Said out loud rather
                # than reported as "0 shared", which reads like a checked
                # disagreement-free intersection.
                censor_note = "/censor empty"
            else:
                if slice_length is not None and (
                    censored["nt_index"].max() >= slice_length
                ):
                    differences.append(
                        f"{gene}'s censor table has nt_index beyond its founder "
                        f"slice length {slice_length}; the two mask files must "
                        f"be in one coordinate space"
                    )
                shared = sorted(set(censored["nt_site"]) & set(table["nt_site"]))
                censor_note = f"/{len(shared)} shared"
                here = table.groupby("nt_site")["nt_index"].apply(
                    lambda s: frozenset(int(i) for i in s)
                )
                there = censored.groupby("nt_site")["nt_index"].apply(
                    lambda s: frozenset(int(i) for i in s)
                )
                disagree = [
                    (site, sorted(here[site]), sorted(there[site]))
                    for site in shared
                    if here[site] != there[site]
                ]
                if disagree:
                    differences.append(
                        f"{gene}: {len(disagree)} nt_site(s) get different "
                        f"nt_index values in masked_nt_sites.csv and "
                        f"censored_mutations.csv, so the two mask files are "
                        f"not in one coordinate space: {disagree[:5]}"
                    )

        per_gene.append(
            f"{gene} {len(table)}r/{table['nt_site'].nunique()}s" + censor_note
        )

    # Reported as masked *positions* against the span they would occupy at
    # codon granularity, because that difference is the whole point of the file
    # -- and because a row count would overstate it: a site carrying two
    # reasons is two rows and one position. Self-derived since #158: the codon
    # span comes from widening this file's own indices, not from a second file.
    over_mask = (total_codon_nt / total_masked_nt) if total_masked_nt else float("nan")
    return differences, (
        f"Nucleotide masks: {len(genes)} gene(s), "
        + ", ".join(per_gene)
        + (
            f"; {total_masked_nt} masked nt against {total_codon_nt} they "
            f"would occupy at codon granularity ({over_mask:.2f}x over-mask "
            f"avoided)"
            if total_masked_nt
            else "; empty for every gene"
        )
    )


def validate_nt_filter_superset(output_dir, max_valid_rows=200000):
    """The nucleotide drop rule keeps a superset of what the codon rule kept.

    #158's central claim, and the only end-to-end evidence for it. Every masked
    nucleotide lies in a masked codon by construction, so an unmasked codon
    contains no masked nucleotide, so any difference the codon rule finds is
    also a difference at an unmasked index. The containment is therefore
    guaranteed -- but it is guaranteed by an argument, and this is what checks
    the shipped script against it.

    Two things about the shape. The codon set is **constructed** as the
    widening of this file's own indices, not read from
    ``{gene}_codon_sites_to_mask.txt``: #158 deleted that file, and the guard
    that used to assert the two agreed went with it, so the widening is the
    only definition left. And ``keep_nt`` is cross-checked against the count
    the rule actually wrote (``after_mask_filter`` in
    ``all_dasm_filter_stats.json``), so this validator cannot agree with itself
    while disagreeing with the pipeline.

    **VACUOUS on the test data, and reported as such.** Zero PCPs are recovered
    for every test gene -- S 8/8, ORF1ab 23/23, ORF1b 13/13, E 1/1 -- because
    no test-data PCP mutates an unmasked nucleotide inside a masked codon. So a
    pass here is compatible with the filter being codon-granular. Saying
    "VACUOUS" rather than printing a reassuring count is the standing
    requirement of CLAUDE.md patterns 10, 12 and 15;
    ``tests/test_dasm_ready_nt_filter.py`` is the coverage that is not vacuous.
    """
    import pandas as pd

    pcps_root = os.path.join(output_dir, "pcps")
    if not os.path.isdir(pcps_root):
        return [], f"SKIPPED: no {pcps_root}"

    genes = sorted(
        name for name in os.listdir(pcps_root)
        if os.path.isfile(os.path.join(pcps_root, name, "all_pcps.csv.gz"))
        and os.path.isfile(os.path.join(pcps_root, name, "masked_nt_sites.csv"))
    )
    if not genes:
        return [], f"SKIPPED: no aggregate PCPs plus mask under {pcps_root}"

    def is_valid(parent, child):
        """Filters 1-5 of curate_pcps_for_dasm.py, which this rule shares."""
        if not parent or not child or len(parent) != len(child):
            return False
        if len(parent) % 3 != 0:
            return False
        if "N" in parent.upper() or "N" in child.upper():
            return False
        for sequence in (parent, child):
            for i in range(0, len(sequence), 3):
                if sequence[i : i + 3] in _STOP_CODONS:
                    return False
        return True

    differences = []
    per_gene = []
    total_recovered = 0
    for gene in genes:
        gene_dir = os.path.join(pcps_root, gene)
        mask = pd.read_csv(os.path.join(gene_dir, "masked_nt_sites.csv"))
        masked = {int(index) for index in mask["nt_index"]}
        masked_codons = {index // 3 for index in masked}

        pcps = pd.read_csv(
            os.path.join(gene_dir, "all_pcps.csv.gz"), usecols=["parent", "child"]
        )
        pairs = [
            (str(parent), str(child))
            for parent, child in zip(pcps["parent"], pcps["child"])
        ]
        valid = [pair for pair in pairs if is_valid(*pair)]
        if len(valid) > max_valid_rows:
            # Stated rather than skipped silently: this validator is for the
            # test tree, and re-running both predicates over a production
            # gene's millions of PCPs is not what it is for.
            per_gene.append(f"{gene} NOT RUN ({len(valid)} valid rows)")
            continue

        keep_nt, keep_codon = set(), set()
        for row, (parent, child) in enumerate(valid):
            differing = [i for i, (p, c) in enumerate(zip(parent, child)) if p != c]
            if any(i not in masked for i in differing):
                keep_nt.add(row)
            if any(i // 3 not in masked_codons for i in differing):
                keep_codon.add(row)

        dropped_but_kept = sorted(keep_codon - keep_nt)
        if dropped_but_kept:
            differences.append(
                f"{gene}: {len(dropped_but_kept)} PCP(s) the codon rule keeps "
                f"are dropped by the nucleotide rule (rows "
                f"{dropped_but_kept[:5]}), so it is not a superset. Every "
                f"masked nucleotide lies in a masked codon, so this cannot "
                f"happen unless the mask files disagree."
            )

        stats_path = os.path.join(gene_dir, "all_dasm_filter_stats.json")
        if os.path.isfile(stats_path):
            with open(stats_path) as f:
                stats = json.load(f)
            if stats.get("after_mask_filter") != len(keep_nt):
                differences.append(
                    f"{gene}: this validator's nucleotide predicate keeps "
                    f"{len(keep_nt)} PCPs but the rule wrote "
                    f"{stats.get('after_mask_filter')} "
                    f"(after_mask_filter). The check above is then measuring "
                    f"something the pipeline did not do."
                )
            if stats.get("num_masked_sites") != len(masked):
                differences.append(
                    f"{gene}: the rule recorded "
                    f"{stats.get('num_masked_sites')} masked sites but "
                    f"masked_nt_sites.csv has {len(masked)} distinct "
                    f"nt_index. num_masked_sites must be distinct indices, "
                    f"not rows."
                )

        recovered = len(keep_nt - keep_codon)
        total_recovered += recovered
        per_gene.append(
            f"{gene} {len(keep_nt)}/{len(valid)} kept, +{recovered}"
        )

    if differences:
        return differences, None
    verdict = (
        "VACUOUS (0 PCPs recovered on this tree, so a codon-granular filter "
        "would pass this check identically; see "
        "tests/test_dasm_ready_nt_filter.py)"
        if total_recovered == 0
        else f"{total_recovered} PCPs recovered by nucleotide granularity"
    )
    return [], f"nt filter keeps a superset: {', '.join(per_gene)} -- {verdict}"


def validate_censor_table(output_dir, yaml_path="data/usher_masked_sites.yaml"):
    """Every PCP gene's censor table is well formed and its roster is complete.

    The censor table (#144) carries the two *clade-specific* UShER reasons for
    DASM training. On the test data it is **empty for every gene** -- ``max_clades:
    3`` gives 19A/19B/20A and the yaml's earliest clade is 20B -- so the row-level
    properties are covered by ``tests/test_censor_table.py`` and cannot be
    asserted here. What a run *can* assert, and what is non-vacuous even when the
    table is empty, is the roster: a clade with nothing censored contributes zero
    rows, so the sidecar is the only thing that distinguishes it from a mistyped
    clade name. It must name every clade the run processed -- checked as an
    equality against ``clade_founders/{gene}/*.fa`` rather than as a subset of
    clade_counts.csv, since the latter is a superset of what any run processes
    and so cannot see a roster that drops a clade.

    Also checks that the two masking outputs are both present. They carry
    different exclusion reasons -- the clade-specific two here, the
    clade-independent three in ``pcps/{gene}/masked_nt_sites.csv`` -- and a
    training run must apply **both**. Through v12 the counterparty was
    ``{gene}_codon_sites_to_mask.txt`` at codon granularity; #158 retired it, so
    the pair is now at one granularity. Note the two are deliberately *not*
    asserted disjoint: a site can be both clade-masked in the yaml and in the
    ProblematicSites VCF (32 such pairs on the v11 gisaid-and-public tree), so
    disjointness is false on real data.
    """
    import pandas as pd

    pcps_root = os.path.join(output_dir, "pcps")
    if not os.path.isdir(pcps_root):
        return [], f"SKIPPED: no {pcps_root}, so no censor tables to validate"

    genes = sorted(
        name for name in os.listdir(pcps_root)
        if os.path.isdir(os.path.join(pcps_root, name))
    )
    if not genes:
        return [], f"SKIPPED: no per-gene PCP directories under {pcps_root}"

    # Two clade sets, checked in two different directions, because they fail
    # differently.
    #
    # `adequate_clades` is every clade clade_counts.csv calls adequate. It is a
    # *superset* of what a run processes -- `clades_w_adequate_counts` then
    # applies `clades_to_exclude` and truncates to `max_clades`, and both are set
    # in shipped configs (config.yaml excludes 21A; config_test_data.yaml caps at
    # 3) -- so it can only be used to catch a roster naming a clade that is not a
    # clade at all. Asserting the roster equals it would fail every correct run.
    #
    # `clade_founders/{gene}/*.fa` is the set the run actually processed for this
    # gene: the Snakefile materializes one founder slice per
    # `clades_w_adequate_counts` clade, which is the same list `censor_table.py`
    # writes as its roster. That admits an *equality* check, and equality is the
    # point -- the roster's whole job is to make "clade processed, nothing
    # censored" distinguishable from "clade never processed", which a
    # subset-of-a-superset test cannot see. Without it a roster silently missing
    # a processed clade passes, which is the vacuity this function exists to
    # prevent.
    clade_counts = os.path.join(output_dir, "mat", "clade_counts.csv")
    adequate_clades = None
    if os.path.isfile(clade_counts):
        counts = pd.read_csv(clade_counts)
        clade_col = next(
            (c for c in counts.columns if c.startswith("Nextstrain_clade")), None
        )
        if clade_col is not None:
            adequate_clades = set(
                counts[counts["adequate_sample_counts"] == True][clade_col].dropna()
            )

    def processed_clades_for(gene):
        """The clades this run built founder slices for, or None if unavailable."""
        gene_founders = os.path.join(output_dir, "clade_founders", gene)
        if not os.path.isdir(gene_founders):
            return None
        return {
            name[: -len(".fa")]
            for name in os.listdir(gene_founders)
            if name.endswith(".fa")
        }

    differences = []
    total_rows = 0
    roster_size = 0
    for gene in genes:
        table_path = os.path.join(pcps_root, gene, "censored_mutations.csv")
        roster_path = os.path.join(pcps_root, gene, "censored_mutations.clades.txt")
        global_mask = os.path.join(pcps_root, gene, "masked_nt_sites.csv")

        if not os.path.isfile(table_path):
            differences.append(f"censor table missing for {gene}: {table_path}")
            continue
        if not os.path.isfile(roster_path):
            differences.append(f"censor clade roster missing for {gene}: {roster_path}")
            continue
        if not os.path.isfile(global_mask):
            differences.append(
                f"{gene} has a censor table but no {global_mask}. A training "
                f"run must apply both -- the censor table carries only the two "
                f"clade-specific UShER reasons, not the VCF/config/range ones."
            )

        # keep_default_na=False is the file's contract: a whole-site mask writes
        # empty strings, and pandas' defaults would turn them into NaN so that a
        # `from_nt == ""` test silently matches nothing.
        table = pd.read_csv(table_path, keep_default_na=False)
        expected_columns = ["clade", "nt_site", "nt_index", "from_nt", "to_nt"]
        if list(table.columns) != expected_columns:
            differences.append(
                f"{gene} censor table columns are {list(table.columns)}, expected "
                f"{expected_columns}"
            )
            continue
        total_rows += len(table)

        blank_from = table["from_nt"] == ""
        blank_to = table["to_nt"] == ""
        if not (blank_from == blank_to).all():
            differences.append(
                f"{gene} censor table has rows with exactly one of from_nt/to_nt "
                f"populated; a row must have both or neither"
            )

        roster = [line for line in open(roster_path).read().splitlines() if line]
        roster_size = max(roster_size, len(roster))
        if roster != sorted(roster):
            differences.append(f"{gene} censor clade roster is not sorted")
        if len(roster) != len(set(roster)):
            differences.append(f"{gene} censor clade roster has duplicates")
        if adequate_clades is not None and set(roster) - adequate_clades:
            differences.append(
                f"{gene} censor clade roster names clades absent from "
                f"clade_counts.csv: {sorted(set(roster) - adequate_clades)}"
            )

        processed = processed_clades_for(gene)
        if processed is None:
            differences.append(
                f"{gene} has a censor table but no clade_founders/{gene}/ "
                f"directory, so its roster cannot be checked for completeness. "
                f"The rule declares those founders as inputs, so they must exist "
                f"wherever the table does."
            )
        elif set(roster) != processed:
            missing = sorted(processed - set(roster))
            extra = sorted(set(roster) - processed)
            differences.append(
                f"{gene} censor clade roster does not match the clades this run "
                f"processed (clade_founders/{gene}/*.fa): missing {missing}, "
                f"unexpected {extra}. A clade omitted from the roster is "
                f"indistinguishable to a consumer from one that was never "
                f"processed, so 'nothing censored here' would read as 'unknown "
                f"clade'."
            )
        missing_from_roster = set(table["clade"]) - set(roster)
        if missing_from_roster:
            differences.append(
                f"{gene} censor table has rows for clades absent from its roster: "
                f"{sorted(missing_from_roster)}. The roster is what lets a "
                f"consumer tell an empty clade from a mistyped one, so it must "
                f"be a superset of the rows."
            )

    # The roster size is reported alongside the row count so that "0 rows" reads
    # as "checked N clades and none had a mask" rather than as "checked nothing".
    return differences, (
        f"Censor tables: {len(genes)} gene(s), {total_rows} row(s) total, "
        f"{roster_size} clade(s) per roster"
        + (" (empty on the test clades, as expected)" if total_rows == 0 else "")
    )


def default_output_dir():
    """Best-guess test output dir when none is given.

    The Snakefile appends the ``VERSION`` to ``output_dir`` (e.g.
    ``results/test_data`` -> ``results/test_data_v3``), so the bare
    ``results/test_data`` never exists. Prefer the versioned directory, then
    any ``results/test_data*``, falling back to the unversioned name.
    """
    import glob
    versioned = None
    try:
        with open('VERSION') as vf:
            versioned = f"results/test_data_{vf.read().strip()}"
        if os.path.isdir(versioned):
            return versioned
    except OSError:
        pass
    candidates = sorted(glob.glob('results/test_data*'))
    fallback = candidates[-1] if candidates else 'results/test_data'
    # Announce the fallback loudly (#88). Immediately after a version bump the
    # VERSION directory does not exist yet, so this silently validated the
    # *previous* version's outputs and reported success -- the failure #88 is
    # about. The fallback is kept (validating an older run on purpose is
    # legitimate) but it can no longer happen quietly. Pass an explicit path or
    # OUTPUT_DIR to bypass this entirely.
    if versioned and fallback != versioned:
        print(
            f"WARNING: {versioned} (from VERSION) does not exist; falling back to "
            f"{fallback}. These are DIFFERENT pipeline versions -- a pass here says "
            f"nothing about {versioned}. Re-run the pipeline, or pass an explicit "
            f"output directory.",
            file=sys.stderr,
        )
    return fallback


def main():
    """Run validation."""
    import os
    import subprocess

    # Determine output directory from args, env var, or default
    output_dir = (
        sys.argv[1] if len(sys.argv) > 1
        else os.environ.get('OUTPUT_DIR') or default_output_dir()
    )
    # Always name the directory being validated: "all checks passed" is
    # meaningless without knowing which version produced the outputs (#88).
    print(f"Validating {output_dir}")

    # Generate current summary
    result = subprocess.run(
        ['python', 'workflow/scripts/test_summary.py', output_dir],
        capture_output=True,
        text=True
    )
    
    if result.returncode != 0:
        print(f"Failed to generate test summary: {result.stderr}")
        sys.exit(1)
    
    actual = json.loads(result.stdout)
    
    # Load expected summary
    expected_path = Path('data/test_data/expected_summary.json')
    if not expected_path.exists():
        print(f"Expected summary not found at {expected_path}")
        print("Current summary:")
        print(json.dumps(actual, indent=2))
        sys.exit(1)
    
    expected = load_json(expected_path)
    
    # Compare
    differences = compare_summaries(actual, expected)

    # Independently validate per-clade UShER masking against the committed yaml
    # (the test clades carry no UShER masks): both whole-site masks and the
    # optional directional mutation masks, each applied in one clade but not
    # another.
    site_mask_diffs, site_mask_summary = validate_usher_site_masking()
    mut_mask_diffs, mut_mask_summary = validate_usher_mutation_masking(output_dir)
    reversion_diffs, reversion_summary = validate_reversion_masking(output_dir)
    global_mask_diffs, global_mask_summary = validate_global_mask_all_clades(
        output_dir
    )
    orf1ab_diffs, orf1ab_summary = validate_orf1ab_founder(output_dir)
    orf1b_diffs, orf1b_summary = validate_orf1b_founder_slice(output_dir)
    glm_syn_diffs, glm_syn_summary = validate_glm_synonymous_training(output_dir)
    codon_bg_diffs, codon_bg_summary = validate_founder_codon_background(output_dir)
    era_diffs, era_summary = validate_era_rate_tables(output_dir)
    serving_diffs, serving_summary = validate_serving_model(output_dir)
    censor_diffs, censor_summary = validate_censor_table(output_dir)
    nt_mask_diffs, nt_mask_summary = validate_masked_nt_sites(output_dir)
    superset_diffs, superset_summary = validate_nt_filter_superset(output_dir)
    gzip_diffs, gzip_summary = validate_gzip_reproducibility(output_dir)
    rtt_diffs, rtt_summary = validate_root_to_tip_cloud(output_dir)
    cutoff_diffs, cutoff_summary = validate_cutoff_pcps(output_dir)
    arm_diffs, arm_summary = validate_subsample_arms(output_dir)
    whole_diffs, whole_summary = validate_whole_unit_trees(output_dir)
    wpcp_diffs, wpcp_summary = validate_whole_pcps(output_dir)
    differences += (
        site_mask_diffs + mut_mask_diffs + reversion_diffs + global_mask_diffs
        + orf1ab_diffs + orf1b_diffs + glm_syn_diffs + codon_bg_diffs + era_diffs
        + serving_diffs
        + censor_diffs + nt_mask_diffs + superset_diffs + gzip_diffs
        + rtt_diffs + cutoff_diffs + arm_diffs + whole_diffs + wpcp_diffs
    )

    if differences:
        print("VALIDATION FAILED!")
        print("\nDifferences found:")
        for diff in differences:
            print(f"  - {diff}")
        print("\nActual summary:")
        print(json.dumps(actual, indent=2))
        sys.exit(1)
    else:
        print("✓ All validation checks passed!")
        print(f"  - Total PCPs: {actual['pcp_summary']['total_pcps']}")
        print(f"  - Total clades: {actual['clade_counts_summary']['total_clades']}")
        print(f"  - Total sequences: {actual['clade_counts_summary']['total_sequences']}")
        if actual.get('rates_table_summary'):
            print(f"  - Rates table rows: {actual['rates_table_summary']['num_rows']}")
        if actual.get('clade_founder_nts_summary'):
            print(f"  - Clade founder nucleotides: {actual['clade_founder_nts_summary']['num_rows']}")
        if actual.get('aamut_fitness_summary'):
            print(f"  - AA mutation fitness rows: {actual['aamut_fitness_summary']['num_rows']}")
            print(f"  - AA mutation fitness clade files: {actual['aamut_fitness_summary']['num_clade_files']}")
        if site_mask_summary:
            print(f"  - UShER per-clade site mask: {site_mask_summary}")
        if mut_mask_summary:
            print(f"  - UShER per-clade mutation mask: {mut_mask_summary}")
        if reversion_summary:
            print(f"  - Founder->reference reversions: {reversion_summary}")
        if global_mask_summary:
            print(f"  - Global nt mask (all-clades): {global_mask_summary}")
        if orf1ab_summary:
            print(f"  - {orf1ab_summary}")
        if orf1b_summary:
            print(f"  - {orf1b_summary}")
        if glm_syn_summary:
            print(f"  - {glm_syn_summary}")
        if codon_bg_summary:
            print(f"  - {codon_bg_summary}")
        if era_summary:
            print(f"  - Era rate tables: {era_summary}")
        if serving_summary:
            print(f"  - Serving model: {serving_summary}")
        if censor_summary:
            print(f"  - {censor_summary}")
        if nt_mask_summary:
            print(f"  - {nt_mask_summary}")
        if superset_summary:
            print(f"  - {superset_summary}")
        if gzip_summary:
            print(f"  - {gzip_summary}")
        if rtt_summary:
            print(f"  - {rtt_summary}")
        if cutoff_summary:
            print(f"  - Date-cutoff PCPs: {cutoff_summary}")
        if arm_summary:
            print(f"  - Clade-subsampling arms: {arm_summary}")
        if whole_summary:
            print(f"  - Whole-unit trees: {whole_summary}")
        if wpcp_summary:
            print(f"  - Whole-unit PCPs: {wpcp_summary}")
        sys.exit(0)


if __name__ == "__main__":
    main()