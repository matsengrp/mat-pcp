#!/usr/bin/env python3
"""How far each date cutoff's neutral model sits from the full tree's (#165).

EPIC #162 makes each cutoff a self-contained training world, which means each
cutoff refits the GLM on only the sequences collected before it. Whether that
refit is usable is a question about *how far it moved*, and the answer differs
by era and by cutoff: a cutoff whose corpus is nearly the whole tree should
barely move, while an era represented by a single clade may move a long way.
This table is that measurement, and it is i3's input for deciding what should
serve a thinly-fitted cell -- which is why no choice is made here.

Defined on the **384-row shipped rates table** (``mut_type,motif,unpaired,rate``)
rather than the 512-row ``master_table``: the comparison is about what consumers
actually read.

Two columns that look redundant are not. ``pearson_r`` can sit at 0.999 while a
handful of individual rates move several-fold, and it is those cells, not the
overall correlation, that would distort a cutoff's fitness estimates. So the
per-parameter columns (``max_abs_log2_fold_change``, ``n_params_over_2x``) are
reported beside the correlations.

**Non-positive rates.** ``log2(a/b)`` is undefined when either side is at or
below zero, and the data contains such cells -- the public tree's full Omicron
table carries two (``TG/GTA``). Rather than emit ``nan`` or ``inf``, those cells
are excluded from the fold-change aggregates, counted in ``n_negative_rates``,
and the surviving denominator is reported in ``n_fold_change_cells`` so an
aggregate over 382 cells is not mistaken for one over 384.
"""

import os
import numpy as np
import pandas as pd

manifest = list(snakemake.params.manifest)
output_csv = snakemake.output.drift
log_file = snakemake.log[0] if hasattr(snakemake, "log") and snakemake.log else None

KEY = ["mut_type", "motif", "unpaired"]
FULL_TREE = "full_tree"
POOLED = "pooled"
# Matches workflow/modules/rates.py. Not imported, because this script never
# loads the GLM and the loader costs more than the constant is worth; the test
# plan asserts the two agree.
NEGATIVE_RATE_TOLERANCE = -1e-6


def log(msg):
    """Write to log file if available, otherwise print."""
    if log_file:
        with open(log_file, "a") as f:
            f.write(msg + "\n")
    print(msg)


def spearman(a, b):
    """Rank correlation without scipy (not in the default env).

    Lifted from ``scripts/compare_rates_to_upstream_eras.py``. Its sibling
    ``agreement()`` is deliberately *not* reused: that one joins on the
    512-row master-table grid and its loader raises outright on a non-positive
    rate, so it cannot read the tables compared here.
    """
    return float(np.corrcoef(pd.Series(a).rank(), pd.Series(b).rank())[0, 1])


def load(path, label):
    """One rates table, keyed and checked for the 1:1 join below."""
    table = pd.read_csv(path)
    missing = [c for c in KEY + ["rate"] if c not in table.columns]
    if missing:
        raise ValueError(f"{label} ({path}) is missing columns {missing}")
    if table.duplicated(subset=KEY).any():
        dupes = table[table.duplicated(subset=KEY, keep=False)]
        raise ValueError(
            f"{label} ({path}) has duplicate {KEY} rows, so a join on them "
            f"would not be 1:1:\n{dupes.to_string(index=False)}"
        )
    return table[KEY + ["rate"]]


def compare(cut_table, ref_table, label, ref_label):
    """Drift statistics for one (cutoff, era) against the full tree's same era."""
    joined = cut_table.merge(
        ref_table, on=KEY, how="outer", suffixes=("_cut", "_ref"), indicator=True
    )
    if not (joined["_merge"] == "both").all():
        unmatched = joined[joined["_merge"] != "both"]
        raise ValueError(
            f"{label} and {ref_label} do not cover the same {KEY} grid; the "
            f"comparison would be over a subset without saying so:\n"
            f"{unmatched.to_string(index=False)}"
        )

    cut_negative = joined["rate_cut"] < NEGATIVE_RATE_TOLERANCE
    ref_negative = joined["rate_ref"] < NEGATIVE_RATE_TOLERANCE
    stats = {
        "n_cells": len(joined),
        "n_negative_rates": int(cut_negative.sum()),
        # The quantity ``get_rates_table.py``'s gate raises on, recorded here
        # unconditionally -- so a corpus running with the gate downgraded to a
        # warning still reports it, and so the production run's criterion can be
        # read off this table rather than off a log (#165).
        "n_new_negative_rates": int((cut_negative & ~ref_negative).sum()),
        "pearson_r": round(
            float(np.corrcoef(joined["rate_cut"], joined["rate_ref"])[0, 1]), 6
        ),
        "spearman_r": round(spearman(joined["rate_cut"], joined["rate_ref"]), 6),
    }

    usable = joined[(joined["rate_cut"] > 0) & (joined["rate_ref"] > 0)]
    stats["n_fold_change_cells"] = len(usable)
    if usable.empty:
        stats.update(
            max_abs_log2_fold_change="", fold_change_key="", n_params_over_2x=""
        )
        return stats

    log2_fc = np.log2(usable["rate_cut"].values / usable["rate_ref"].values)
    worst = int(np.argmax(np.abs(log2_fc)))
    worst_abs = float(abs(log2_fc[worst]))
    stats["max_abs_log2_fold_change"] = round(worst_abs, 6)
    # Blank rather than an arbitrary cell when nothing moved: with every fold
    # change at zero, ``argmax`` returns the first row, which reads as "this
    # cell moved most" and means nothing. A degenerate cutoff hits this.
    if worst_abs == 0.0:
        stats["fold_change_key"] = ""
    else:
        worst_row = usable.iloc[worst]
        stats["fold_change_key"] = (
            f"{worst_row['mut_type']}/{worst_row['motif']}/{worst_row['unpaired']}"
        )
    stats["n_params_over_2x"] = int((np.abs(log2_fc) > 1).sum())
    return stats


log(f"Measuring neutral-model drift over {len(manifest)} (cutoff, era) cells")

# The full tree's tables are the reference every cutoff is compared against.
reference = {}
for row in manifest:
    if row["cutoff"] == FULL_TREE and row["source"] == "refit":
        reference[row["era"]] = load(row["path"], f"{FULL_TREE}/{row['era']}")
if POOLED not in reference:
    raise ValueError(
        "the manifest has no full-tree pooled rates table, so there is nothing "
        "to compare the cutoffs against"
    )

rows = []
for row in manifest:
    cutoff, era, source = row["cutoff"], row["era"], row["source"]
    label = f"{cutoff}/{era}"
    record = {"cutoff": cutoff, "era": era, "source": source}

    if source != "refit":
        # An era with no clades at this cutoff. Written as a row rather than
        # omitted, so "this cutoff has no Omicron" and "the Omicron row went
        # missing" stay distinguishable from the output alone -- the same
        # argument era_fit_summary.csv makes for its skips.
        rows.append(record)
        log(f"  ABSENT  {label}")
        continue

    table = load(row["path"], label)
    if era not in reference:
        raise ValueError(
            f"{label} was refit but the full tree has no {era} table to compare "
            f"it against. A cutoff cannot carry an era the full tree lacks: its "
            f"roster is a subset of the full roster by construction."
        )
    record.update(compare(table, reference[era], label, f"{FULL_TREE}/{era}"))
    rows.append(record)
    log(
        f"  REFIT   {label}: pearson_r={record['pearson_r']} "
        f"max|log2 fc|={record['max_abs_log2_fold_change']} "
        f"over_2x={record['n_params_over_2x']} "
        f"negatives={record['n_negative_rates']}"
    )

columns = [
    "cutoff",
    "era",
    "source",
    "n_cells",
    "pearson_r",
    "spearman_r",
    "max_abs_log2_fold_change",
    "fold_change_key",
    "n_params_over_2x",
    "n_fold_change_cells",
    "n_negative_rates",
    "n_new_negative_rates",
]
drift = pd.DataFrame(rows).reindex(columns=columns)
# Nullable integers, so an ``absent`` row's blank count does not float the whole
# column and ship ``384.0`` where the grid has 384 cells.
for column_name in (
    "n_cells",
    "n_params_over_2x",
    "n_fold_change_cells",
    "n_negative_rates",
    "n_new_negative_rates",
):
    drift[column_name] = drift[column_name].astype("Int64")
drift.to_csv(output_csv, index=False)

n_refit = int((drift["source"] == "refit").sum())
log(f"Wrote {len(drift)} rows ({n_refit} refit) to {output_csv}")
log("Done!")
