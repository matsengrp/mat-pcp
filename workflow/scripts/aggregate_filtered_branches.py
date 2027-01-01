#!/usr/bin/env python3
"""Collect one unit's filtered branch IDs and write its curation report.

Since #169 the input is a single whole-tree file carrying its own ``clade``
column, not a list of per-clade files named after their clade.  A list is
still accepted so the script keeps working on older outputs.
"""

import os
import pandas as pd

# Get inputs from snakemake
curated_pcps_file = snakemake.input.curated_pcps
filtered_branch_files = snakemake.input.filtered_branches
output_report = snakemake.output.report
output_filtered = snakemake.output.filtered_branches
log_file = snakemake.log[0] if hasattr(snakemake, "log") and snakemake.log else None


def log(msg):
    """Write to log file if available, otherwise print."""
    if log_file:
        with open(log_file, "a") as f:
            f.write(msg + "\n")
    print(msg)


def main():
    """Aggregate filtered branches and create report."""
    log("=" * 60)
    log("Aggregating filtered branches")
    log("=" * 60)

    # Count curated PCPs (kept after extraction-time filtering)
    curated_df = pd.read_csv(curated_pcps_file)
    total_curated = len(curated_df)

    # Collect filtered branches. One whole-tree file carries its own `clade`
    # column; a list of per-clade files takes the clade from each filename.
    paths = (
        [filtered_branch_files]
        if isinstance(filtered_branch_files, str)
        else list(filtered_branch_files)
    )
    filtered_dfs = []
    total_filtered = 0
    for f in paths:
        df = pd.read_csv(f)
        total_filtered += len(df)
        if "clade" not in df.columns:
            df["clade"] = os.path.basename(f).replace(
                "_filtered_branches.csv", ""
            )
        if len(df) > 0:
            filtered_dfs.append(df)
    for clade, n in (
        pd.concat(filtered_dfs)["clade"].value_counts().sort_index().items()
        if filtered_dfs
        else []
    ):
        log(f"  {clade}: {n} filtered branches")

    # `total_raw` equals (kept + filtered) since both come from the same
    # extraction step. With the v2 fused extraction step there is no separate
    # `_pcps_raw.csv` file to read.
    total_raw = total_curated + total_filtered

    log(f"Total raw PCPs: {total_raw}")
    log(f"Total curated PCPs: {total_curated}")
    log(f"Total filtered: {total_filtered}")

    if filtered_dfs:
        all_filtered = pd.concat(filtered_dfs, ignore_index=True)
    else:
        all_filtered = pd.DataFrame(columns=["child_name", "clade"])

    # Save aggregated filtered branches
    all_filtered.to_csv(output_filtered, index=False)
    log(f"Saved {len(all_filtered)} filtered branch IDs to {output_filtered}")

    # Create report
    with open(output_report, "w") as f:
        f.write("PCP Curation Report\n")
        f.write("=" * 40 + "\n\n")
        f.write(f"Input PCPs: {total_raw}\n")
        f.write(f"Valid PCPs: {total_curated}\n")
        f.write(f"Removed: {total_filtered}\n\n")
        f.write("Filtered branches by clade:\n")
        for clade in sorted(all_filtered["clade"].unique()) if len(all_filtered) > 0 else []:
            count = len(all_filtered[all_filtered["clade"] == clade])
            f.write(f"  {clade}: {count}\n")

    log(f"Saved report to {output_report}")
    log("=" * 60)


if __name__ == "__main__":
    main()
