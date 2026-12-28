#!/usr/bin/env python3
"""Create master table with predicted mutation rates via GLM."""

import sys
import os
import numpy as np
import pandas as pd
from importlib import util as importlib_util

# Get snakemake variables
curated_counts_csv = snakemake.input.curated_counts
output_csv = snakemake.output.master_table
lightswitch_boundaries = snakemake.params.lightswitch_boundaries
log_file = snakemake.log[0] if hasattr(snakemake, "log") and snakemake.log else None


def log(msg):
    """Write to log file if available, otherwise print."""
    if log_file:
        with open(log_file, "a") as f:
            f.write(msg + "\n")
    print(msg)


# The by-path module loader is defined once in
# workflow/modules/workflow_loader.py. Because that loader is itself the
# mechanism for importing shared workflow code, it cannot be imported via
# itself -- it is wired up here by absolute path (#111).
_loader_spec = importlib_util.spec_from_file_location(
    "workflow_loader",
    os.path.join(
        os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
        "modules",
        "workflow_loader.py",
    ),
)
workflow_loader = importlib_util.module_from_spec(_loader_spec)
_loader_spec.loader.exec_module(workflow_loader)
load_workflow_module = workflow_loader.load_workflow_module


log("Creating master rate table via GLM")

# Determine workflow directory
script_dir = os.path.dirname(os.path.abspath(__file__))
workflow_dir = os.path.dirname(script_dir)

# Load workflow modules
rates_module = load_workflow_module("rates", workflow_dir)
load_module = load_workflow_module("load", workflow_dir)

# Load curated counts. load_curated_muts filters to synonymous mutations only --
# curated_counts.csv itself holds every mutation class, so this call is the whole
# neutral-rate restriction. Do NOT replace it with pd.read_csv (#126).
log(f"Loading curated counts from {curated_counts_csv}")
counts = load_module.load_curated_muts(curated_counts_csv)
# validate_test.py::validate_glm_synonymous_training greps this exact wording to
# reconcile the training count against the file's synonymous row count. Reword it
# and that check fails; update the regex there too.
log(f"Loaded {len(counts)} curated mutations for training")

# Check required columns
required_cols = ["nt_mutation", "actual_count", "motif", "unpaired"]
missing = [c for c in required_cols if c not in counts.columns]
if missing:
    log(f"ERROR: Missing required columns: {missing}")
    log(f"Available columns: {list(counts.columns)}")
    sys.exit(1)

# Ensure nt_site_before_boundary exists
if "nt_site_before_boundary" not in counts.columns:
    log("Adding nt_site_before_boundary column (defaulting to False)")
    counts["nt_site_before_boundary"] = False

# Initialize rates object with boundaries
log(f"Light-switch boundaries: {lightswitch_boundaries}")
rate = rates_module.Rates(lightswitch_boundaries)

# Every mutation type the rate grid covers must appear in the training rows.
# This is the real precondition for a fit, and it is *not* "the partition is
# non-empty" (#165): ``glm.predict`` looks up trained weights per mutation type
# and raises ``No trained weights found for mutation type CA`` if even one of
# the twelve is missing. Measured on the shipped GLM fixture: the full 3,161
# synonymous rows fit, while its first 200 rows -- plainly non-empty -- raise.
#
# Before #165 every fit was on the full tree, where all twelve always appear, so
# this could not be reached. A date cutoff can reach it: an era represented by
# one small clade may simply not have observed some mutation type yet. The guard
# is here rather than in ``rates.py`` so the message can name the table being
# built, which is what says *which* (cutoff, era) is too thin.
expected_types = set(rate.rates["mut_type"].unique())
present_types = set(counts["mut_type"].unique())
missing_types = sorted(expected_types - present_types)
if missing_types:
    raise ValueError(
        f"cannot fit {output_csv}: the training rows carry no observed "
        f"{', '.join(missing_types)} mutation(s), but the rate grid covers all "
        f"{len(expected_types)} mutation types and the GLM looks up trained "
        f"weights per type. This partition is too thin to fit -- "
        f"{len(counts)} synonymous training row(s) over "
        f"{len(present_types)} mutation type(s)."
    )

# Fit GLM and populate rates
log("Training GLM...")
rate.populate_rates(counts)

# Calculate genome composition
log("Calculating genome composition...")
rate.rates["cond_count"] = rate.genome_composition(counts)

# Calculate predicted counts for training data and add to counts
log("Computing predicted counts...")
counts["expected_count"] = rate.expected_counts_by_clade(counts)

# Calculate residual variance (tau) per mutation type
log("Computing residual variance...")
tau = (
    counts.groupby("mut_type")
    .apply(
        lambda x: np.mean(
            (np.log(x.actual_count + 0.5) - np.log(x.expected_count + 0.5)) ** 2
        ),
        include_groups=False,
    )
    .to_dict()
)

# Add residual variance to rates
rate.residual_variance(counts, tau)

# Add lightswitch boundary positions to output
rate.rates["nt_site_boundary"] = 0
for mut_type, boundary in lightswitch_boundaries.items():
    rate.rates.loc[rate.rates.mut_type == mut_type, "nt_site_boundary"] = int(boundary)

# Select output columns
output_cols = [
    "mut_type",
    "motif",
    "unpaired",
    "nt_site_boundary",
    "nt_site_before_boundary",
    "rate",
    "expected_count",
    "residual",
]
available_cols = [c for c in output_cols if c in rate.rates.columns]

# Save master table
rate.rates[available_cols].to_csv(output_csv, index=False)

log(f"Generated master table with {len(rate.rates)} rate entries")
log(f"Mutation types: {sorted(rate.rates['mut_type'].unique())}")
log(f"Rate range: {rate.rates['rate'].min():.4f} - {rate.rates['rate'].max():.4f}")
log(f"Wrote master table to {output_csv}")
log("Done!")
