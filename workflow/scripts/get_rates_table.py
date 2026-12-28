#!/usr/bin/env python3
"""Extract rates for sites after boundary (final output format).

Also gates a refitted cutoff's rates against the full tree's (#165). A GLM on
sparse data can predict a negative rate; ``Rates.populate_rates`` warns about
those on its 512-row grid and does not fail, because on a full corpus such a
cell is a property of *that corpus* and the same two cells appear run after run.
A cutoff is different: a rate that goes negative only once the corpus is
truncated is a sparse-data symptom of the truncation, and it would silently
distort that cutoff's fitness estimates downstream.

So the gate is **relative, not absolute**: a refitted cutoff fails on a negative
rate at a ``(mut_type, motif, unpaired)`` cell that is **not already negative**
in the corresponding full-tree table. An absolute gate was tried first and is
unshippable -- ``results/public_2026-08-06_v12/rates_table_omicron.csv`` already
carries two negative cells (``TG/GTA`` at ``unpaired`` 0 and 1), so every cutoff
of the public tree would fail on a property of the full corpus.

Two scopes differ deliberately from the ``populate_rates`` warn:

- this runs on the **384-row shipped table**, not the 512-row grid, because that
  is what consumers read and what the drift measurement is defined on;
- it raises only when ``snakemake.input.reference`` is non-empty, which the
  Snakefile arranges for a cutoff and for nothing else -- the full tree has no
  reference (it cannot be its own) and an arm reads the full tree's table
  unchanged, so neither has anything to gate.

``neutral_model_strict_negative_rates: false`` downgrades the raise to a
warning for a corpus too sparse to carry a refit at all; the comparison still
runs and is still logged, and ``glm/neutral_model_drift.csv`` still counts the
new negatives. The gate's logic is unit-tested in
``tests/test_negative_rate_gate.py``, so turning it off for the toy test tree
does not leave it unexercised.
"""

import os
import sys
import pandas as pd
from importlib import util as importlib_util

# Get snakemake variables
master_table_csv = snakemake.input.master_table
# Empty on the full-tree path and on every arm; the full tree's same-era table
# at a cutoff. Snakemake hands a single-element input list back as a string.
reference_input = getattr(snakemake.input, "reference", [])
if isinstance(reference_input, str):
    reference_input = [reference_input]
reference_csv = reference_input[0] if reference_input else None
strict = bool(getattr(snakemake.params, "strict_negative_rates", True))
output_csv = snakemake.output.rates_table
log_file = snakemake.log[0] if hasattr(snakemake, "log") and snakemake.log else None

CELL_KEY = ["mut_type", "motif", "unpaired"]


def log(msg):
    """Write to log file if available, otherwise print."""
    if log_file:
        with open(log_file, "a") as f:
            f.write(msg + "\n")
    print(msg)


log(f"Extracting final rates table from {master_table_csv}")

# Load master table
rates = pd.read_csv(master_table_csv)
log(f"Loaded {len(rates)} rate entries")

# Filter to rates after boundary
if "nt_site_before_boundary" in rates.columns:
    rates_after = rates[~rates["nt_site_before_boundary"]]
else:
    rates_after = rates

log(f"Rates after boundary: {len(rates_after)}")

# Select output columns
output_cols = ["mut_type", "motif", "unpaired", "rate"]
available_cols = [c for c in output_cols if c in rates_after.columns]

shipped = rates_after[available_cols]


def _negative_cells(frame, tolerance):
    """The ``(mut_type, motif, unpaired)`` cells whose rate is below tolerance."""
    negative = frame[frame["rate"] < tolerance]
    return set(map(tuple, negative[CELL_KEY].itertuples(index=False, name=None)))


def introduced_negative_cells(shipped, reference, tolerance):
    """Cells negative here that are not already negative in the reference.

    The whole gate, as one function over two frames, so it can be driven from a
    test without a pipeline run (``tests/test_negative_rate_gate.py``).
    """
    return sorted(
        _negative_cells(shipped, tolerance) - _negative_cells(reference, tolerance)
    )


if reference_csv is not None:
    # The by-path module loader is defined once in
    # workflow/modules/workflow_loader.py (#111).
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
    workflow_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    rates_module = workflow_loader.load_workflow_module("rates", workflow_dir)
    tolerance = rates_module.NEGATIVE_RATE_TOLERANCE

    reference = pd.read_csv(reference_csv)
    inherited = _negative_cells(reference, tolerance)
    here = _negative_cells(shipped, tolerance)
    introduced = introduced_negative_cells(shipped, reference, tolerance)

    log(
        f"Negative-rate gate against {reference_csv} (tolerance {tolerance}): "
        f"{len(inherited)} inherited, {len(here)} here, "
        f"{len(introduced)} newly introduced"
    )
    if introduced:
        detail = shipped.merge(
            pd.DataFrame(introduced, columns=CELL_KEY), on=CELL_KEY, how="inner"
        )
        message = (
            f"{output_csv} has {len(introduced)} negative rate(s) at cells that "
            f"are not negative in {reference_csv}. A rate that goes negative "
            f"only once the corpus is truncated is a sparse-data symptom of "
            f"this cutoff, and would distort its fitness estimates.\n"
            f"{detail.to_string(index=False)}"
        )
        if strict:
            raise ValueError(message)
        print(
            f"WARNING: {message}\n(neutral_model_strict_negative_rates is "
            f"false for this config, so this is a warning)",
            file=sys.stderr,
        )
    elif here:
        # ``elif``: reached only when nothing was introduced, so every negative
        # here is inherited.
        print(
            f"NOTE: {len(here)} negative rate(s) inherited from the full tree; "
            f"not a failure (see module docstring)",
            file=sys.stderr,
        )

shipped.to_csv(output_csv, index=False)

log(f"Exported {len(rates_after)} rate entries to {output_csv}")
log("Done!")
