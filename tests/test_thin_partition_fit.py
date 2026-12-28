#!/usr/bin/env python3
"""What a thin (cutoff, era) partition does to the GLM fit (#165).

Before #165 every neutral-model fit was on a full tree, where all twelve
mutation types are always observed. A date cutoff can reach a partition where
they are not: #165's thinnest production cell is Omicron at ``2022-01-01``,
which is effectively one clade (``21K``, plus ``21M`` at 11 samples). So the
question "can this cell be fitted at all?" became reachable, and this file
answers it against the real ``workflow/modules/rates.py``.

**The answer corrects #165's premise.** The issue states that
``Rates.populate_rates`` "raises only on an *empty* partition", and reasoned
from that to "a two-clade Omicron fit produces a table rather than failing".
Measured here: that is false. ``glm.predict`` looks up trained weights per
mutation type, so a partition missing any one of the twelve raises
``No trained weights found for mutation type ...`` while being plainly
non-empty -- the fixture's first 200 of 3,161 synonymous rows do it.

The real precondition is **all twelve mutation types observed**, which is why
``master_table.py`` preflights it with a message naming the table being fitted
rather than letting ``glm.py`` raise about a weight lookup several frames down.

This is driven by fixture rather than through the pipeline because the shipped
test config cannot reach an Omicron clade: ``max_clades: 3`` is a prefix
truncation of a sorted roster, not a selection, so reaching ``21K`` (the 18th
adequate non-excluded clade) would pull in fifteen others and destroy the
sub-minute CI run.
"""

import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
FIXTURE = REPO_ROOT / "tests" / "data" / "glm_curated_counts_fixture.csv"

# The reference light-switch boundaries the shipped configs use.
BOUNDARIES = {"CT": 13467, "AT": 21562, "CG": 21562, "GC": 21562}

# The rate grid: 12 mutation types x 16 motifs x 2 unpaired, both sides of the
# boundary. Consumers read the post-boundary half.
GRID_ROWS = 512
SHIPPED_ROWS = 384


@pytest.fixture(scope="module")
def modules():
    sys.path.insert(0, str(REPO_ROOT / "workflow" / "modules"))
    try:
        import load as load_module
        import rates as rates_module
    finally:
        sys.path.pop(0)
    return rates_module, load_module


@pytest.fixture(scope="module")
def training(modules):
    _, load_module = modules
    return load_module.load_curated_muts(str(FIXTURE))


def fit(rates_module, frame):
    rate = rates_module.Rates(BOUNDARIES)
    rate.populate_rates(frame)
    return rate


def test_full_partition_fits(modules, training):
    """The control: a partition with every mutation type produces the grid."""
    rates_module, _ = modules
    rate = fit(rates_module, training)
    assert len(rate.rates) == GRID_ROWS
    assert (~rate.rates["nt_site_before_boundary"]).sum() == SHIPPED_ROWS


def test_empty_partition_raises(modules, training):
    """An era with no clades. This is the case ``eras_present`` skips."""
    rates_module, _ = modules
    with pytest.raises(ValueError, match="No trained weights found"):
        fit(rates_module, training.iloc[0:0])


def test_non_empty_but_incomplete_partition_also_raises(modules, training):
    """#165's premise, falsified.

    Non-emptiness is not the precondition. These 200 rows are a real training
    frame and still cannot be fitted, because they do not observe every
    mutation type.
    """
    rates_module, _ = modules
    thin = training.head(200)
    assert len(thin) == 200, "the fixture must be big enough to slice"
    assert set(thin["mut_type"].unique()) != set(training["mut_type"].unique())
    with pytest.raises(ValueError, match="No trained weights found"):
        fit(rates_module, thin)


def test_all_twelve_mutation_types_is_the_real_precondition(modules, training):
    """State the precondition positively, so a future change can be checked."""
    rates_module, _ = modules
    rate = rates_module.Rates(BOUNDARIES)
    grid_types = set(rate.rates["mut_type"].unique())
    assert len(grid_types) == 12
    assert grid_types <= set(training["mut_type"].unique())


def test_master_table_preflights_the_precondition():
    """The guard must name the table, not just the mutation type.

    ``glm.py``'s own error says ``No trained weights found for mutation type
    CA``, which on a multi-cutoff run does not say *which* (cutoff, era) was too
    thin -- and that is the only actionable part.
    """
    source = (REPO_ROOT / "workflow" / "scripts" / "master_table.py").read_text()
    assert "missing_types" in source
    assert "too thin to fit" in source
    guard = source.index("missing_types")
    fit_call = source.index("rate.populate_rates(counts)")
    assert guard < fit_call, "the guard must run before the fit it guards"
