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

Run as a standalone script (``pixi run python tests/test_thin_partition_fit.py``);
this repo does not depend on pytest, and CI runs every ``tests/test_*.py`` this
way.
"""

import runpy
import sys
import tempfile
import traceback
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
FIXTURE = REPO_ROOT / "tests" / "data" / "glm_curated_counts_fixture.csv"

# The reference light-switch boundaries the shipped configs use.
BOUNDARIES = {"CT": 13467, "AT": 21562, "CG": 21562, "GC": 21562}

# The rate grid: 12 mutation types x 16 motifs x 2 unpaired, both sides of the
# boundary. Consumers read the post-boundary half.
GRID_ROWS = 512
SHIPPED_ROWS = 384


def load_modules():
    """Import workflow/modules/{load,rates}.py the way pipeline scripts do."""
    sys.path.insert(0, str(REPO_ROOT / "workflow" / "modules"))
    try:
        import load as load_module
        import rates as rates_module
    finally:
        sys.path.pop(0)
    return rates_module, load_module


RATES_MODULE, LOAD_MODULE = load_modules()
TRAINING = LOAD_MODULE.load_curated_muts(str(FIXTURE))


def fit(frame):
    rate = RATES_MODULE.Rates(BOUNDARIES)
    rate.populate_rates(frame)
    return rate


def assert_raises(substring, call):
    """``pytest.raises(ValueError, match=...)`` without the dependency."""
    try:
        call()
    except ValueError as exc:
        assert substring in str(exc), (
            f"raised ValueError({exc!r}), which does not contain {substring!r}"
        )
        return str(exc)
    raise AssertionError(f"expected a ValueError containing {substring!r}, none raised")


def check_full_partition_fits():
    """The control: a partition with every mutation type produces the grid."""
    rate = fit(TRAINING)
    assert len(rate.rates) == GRID_ROWS
    assert (~rate.rates["nt_site_before_boundary"]).sum() == SHIPPED_ROWS


def check_empty_partition_raises():
    """An era with no clades. This is the case ``eras_present`` skips."""
    assert_raises("No trained weights found", lambda: fit(TRAINING.iloc[0:0]))


def check_non_empty_but_incomplete_partition_also_raises():
    """#165's premise, falsified.

    Non-emptiness is not the precondition. These 200 rows are a real training
    frame and still cannot be fitted, because they do not observe every
    mutation type.
    """
    thin = TRAINING.head(200)
    assert len(thin) == 200, "the fixture must be big enough to slice"
    assert set(thin["mut_type"].unique()) != set(TRAINING["mut_type"].unique())
    assert_raises("No trained weights found", lambda: fit(thin))


def check_all_twelve_mutation_types_is_the_real_precondition():
    """State the precondition positively, so a future change can be checked."""
    rate = RATES_MODULE.Rates(BOUNDARIES)
    grid_types = set(rate.rates["mut_type"].unique())
    assert len(grid_types) == 12
    assert grid_types <= set(TRAINING["mut_type"].unique())


def check_master_table_preflights_the_precondition():
    """The guard must name the table, not just the mutation type.

    ``glm.py``'s own error says ``No trained weights found for mutation type
    CA``, which on a multi-cutoff run does not say *which* (cutoff, era) was too
    thin -- and that is the only actionable part. Run against the real script
    rather than grepped out of its source, so a guard that stopped running
    would fail here.
    """
    script = REPO_ROOT / "workflow" / "scripts" / "master_table.py"
    with tempfile.TemporaryDirectory() as tmp:
        thin_csv = Path(tmp) / "thin_curated_counts.csv"
        TRAINING.head(200).to_csv(thin_csv, index=False)
        out_csv = Path(tmp) / "master_table_omicron.csv"
        stub = type(
            "Snakemake",
            (),
            {
                # The attribute names are master_table.py's own; a rename there
                # fails this check rather than passing on a stale stub.
                "input": type("I", (), {"curated_counts": str(thin_csv)})(),
                "output": type("O", (), {"master_table": str(out_csv)})(),
                "params": type(
                    "P", (), {"lightswitch_boundaries": dict(BOUNDARIES)}
                )(),
                "log": [],
            },
        )()
        saved = sys.modules.get("snakemake")
        sys.modules["snakemake"] = stub
        try:
            message = assert_raises(
                "too thin to fit",
                lambda: runpy.run_path(
                    str(script),
                    init_globals={"snakemake": stub},
                    run_name="__main__",
                ),
            )
        finally:
            if saved is None:
                sys.modules.pop("snakemake", None)
            else:
                sys.modules["snakemake"] = saved

    assert str(out_csv) in message, (
        "the guard must name the table being fitted, which is what says which "
        f"(cutoff, era) was too thin; got: {message}"
    )
    assert not out_csv.exists(), "a failed fit must not leave a partial table"


CHECKS = [
    ("a complete partition fits", check_full_partition_fits),
    ("an empty partition raises", check_empty_partition_raises),
    (
        "a non-empty but incomplete partition also raises",
        check_non_empty_but_incomplete_partition_also_raises,
    ),
    (
        "all twelve mutation types is the real precondition",
        check_all_twelve_mutation_types_is_the_real_precondition,
    ),
    (
        "master_table.py preflights it and names the table",
        check_master_table_preflights_the_precondition,
    ),
]


def run_all_checks():
    failures = []
    for label, check in CHECKS:
        try:
            check()
        except Exception as exc:  # noqa: BLE001 - report every check
            failures.append(f"{label}: {exc}")
            print(f"FAIL  {label}")
            traceback.print_exc()
        else:
            print(f"ok    {label}")
    return failures


def test_thin_partition_fit():
    """Pytest entry point.

    This repo runs tests as standalone scripts and does not depend on pytest.
    This wrapper exists so that anyone who does reach for ``pytest tests/``
    gets a real result rather than a green run that collected nothing.
    """
    failures = run_all_checks()
    assert not failures, "\n".join(failures)


def main():
    failures = run_all_checks()
    if failures:
        print(f"\nFAILED ({len(failures)} problem(s)):")
        for failure in failures:
            print(f"  - {failure}")
        sys.exit(1)
    print(
        "\nPASSED: all twelve mutation types -- not non-emptiness -- is the "
        "precondition for fitting a (cutoff, era) partition, and master_table.py "
        "preflights it with a message that names the table."
    )


if __name__ == "__main__":
    main()
