#!/usr/bin/env python3
"""Every rate the pipeline computes is strictly positive (#166).

A rate here is linear, not log, so a non-positive one is meaningless rather
than merely unusual, and it does not stay contained: ``expected_counts_for_clade``
turns it into a negative expected count, and the DASM whichmut loss takes its
log and gets ``NaN``, which makes the trainer discard the whole window.

``Rates.populate_rates`` now takes the rate from the GLM's fitted
``E[count] + LOG_COUNT_OFFSET`` instead of subtracting the offset back off, so
positivity holds by construction, and asserts it.

**Why both halves are needed.** After the fix no real table can trip the
assertion, so a passing pipeline run cannot show that it would fire -- the
assertion would be unfalsifiable on its own. One check therefore injects a
negative through the GLM. Its converse is the committed fixture: a real corpus
thin enough that the *old* code produced non-positive rates on most of its 512
conditions (282 here; the exact count moves with the BLAS, since those cells sit
on the far side of zero), so it is a positive control that would have failed
before this change.

Run as a standalone script (``pixi run python tests/test_rate_positivity.py``);
this repo does not depend on pytest, and CI runs every ``tests/test_*.py`` this
way.
"""

import sys
import traceback
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
FIXTURE = REPO_ROOT / "tests" / "data" / "glm_curated_counts_fixture.csv"

# Matches tests/test_glm_reference_equivalence.py; the fit is only meaningful at
# the reference's light-switch boundaries.
BOUNDARIES = {"CT": 13467, "AT": 21562, "CG": 21562, "GC": 21562}


def load_modules():
    """Import workflow/modules/{load,rates}.py the way pipeline scripts do."""
    sys.path.insert(0, str(REPO_ROOT / "workflow" / "modules"))
    try:
        from workflow_loader import load_workflow_module

        workflow_dir = str(REPO_ROOT / "workflow")
        return (
            load_workflow_module("load", workflow_dir),
            load_workflow_module("rates", workflow_dir),
        )
    finally:
        sys.path.pop(0)


LOAD_MODULE, RATES_MODULE = load_modules()
TRAIN = LOAD_MODULE.load_curated_muts(str(FIXTURE))


def fitted():
    rate = RATES_MODULE.Rates(BOUNDARIES)
    rate.populate_rates(TRAIN)
    return rate


def fit_with_one_injected_negative():
    """Fit with the GLM patched to emit one negative predicted count.

    Injected through the GLM rather than by writing into ``rate`` afterwards,
    so the path under test is the one production uses: ``populate_rates`` reads
    ``predicted_count_raw``, rescales it, and checks the result. Returns the
    ``ValueError`` message.
    """
    glm_module = RATES_MODULE.glm
    real_predict = glm_module.GeneralLinearModel.predict

    def predict_one_negative(self, df, lightswitch_boundaries):
        real_predict(self, df, lightswitch_boundaries)
        df.loc[df.index[0], "predicted_count_raw"] = -1.0

    glm_module.GeneralLinearModel.predict = predict_one_negative
    try:
        RATES_MODULE.Rates(BOUNDARIES).populate_rates(TRAIN)
    except ValueError as exc:
        return str(exc)
    finally:
        glm_module.GeneralLinearModel.predict = real_predict
    raise AssertionError("a negative predicted count did not raise")


def check_fixture_fit_is_strictly_positive():
    """The real corpus that used to produce non-positive rates on most cells."""
    rate = fitted()
    assert len(rate.rates) == 512
    assert (rate.rates["rate"] > 0).all(), (
        "the fixture is deliberately thin; before #166 it produced several "
        "hundred non-positive rates here"
    )


def check_assertion_fires_and_names_the_offending_cell():
    """Without this the assertion could never be shown to work.

    A count alone cannot be acted on, so the message must also say which cell:
    both halves are checked on one injection rather than on two identical ones.
    """
    message = fit_with_one_injected_negative()
    assert "non-positive rates" in message, message
    grid = RATES_MODULE.Rates(BOUNDARIES).rates.iloc[0]
    assert str(grid["mut_type"]) in message, message
    assert str(grid["motif"]) in message, message


def check_rate_offset_matches_its_definition():
    """``rate_offset`` is what the reference pin subtracts, so it must be exact.

    Asserted against the definition rather than against a frozen number: it
    moves with the training set by construction.
    """
    rate = fitted()
    scale = len(TRAIN) / TRAIN["actual_count"].sum()
    expected = RATES_MODULE.glm.LOG_COUNT_OFFSET * scale
    assert abs(rate.rate_offset - expected) <= 1e-12 * abs(expected), (
        f"rate_offset {rate.rate_offset!r} != {expected!r}"
    )
    assert rate.rate_offset > 0


def check_offset_is_the_only_difference_from_the_reference_quantity():
    """Subtracting the offset recovers what SARS2-mut-fitness-v2 calls the rate.

    This is what makes the deviation a documented constant rather than a change
    of model: everything but the offset is the same arithmetic, and
    ``test_glm_reference_equivalence.py`` pins the result against the reference
    implementation's own table on this basis.

    Compared only where the reference quantity carries signal. Everywhere else
    the comparison is against a lossy value, which is the next check's subject.
    """
    rate = fitted()
    scale = len(TRAIN) / TRAIN["actual_count"].sum()
    reference_rate = (rate.rates["rate"] - rate.rate_offset).values
    round_trip = (rate.rates["expected_count"] * scale).values

    carries_signal = np.abs(reference_rate) > 1e-8
    assert carries_signal.sum() == 64, (
        f"{carries_signal.sum()} of 512 conditions carry a rate above 1e-8; "
        f"the fixture is pinned at 64, so it has changed"
    )
    assert np.allclose(
        reference_rate[carries_signal],
        round_trip[carries_signal],
        rtol=1e-12,
        atol=0,
    )
    # Bounded, not pinned, and the two are different in kind. ``carries_signal``
    # counts cells above 1e-8, far from any boundary, so it is reproducible to
    # the integer across platforms. This one counts cells on the *far side of
    # zero*, which is precisely where a different BLAS moves a fitted value by
    # one ulp and carries it across -- it reads 282 locally and differently on
    # the CI runner. What the check is for is that the fixture still exhibits
    # the problem at all; a reverted offset or a well-powered fixture would put
    # this near zero.
    n_negative = int((reference_rate < 0).sum())
    print(f"    reference quantity negative in {n_negative} of 512 conditions")
    assert n_negative > 150, (
        f"only {n_negative} of 512 rates come out negative under the "
        f"reference's exp(Xw) - 0.5; this fixture is chosen to be thin enough "
        f"that most do (282 locally), so it no longer demonstrates what the "
        f"offset fixes"
    )


def check_recovering_the_raw_count_by_addition_would_lose_precision():
    """Why ``glm.predict`` keeps ``exp(Xw)`` instead of recovering it.

    ``expected_count + LOG_COUNT_OFFSET`` looks equivalent and is not: it is a
    cancellation round-trip through a subtraction that has already discarded
    most of the mantissa wherever the prediction sits near the offset. On this
    fixture that is 443 of 512 conditions here, the worst off by 23%, and at the
    extreme ``(x - 0.5) + 0.5`` is exactly ``0.0`` -- which would fail the
    strict positivity assertion this module exists to check.
    """
    rate = fitted()
    scale = len(TRAIN) / TRAIN["actual_count"].sum()
    accurate = (rate.rates["rate"] - rate.rate_offset).values
    round_trip = (rate.rates["expected_count"] * scale).values
    relative_error = np.abs(accurate - round_trip) / np.maximum(
        np.abs(accurate), np.finfo(float).tiny
    )

    # Bounded for the same reason: a cell crosses 1e-6 relative error when the
    # prediction sits near the offset, so the exact count is platform-dependent
    # (443 locally). The magnitude is not -- the worst case is off by more than
    # 20% anywhere this fixture is fitted.
    n_lossy = int((relative_error > 1e-6).sum())
    print(f"    addition round-trip lossy in {n_lossy} of 512 conditions")
    assert n_lossy > 250, (
        f"only {n_lossy} of 512 conditions lose precision through the "
        f"addition round-trip (443 locally); below that the fixture no longer "
        f"shows why glm.predict keeps exp(Xw)"
    )
    assert relative_error.max() > 0.2

    # The exact-zero case, at the precision where it actually bites.
    tiny = np.finfo(float).eps * RATES_MODULE.glm.LOG_COUNT_OFFSET / 4
    assert (tiny - 0.5) + 0.5 == 0.0
    assert tiny > 0


def check_predicted_count_raw_does_not_leak_into_the_rate_grid():
    """The helper column is internal; master_table.csv's schema is unchanged."""
    assert "predicted_count_raw" not in fitted().rates.columns


CHECKS = [
    ("the thin fixture fits strictly positive", check_fixture_fit_is_strictly_positive),
    (
        "an injected negative raises and names the cell",
        check_assertion_fires_and_names_the_offending_cell,
    ),
    ("rate_offset matches its definition", check_rate_offset_matches_its_definition),
    (
        "the offset is the only difference from the reference quantity",
        check_offset_is_the_only_difference_from_the_reference_quantity,
    ),
    (
        "recovering the raw count by addition would lose precision",
        check_recovering_the_raw_count_by_addition_would_lose_precision,
    ),
    (
        "predicted_count_raw does not leak into the rate grid",
        check_predicted_count_raw_does_not_leak_into_the_rate_grid,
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


def test_rate_positivity():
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
        "\nPASSED: every rate is strictly positive by construction, the "
        "assertion fires and names its cell when one is injected, and the "
        "offset is the only difference from the reference quantity."
    )


if __name__ == "__main__":
    main()
