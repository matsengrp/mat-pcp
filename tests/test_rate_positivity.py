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
assertion would be unfalsifiable on its own. Test 1 therefore injects a negative
through the GLM. Test 2 is the converse: the committed fixture is a real corpus
thin enough that the *old* code produced 282 non-positive rates of 512 on it, so
it is a positive control that would have failed before this change.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
FIXTURE = REPO_ROOT / "tests" / "data" / "glm_curated_counts_fixture.csv"

# Matches tests/test_glm_reference_equivalence.py; the fit is only meaningful at
# the reference's light-switch boundaries.
BOUNDARIES = {"CT": 13467, "AT": 21562, "CG": 21562, "GC": 21562}


def _modules():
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


@pytest.fixture(scope="module")
def modules():
    return _modules()


@pytest.fixture(scope="module")
def train(modules):
    load_module, _ = modules
    return load_module.load_curated_muts(str(FIXTURE))


def test_fixture_fit_is_strictly_positive(modules, train):
    """The real corpus that used to produce 282 non-positive rates of 512."""
    _, rates_module = modules
    rate = rates_module.Rates(BOUNDARIES)
    rate.populate_rates(train)

    assert len(rate.rates) == 512
    assert (rate.rates["rate"] > 0).all(), (
        "the fixture is deliberately thin; before #166 it produced 282 "
        "non-positive rates here"
    )


def test_assertion_fires_on_an_injected_negative(modules, train, monkeypatch):
    """Without this the assertion could never be shown to work.

    Injected through the GLM rather than by writing into ``rate`` afterwards,
    so the path under test is the one production uses: ``populate_rates`` reads
    ``predicted_count_raw``, rescales it, and checks the result.
    """
    _, rates_module = modules
    glm_module = rates_module.glm
    real_predict = glm_module.GeneralLinearModel.predict

    def predict_one_negative(self, df, lightswitch_boundaries):
        real_predict(self, df, lightswitch_boundaries)
        df.loc[df.index[0], "predicted_count_raw"] = -1.0

    monkeypatch.setattr(
        glm_module.GeneralLinearModel, "predict", predict_one_negative
    )

    rate = rates_module.Rates(BOUNDARIES)
    with pytest.raises(ValueError, match="non-positive rates"):
        rate.populate_rates(train)


def test_assertion_names_the_offending_cell(modules, train, monkeypatch):
    """A count alone cannot be acted on; the message has to say which cell."""
    _, rates_module = modules
    glm_module = rates_module.glm
    real_predict = glm_module.GeneralLinearModel.predict

    def predict_one_negative(self, df, lightswitch_boundaries):
        real_predict(self, df, lightswitch_boundaries)
        df.loc[df.index[0], "predicted_count_raw"] = -1.0

    monkeypatch.setattr(
        glm_module.GeneralLinearModel, "predict", predict_one_negative
    )

    rate = rates_module.Rates(BOUNDARIES)
    with pytest.raises(ValueError) as excinfo:
        rate.populate_rates(train)

    message = str(excinfo.value)
    grid = rates_module.Rates(BOUNDARIES).rates.iloc[0]
    assert str(grid["mut_type"]) in message
    assert str(grid["motif"]) in message


def test_rate_offset_matches_its_definition(modules, train):
    """``rate_offset`` is what the reference pin subtracts, so it must be exact.

    Asserted against the definition rather than against a frozen number: it
    moves with the training set by construction.
    """
    _, rates_module = modules
    rate = rates_module.Rates(BOUNDARIES)
    rate.populate_rates(train)

    scale = len(train) / train["actual_count"].sum()
    expected = rates_module.glm.LOG_COUNT_OFFSET * scale
    assert rate.rate_offset == pytest.approx(expected, rel=1e-12)
    assert rate.rate_offset > 0


def test_offset_is_the_only_difference_from_the_reference_quantity(modules, train):
    """Subtracting the offset recovers what SARS2-mut-fitness-v2 calls the rate.

    This is what makes the deviation a documented constant rather than a change
    of model: everything but the offset is the same arithmetic, and
    ``test_glm_reference_equivalence.py`` pins the result against the reference
    implementation's own table on this basis.

    Compared only where the reference quantity carries signal. Everywhere else
    the comparison is against a lossy value, which is the next test's subject.
    """
    _, rates_module = modules
    rate = rates_module.Rates(BOUNDARIES)
    rate.populate_rates(train)

    scale = len(train) / train["actual_count"].sum()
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
    assert (reference_rate < 0).sum() == 282, (
        "this fixture must still carry the 282 rates the reference computes as "
        "negative, or it no longer demonstrates what the offset fixes"
    )


def test_recovering_the_raw_count_by_addition_would_lose_precision(modules, train):
    """Why ``glm.predict`` keeps ``exp(Xw)`` instead of recovering it.

    ``expected_count + LOG_COUNT_OFFSET`` looks equivalent and is not: it is a
    cancellation round-trip through a subtraction that has already discarded
    most of the mantissa wherever the prediction sits near the offset. On this
    fixture that is 443 of 512 conditions, the worst off by 23%, and at the
    extreme ``(x - 0.5) + 0.5`` is exactly ``0.0`` -- which would fail the
    strict positivity assertion this module exists to check.
    """
    _, rates_module = modules
    rate = rates_module.Rates(BOUNDARIES)
    rate.populate_rates(train)

    scale = len(train) / train["actual_count"].sum()
    accurate = (rate.rates["rate"] - rate.rate_offset).values
    round_trip = (rate.rates["expected_count"] * scale).values
    relative_error = np.abs(accurate - round_trip) / np.maximum(
        np.abs(accurate), np.finfo(float).tiny
    )

    assert (relative_error > 1e-6).sum() == 443
    assert relative_error.max() > 0.2

    # The exact-zero case, at the precision where it actually bites.
    tiny = np.finfo(float).eps * rates_module.glm.LOG_COUNT_OFFSET / 4
    assert (tiny - 0.5) + 0.5 == 0.0
    assert tiny > 0


def test_predicted_count_raw_does_not_leak_into_the_rate_grid(modules, train):
    """The helper column is internal; master_table.csv's schema is unchanged."""
    _, rates_module = modules
    rate = rates_module.Rates(BOUNDARIES)
    rate.populate_rates(train)
    assert "predicted_count_raw" not in rate.rates.columns


def test_shipped_configs_set_no_negative_rate_tolerance():
    """#165's tolerance machinery is gone; nothing may reintroduce it."""
    import yaml

    for path in sorted((REPO_ROOT / "config").glob("*.yaml")):
        with open(path) as f:
            cfg = yaml.safe_load(f) or {}
        assert "neutral_model_strict_negative_rates" not in cfg, (
            f"{path.name} still sets the #165 gate key, which #166 removed"
        )
