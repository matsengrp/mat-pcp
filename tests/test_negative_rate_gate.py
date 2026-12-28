#!/usr/bin/env python3
"""Unit tests for the per-cutoff negative-rate gate (#165).

Drives the shipped ``workflow/scripts/get_rates_table.py`` against a stub
``snakemake`` global -- never a re-implementation of its logic (CLAUDE.md
pattern 10).

**Why this file has to exist.** The gate cannot be exercised by a pipeline run
on the only config CI runs. ``config_test_data.yaml``'s three-clade tree is so
thin that the GLM already predicts 35 negative rates of 384 on the *full* tree
and its truncating cutoff adds a 36th, so the config ships with
``neutral_model_strict_negative_rates: false`` and the run never reaches the
raise. Production is the opposite: the gate is armed and, if it is working,
never fires, so a production run cannot demonstrate it fires either. Both
outcomes are therefore driven here, on fixtures built to isolate the one
distinction the gate turns on -- inherited negative versus newly introduced.

The fixtures use the real cells. ``results/public_2026-08-06_v12/
rates_table_omicron.csv`` carries exactly two negative rates, ``TG/GTA`` at
``unpaired`` 0 and 1, and an absolute "no negative rates" gate would fail every
cutoff of the public tree on them. That is the measurement that made the gate
relative, so it is the fixture.
"""

import sys
from pathlib import Path

import pandas as pd
import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPT = REPO_ROOT / "workflow" / "scripts" / "get_rates_table.py"

# The two cells that are negative in the public tree's full Omicron table.
INHERITED = [("TG", "GTA", 0), ("TG", "GTA", 1)]


class _Namespace:
    def __init__(self, **kwargs):
        self.__dict__.update(kwargs)

    def get(self, key, default=None):
        return self.__dict__.get(key, default)

    def __getitem__(self, key):
        return self.__dict__[key]


def _master_table(negative_cells):
    """A 512-row master table whose post-boundary half is the shipped grid.

    ``get_rates_table.py`` filters on ``nt_site_before_boundary``, so the
    fixture has to carry both halves or the script would ship 512 rows and the
    gate would compare a different grid than production does.
    """
    rows = []
    for mut_type in ("AC", "TG"):
        for motif in ("ACA", "GTA"):
            for unpaired in (0, 1):
                for before in (False, True):
                    key = (mut_type, motif, unpaired)
                    rate = -0.001 if (key in negative_cells and not before) else 0.5
                    rows.append(
                        {
                            "mut_type": mut_type,
                            "motif": motif,
                            "unpaired": unpaired,
                            "nt_site_before_boundary": before,
                            "rate": rate,
                        }
                    )
    return pd.DataFrame(rows)


def _rates_table(negative_cells):
    """The 384-row shipped shape: the post-boundary half only."""
    master = _master_table(negative_cells)
    return master[~master["nt_site_before_boundary"]][
        ["mut_type", "motif", "unpaired", "rate"]
    ]


def run_gate(tmp_path, here_negative, reference_negative, strict=True):
    """Run the shipped script on one (cutoff table, reference table) pair."""
    master_csv = tmp_path / "master_table.csv"
    _master_table(here_negative).to_csv(master_csv, index=False)

    reference_csv = None
    if reference_negative is not None:
        reference_csv = tmp_path / "reference_rates_table.csv"
        _rates_table(reference_negative).to_csv(reference_csv, index=False)

    out_csv = tmp_path / "rates_table.csv"
    snake = _Namespace(
        input=_Namespace(
            master_table=str(master_csv),
            reference=[str(reference_csv)] if reference_csv else [],
        ),
        output=_Namespace(rates_table=str(out_csv)),
        params=_Namespace(strict_negative_rates=strict),
        log=[str(tmp_path / "gate.log")],
    )
    text = SCRIPT.read_text()
    exec(
        compile(text, str(SCRIPT), "exec"),
        {"snakemake": snake, "__name__": "__main__", "__file__": str(SCRIPT)},
    )
    return out_csv


def test_inherited_negatives_pass(tmp_path):
    """The two real TG/GTA cells, negative on both sides, are not a failure."""
    out = run_gate(tmp_path, here_negative=INHERITED, reference_negative=INHERITED)
    shipped = pd.read_csv(out)
    assert len(shipped) == 8, "the shipped table must be the post-boundary half"
    assert (shipped["rate"] < 0).sum() == len(INHERITED)


def test_new_negative_raises(tmp_path):
    """A negative at any other cell is a sparse-data symptom of the cutoff."""
    introduced = INHERITED + [("AC", "ACA", 0)]
    with pytest.raises(ValueError, match="not negative in"):
        run_gate(tmp_path, here_negative=introduced, reference_negative=INHERITED)


def test_new_negative_names_the_cell(tmp_path):
    """The message has to name the cell, or it cannot be acted on."""
    introduced = INHERITED + [("AC", "ACA", 0)]
    with pytest.raises(ValueError) as excinfo:
        run_gate(tmp_path, here_negative=introduced, reference_negative=INHERITED)
    message = str(excinfo.value)
    assert "AC" in message and "ACA" in message


def test_recovered_negative_is_not_a_failure(tmp_path):
    """A cell negative on the full tree but positive here passes.

    The gate is one-directional on purpose: it asks whether truncating the
    corpus *introduced* instability, not whether the two tables agree.
    """
    out = run_gate(
        tmp_path, here_negative=[INHERITED[0]], reference_negative=INHERITED
    )
    assert out.exists()


def test_full_tree_has_no_reference_and_is_never_gated(tmp_path):
    """With no reference input the script ships whatever it was given.

    This is the full-tree and the subsampling-arm path. The full tree cannot be
    its own reference -- making it one would put ``get_rates_table`` in a cycle
    with itself -- and an arm reads the full tree's table unchanged.
    """
    out = run_gate(
        tmp_path, here_negative=INHERITED + [("AC", "ACA", 0)], reference_negative=None
    )
    assert (pd.read_csv(out)["rate"] < 0).sum() == 3


def test_non_strict_config_warns_instead_of_raising(tmp_path, capsys):
    """``neutral_model_strict_negative_rates: false`` downgrades the raise."""
    introduced = INHERITED + [("AC", "ACA", 0)]
    out = run_gate(
        tmp_path,
        here_negative=introduced,
        reference_negative=INHERITED,
        strict=False,
    )
    assert out.exists(), "a warning must still write the table"
    assert "WARNING" in capsys.readouterr().err


def test_tolerance_is_shared_with_the_rates_module():
    """One threshold, not two.

    The gate and ``Rates.populate_rates``' warn must agree, or a rate could be
    warned about in one place and gated in neither. ``NEGATIVE_RATE_TOLERANCE``
    was function-local until #165 for exactly that reason.
    """
    sys.path.insert(0, str(REPO_ROOT / "workflow" / "modules"))
    try:
        import rates as rates_module
    finally:
        sys.path.pop(0)
    assert rates_module.NEGATIVE_RATE_TOLERANCE == -1e-6
    source = SCRIPT.read_text()
    assert "rates_module.NEGATIVE_RATE_TOLERANCE" in source, (
        "the gate must read the module's constant rather than restate it"
    )
