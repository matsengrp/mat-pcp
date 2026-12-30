#!/usr/bin/env python3
"""No rule's ``params`` may resolve a checkpoint that is not one of its inputs.

Snakemake evaluates ``input`` while it builds the DAG but ``params`` when it
*submits* a job. An input function may resolve a checkpoint freely -- Snakemake
defers the job and re-plans once the checkpoint lands -- but a params function
that resolves one raises, at submission time::

    WorkflowError: Rule parameter depends on checkpoint but checkpoint output
    is not defined as input file for the rule.

**This escaped CI and killed a production run.** The failure needs the
checkpoint to be mid-execution when the dependent job becomes ready. On the
test tree ``get_clades_by_cutoff`` finishes in well under a second, so that
window is empty and every run passes. On ``public_2026-08-06`` the same
checkpoint ran for 25 minutes, during which ``era_fit_summary`` for
``upto_2024-07-01`` became ready -- the run died at 849 of 6,795 jobs.

So this is a static check rather than a pipeline run: there is no fixture that
reproduces the timing, and the property is decidable by reading the Snakefile.
It also covers rules nobody has written yet, which a reproduction could not.

The check is: build the transitive closure of helpers that reach
``checkpoints.*``, then flag any rule whose ``params`` block names a member of
that closure while its ``input`` block names no roster checkpoint output. A rule
that resolves a checkpoint only through an input function is fine and must not
be flagged -- that is the supported pattern.

Run as a standalone script (``pixi run python tests/test_checkpoint_params_guard.py``);
this repo does not depend on pytest, and CI runs every ``tests/test_*.py`` this way.
"""

import re
import sys
import traceback
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
SNAKEFILE = REPO_ROOT / "workflow" / "Snakefile"

# How a rule may declare that it waits for a roster checkpoint: through the
# checkpoint rule's own output, by naming the file the checkpoint writes, or via
# ``roster_checkpoint_inputs``, the helper that returns those filenames.
ROSTER_INPUT = re.compile(
    r"rules\.get_clades(_by_cutoff)?\.output|clade_counts|roster_checkpoint_inputs"
)


def _source():
    return SNAKEFILE.read_bytes().decode("utf-8").replace("\r\n", "\n")


def _module_functions(src):
    return {
        m.group(1): m.group(2)
        for m in re.finditer(r"^def (\w+)\(.*?\):\n(.*?)(?=^def |\Z)", src, re.S | re.M)
    }


def checkpoint_closure(src):
    """Helpers that reach ``checkpoints.*``, directly or through another helper."""
    funcs = _module_functions(src)
    closure = {name for name, body in funcs.items() if "checkpoints." in body}
    if not closure:
        raise AssertionError(
            "no function in the Snakefile references 'checkpoints.' -- this "
            "check has stopped measuring anything. Either the checkpoint "
            "helpers moved out of the Snakefile, or the parse broke."
        )
    while True:
        grew = False
        for name, body in funcs.items():
            if name in closure:
                continue
            if any(re.search(rf"\b{c}\s*\(", body) for c in closure):
                closure.add(name)
                grew = True
        if not grew:
            return closure


def rule_blocks(src):
    for m in re.finditer(
        r"^(?:rule|checkpoint) (\w+):\n(.*?)(?=^(?:rule|checkpoint) |\Z)", src, re.S | re.M
    ):
        yield m.group(1), m.group(2)


def _section(body, name):
    m = re.search(rf"^    {name}:\n(.*?)(?=^    \w+:|\Z)", body, re.S | re.M)
    return m.group(1) if m else ""


def offenders(src):
    closure = checkpoint_closure(src)
    out = []
    for name, body in rule_blocks(src):
        params = _section(body, "params")
        if not params:
            continue
        reached = sorted(c for c in closure if re.search(rf"\b{c}\b", params))
        if not reached:
            continue
        if ROSTER_INPUT.search(_section(body, "input")):
            continue
        out.append((name, reached))
    return out


def check_no_rule_resolves_a_checkpoint_only_in_params():
    found = offenders(_source())
    assert not found, "rules whose params resolve a checkpoint absent from input:\n" + "\n".join(
        f"  {n}: params reach {', '.join(h)}" for n, h in found
    )


def check_the_scan_reaches_real_rules():
    """Anti-vacuity: a parse that found no params blocks would pass silently."""
    src = _source()
    closure = checkpoint_closure(src)
    scanned = [n for n, b in rule_blocks(src) if _section(b, "params")]
    assert len(scanned) > 20, f"only {len(scanned)} rules had a params block; parse is broken"
    guarded = [
        n
        for n, b in rule_blocks(src)
        if any(re.search(rf"\b{c}\b", _section(b, "params")) for c in closure)
    ]
    assert len(guarded) >= 4, (
        f"only {len(guarded)} rules reach a checkpoint from params; this check "
        "would pass whatever the Snakefile said"
    )


def check_mutation_is_caught():
    """Deleting a rule's roster input must make the check fail."""
    src = _source()
    mutated = src.replace(
        "        era_rate_table_inputs,\n        rosters=roster_checkpoint_inputs\n",
        "        era_rate_table_inputs\n",
        1,
    )
    assert mutated != src, "could not mutate era_fit_summary's input block; has it been renamed?"
    names = [n for n, _ in offenders(mutated)]
    assert "era_fit_summary" in names, (
        "removing era_fit_summary's roster input did not trip the check, so the "
        f"check does not detect the bug it exists for. Flagged: {names}"
    )


CHECKS = [
    ("no rule resolves a checkpoint only in params", check_no_rule_resolves_a_checkpoint_only_in_params),
    ("the scan reaches real rules", check_the_scan_reaches_real_rules),
    ("the check catches its own mutation", check_mutation_is_caught),
]


def run_all_checks():
    failures = []
    for label, fn in CHECKS:
        try:
            fn()
        except Exception as exc:  # noqa: BLE001 - report every check, not the first
            failures.append(f"{label}: {exc}")
            print(f"FAIL  {label}")
            traceback.print_exc()
        else:
            print(f"ok    {label}")
    return failures


def test_checkpoint_params_guard():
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
        "\nPASSED: every rule whose params resolve a checkpoint also declares "
        "that checkpoint's output as an input, so the job defers instead of "
        "raising when the roster is stale."
    )


if __name__ == "__main__":
    main()
