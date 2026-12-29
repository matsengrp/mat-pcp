"""Neutral rates at a date cutoff against the whole tree's (#165)

Each date cutoff refits the GLM neutral model on only the sequences collected
before it. This notebook draws that model against the full tree's, one panel
per cutoff: **x is the full-tree rate, y is the cutoff's**, both on a log
scale, with y = x dashed through them.

**Every point from both eras is in one correlation.** A rate table is 384 rows
(12 mutation types x 16 motifs x 2 unpaired states, post-light-switch), and
each cutoff contributes its pre-Omicron and Omicron tables against the full
tree's matching ones, joined on ``(mut_type, motif, unpaired)`` -- 768 points
per panel. Era is colour, not a facet, because the question here is how far the
whole model has moved, not which era moved it.

**Two cutoffs have no Omicron table at all.** At ``2021-01-01`` and
``2021-07-01`` every clade is pre-Omicron, so the pipeline fits one table
rather than two, and that single table stands in for both eras on both sides of
the join. Those panels' two colours are therefore the same 384 y-values plotted
against two different sets of x-values, which is the honest reading: the cutoff
has one model and the full tree has two.

**Why the log scale is not cosmetic.** The full tree's rates span 1860x, so on
a linear axis every point but the largest handful collapses into the corner and
a panel cannot be read at all. It is also the scale the comparison belongs on:
a neutral rate enters the DASM's whichmut loss through its logarithm, so a
constant *ratio* is the error that matters, and on these axes that is a
constant vertical offset.

**Read the spread, not the r.** The correlations run 0.87 to 1.000 and the
ordering is informative, but a panel can sit at r = 0.99 while a third of its
points are off by more than 2x -- `glm/neutral_model_drift.csv` carries exactly
that case. What the scatter shows and a correlation cannot is *which* points
move: at ``2022-01-01`` the Omicron arm bends above the line at the low end,
which is the thin fit's rarest contexts being pulled up toward the GLM's
half-count floor rather than anything biological.

**A caveat on 2022-01-01 specifically.** That cutoff *fits* both era tables and
they are what this notebook plots, but it is not what the pipeline *serves*:
``neutral_model_era_split_from: "2022-06-01"`` means its clades are served by
the pooled fit instead, precisely because the Omicron table drawn here is too
thin to trust. So its Omicron panel shows a model that exists and is measured
but is not consumed. The pooled series is drawn alongside it for that reason.

Run with:

    pixi run marimo edit notebooks/neutral_rate_cutoff_scatters.py
"""

import marimo

__generated_with = "0.24.0"
app = marimo.App(width="medium")


@app.cell
def _():
    import os

    import altair as alt
    import marimo as mo
    import numpy as np
    import pandas as pd

    # A rate table's identity columns. The 384 rows are one per (type, motif,
    # unpaired) on the post-light-switch side of the boundary, which is the
    # half consumers read.
    KEY = ["mut_type", "motif", "unpaired"]
    GRID_ROWS = 384
    ERAS = ["pre_omicron", "omicron"]

    # Vega-Lite's default row cap. These panels are 10 x 768 = 7,680 rows, so
    # the cap has to come off explicitly or the chart silently truncates.
    alt.data_transformers.disable_max_rows()

    return ERAS, GRID_ROWS, KEY, alt, mo, np, os, pd


@app.cell
def _(mo):
    mo.md("""
    ## Where to read from

    The tree's output root. Every path below is relative to it, so a
    different tree or version is a one-field change.
    """)
    return


@app.cell
def _(mo):
    output_dir = mo.ui.text(
        value="results/public_2026-08-06_v13",
        label="Output root",
        full_width=True,
    )
    output_dir
    return (output_dir,)


@app.cell
def _(mo, os, output_dir, pd):
    def cutoffs_present(root):
        """Every ``upto_<date>/`` directory that carries a rates table.

        Read off the tree rather than from the config, so the notebook shows
        what was actually built instead of what was requested.
        """
        if not os.path.isdir(root):
            return []
        found = []
        for name in sorted(os.listdir(root)):
            if not name.startswith("upto_"):
                continue
            if os.path.isfile(os.path.join(root, name, "rates_table.csv")):
                found.append(name[len("upto_") :])
        return found

    root = output_dir.value
    cutoffs = cutoffs_present(root)

    if not cutoffs:
        summary_md = mo.md(
            f"**No cutoff rates tables under `{root}`.** Expected "
            "`upto_<date>/rates_table.csv`. Check the output root above."
        )
    else:
        summary_md = mo.md(
            f"Found **{len(cutoffs)}** cutoff(s) under `{root}`: "
            + ", ".join(f"`{c}`" for c in cutoffs)
        )

    _ = pd  # keep the dependency explicit for the cells below
    summary_md
    return cutoffs, root


@app.cell
def _(ERAS, GRID_ROWS, KEY, cutoffs, mo, np, os, pd, root):
    def rates_path(root_dir, cutoff, era):
        """This arm's rate table for ``era``, or its pooled one if it has none.

        A cutoff with no clades in an era fits a single table rather than two,
        and that table serves both eras here. Returning the path (not the
        frame) keeps *which file was used* visible to the caller, which the
        ``pooled`` column below reports.
        """
        sub = "" if cutoff is None else f"upto_{cutoff}/"
        per_era = os.path.join(root_dir, f"{sub}rates_table_{era}.csv")
        if os.path.isfile(per_era):
            return per_era, False
        return os.path.join(root_dir, f"{sub}rates_table.csv"), True

    def load_pairs(root_dir, cutoff_list):
        """One tidy frame: a row per (cutoff, era, grid cell)."""
        rows = []
        for cutoff in cutoff_list:
            for era in ERAS:
                full_path, full_pooled = rates_path(root_dir, None, era)
                cut_path, cut_pooled = rates_path(root_dir, cutoff, era)
                full = pd.read_csv(full_path).rename(columns={"rate": "full_rate"})
                cut = pd.read_csv(cut_path).rename(columns={"rate": "cutoff_rate"})
                # one_to_one: a duplicated grid cell on either side would
                # otherwise fan out silently and inflate the point count.
                joined = full[KEY + ["full_rate"]].merge(
                    cut[KEY + ["cutoff_rate"]], on=KEY, validate="one_to_one"
                )
                if len(joined) != GRID_ROWS:
                    raise ValueError(
                        f"{cutoff} x {era}: joined {len(joined)} rows, expected "
                        f"{GRID_ROWS} -- {full_path} and {cut_path} do not share "
                        f"one grid"
                    )
                joined["cutoff"] = cutoff
                joined["era"] = era
                joined["pooled"] = cut_pooled or full_pooled
                rows.append(joined)
        return pd.concat(rows, ignore_index=True)

    mo.stop(not cutoffs, mo.md("*Nothing to plot.*"))

    pairs = load_pairs(root, cutoffs)

    # Log scale and a log-space correlation both need strictly positive rates.
    # Since #166 they are positive by construction, so this is a check on the
    # inputs rather than a filter.
    nonpositive = int((pairs[["full_rate", "cutoff_rate"]] <= 0).any(axis=1).sum())
    if nonpositive:
        raise ValueError(
            f"{nonpositive} of {len(pairs)} joined rows carry a non-positive "
            f"rate, which cannot go on a log axis; since #166 every rate is "
            f"exp(Xw) and strictly positive, so this says an input predates it"
        )

    pairs["log_ratio"] = np.log(pairs["cutoff_rate"] / pairs["full_rate"])
    pairs["fold_change"] = np.exp(np.abs(pairs["log_ratio"]))

    mo.md(
        f"**{len(pairs):,} points**: {len(cutoffs)} cutoff(s) x {len(ERAS)} era(s) "
        f"x {GRID_ROWS} grid cells."
    )
    return (pairs,)


@app.cell
def _(mo):
    mo.md("""
    ## How far each cutoff's model sits from the full tree's

    Pearson is reported **on log rates**. On raw rates it is dominated by
    the largest of a 1860x spread and stops discriminating: on this tree it
    rates the thin `2022-01-01` Omicron fit *above* the pooled fit that
    replaces it. `median |ln ratio|` and `n > 2x` are what separate the
    cells.
    """)
    return


@app.cell
def _(mo, np, pairs, pd):
    def cutoff_stats(frame):
        rows = []
        for cutoff, grp in frame.groupby("cutoff", sort=True):
            rows.append(
                {
                    "cutoff": cutoff,
                    "n": len(grp),
                    "pearson_log": np.corrcoef(
                        np.log(grp["full_rate"]), np.log(grp["cutoff_rate"])
                    )[0, 1],
                    # Pearson of the ranks, which is Spearman by definition.
                    # pandas' method="spearman" routes through scipy, and this
                    # notebook has no other reason to pull scipy in.
                    "spearman": np.corrcoef(
                        grp["full_rate"].rank(), grp["cutoff_rate"].rank()
                    )[0, 1],
                    "median_abs_ln_ratio": np.median(np.abs(grp["log_ratio"])),
                    "p95_abs_ln_ratio": np.percentile(np.abs(grp["log_ratio"]), 95),
                    "n_over_2x": int((grp["fold_change"] > 2).sum()),
                    "eras_pooled": ";".join(
                        sorted(grp.loc[grp["pooled"], "era"].unique())
                    )
                    or "-",
                }
            )
        return pd.DataFrame(rows)

    stats = cutoff_stats(pairs)
    mo.ui.table(stats.round(4), selection=None)
    return (stats,)


@app.cell
def _(mo):
    mo.md("""
    ## The scatters

    One panel per cutoff, oldest first. Axes are log-log and **shared**, so
    panels are comparable across the grid; the dashed diagonal is y = x. A
    cutoff whose model has converged on the full tree's lies along it.
    """)
    return


@app.cell
def _(alt, cutoffs, mo, pairs, stats):
    def scatter_grid(frame, stat_frame, cutoff_order, columns=3):
        """Faceted log-log scatter, one panel per cutoff."""
        lo = float(min(frame["full_rate"].min(), frame["cutoff_rate"].min()))
        hi = float(max(frame["full_rate"].max(), frame["cutoff_rate"].max()))
        # A little headroom so points do not sit on the frame.
        domain = [lo * 0.7, hi * 1.4]

        label = dict(
            zip(
                stat_frame["cutoff"],
                [
                    f"{c}  (r={r:.3f}, {n} >2x)"
                    for c, r, n in zip(
                        stat_frame["cutoff"],
                        stat_frame["pearson_log"],
                        stat_frame["n_over_2x"],
                    )
                ],
            )
        )
        plotted = frame.assign(panel=frame["cutoff"].map(label))
        panel_order = [label[c] for c in cutoff_order]

        base = alt.Chart(plotted)

        points = base.mark_circle(size=18, opacity=0.5).encode(
            x=alt.X(
                "full_rate:Q",
                scale=alt.Scale(type="log", domain=domain, nice=False),
                title="full-tree rate",
            ),
            y=alt.Y(
                "cutoff_rate:Q",
                scale=alt.Scale(type="log", domain=domain, nice=False),
                title="cutoff rate",
            ),
            color=alt.Color(
                "era:N",
                title="era",
                scale=alt.Scale(
                    domain=["pre_omicron", "omicron"],
                    range=["#4c72b0", "#dd8452"],
                ),
            ),
            tooltip=[
                alt.Tooltip("mut_type:N"),
                alt.Tooltip("motif:N"),
                alt.Tooltip("unpaired:Q"),
                alt.Tooltip("era:N"),
                alt.Tooltip("full_rate:Q", format=".4g"),
                alt.Tooltip("cutoff_rate:Q", format=".4g"),
                alt.Tooltip("fold_change:Q", format=".2f", title="fold change"),
            ],
        )

        # y = x, plotted from the *same* frame as the points: a facet cannot
        # layer charts that carry different data, and a second source is what
        # Vega rejects. Mapping full_rate to both axes is the identity line by
        # construction, and the shared domain makes it span every panel alike.
        diagonal = base.mark_line(
            strokeDash=[4, 3], color="#888", size=1
        ).encode(
            x=alt.X(
                "full_rate:Q",
                scale=alt.Scale(type="log", domain=domain, nice=False),
            ),
            y=alt.Y(
                "full_rate:Q",
                scale=alt.Scale(type="log", domain=domain, nice=False),
            ),
            order=alt.Order("full_rate:Q"),
        )

        return (
            alt.layer(diagonal, points)
            .properties(width=230, height=230)
            .facet(
                facet=alt.Facet("panel:N", title=None, sort=panel_order),
                columns=columns,
            )
            .resolve_scale(x="shared", y="shared")
        )

    mo.stop(pairs.empty, mo.md("*Nothing to plot.*"))
    chart = scatter_grid(pairs, stats, cutoffs)
    chart
    return (chart,)


@app.cell
def _(mo):
    mo.md("""
    ## One cutoff, larger

    The grid above is for comparing panels. This is for reading one.
    """)
    return


@app.cell
def _(cutoffs, mo):
    pick = mo.ui.dropdown(
        options=cutoffs,
        value=cutoffs[-1] if cutoffs else None,
        label="Cutoff",
    )
    pick
    return (pick,)


@app.cell
def _(alt, mo, pairs, pick, stats):
    mo.stop(pick.value is None, mo.md("*Pick a cutoff.*"))

    one = pairs[pairs["cutoff"] == pick.value]
    row = stats[stats["cutoff"] == pick.value].iloc[0]

    _lo = float(min(one["full_rate"].min(), one["cutoff_rate"].min())) * 0.7
    _hi = float(max(one["full_rate"].max(), one["cutoff_rate"].max())) * 1.4
    _dom = [_lo, _hi]
    _x = alt.Scale(type="log", domain=_dom, nice=False)

    _diag = (
        alt.Chart(one)
        .mark_line(strokeDash=[4, 3], color="#888", size=1)
        .encode(
            x=alt.X("full_rate:Q", scale=_x),
            y=alt.Y("full_rate:Q", scale=_x),
            order=alt.Order("full_rate:Q"),
        )
    )
    _pts = (
        alt.Chart(one)
        .mark_circle(size=55, opacity=0.6)
        .encode(
            x=alt.X("full_rate:Q", scale=_x, title="full-tree rate"),
            y=alt.Y("cutoff_rate:Q", scale=_x, title=f"{pick.value} rate"),
            color=alt.Color(
                "era:N",
                scale=alt.Scale(
                    domain=["pre_omicron", "omicron"],
                    range=["#4c72b0", "#dd8452"],
                ),
            ),
            tooltip=[
                alt.Tooltip("mut_type:N"),
                alt.Tooltip("motif:N"),
                alt.Tooltip("unpaired:Q"),
                alt.Tooltip("era:N"),
                alt.Tooltip("full_rate:Q", format=".4g"),
                alt.Tooltip("cutoff_rate:Q", format=".4g"),
                alt.Tooltip("fold_change:Q", format=".2f", title="fold change"),
            ],
        )
    )

    mo.vstack(
        [
            mo.md(
                f"**{pick.value}** -- {int(row['n'])} points, "
                f"Pearson(log) {row['pearson_log']:.4f}, "
                f"median |ln ratio| {row['median_abs_ln_ratio']:.3f}, "
                f"{int(row['n_over_2x'])} rate(s) beyond 2x. "
                + (
                    f"Pooled table stands in for: **{row['eras_pooled']}**."
                    if row["eras_pooled"] != "-"
                    else "Both eras fitted separately."
                )
            ),
            alt.layer(_diag, _pts).properties(width=520, height=520),
        ]
    )
    return


if __name__ == "__main__":
    app.run()
