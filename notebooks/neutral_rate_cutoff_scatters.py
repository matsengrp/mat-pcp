"""Neutral rates at a date cutoff against the whole tree's (#165)

Each date cutoff refits the GLM neutral model on only the sequences collected
before it. This notebook draws that model against the full tree's, one panel
per cutoff: **x is the full-tree rate, y is the cutoff's**, both on a log
scale, with y = x dashed through them.

**These are the rates a consumer reads, not every rate that was fitted.** Which
table serves a clade is a property of the cutoff, not of the era: a cutoff
before ``neutral_model_era_split_from`` serves every clade from its single
pooled fit, so that one table is the y axis for both eras. On the public tree
that covers ``2021-01-01`` and ``2021-07-01``, which have no Omicron clades to
fit, and ``2022-01-01``, which fits two era tables and serves neither -- its
Omicron table exists and is measured but is too thin to consume, which is the
whole reason the split date is set where it is. Those three panels therefore
draw 384 y-values twice, against two different sets of x-values. That is the
honest picture: the cutoff has one model and the full tree has two.

**Every point from both eras is in one correlation.** A rate table is 384 rows
(12 mutation types x 16 motifs x 2 unpaired states, post-light-switch), and
each cutoff contributes the table serving each era against the full tree's
matching one, joined on ``(mut_type, motif, unpaired)`` -- 768 points per
panel. The full tree always splits by era: it is never short of data, so the
split date does not apply to it. Era is colour, not a facet, because the
question is how far the whole model has moved, not which era moved it.

**Why the log scale is not cosmetic.** The full tree's rates span 1860x, so on
a linear axis every point but the largest handful collapses into the corner and
a panel cannot be read at all. It is also the scale the comparison belongs on:
a neutral rate enters the DASM's whichmut loss through its logarithm, so a
constant *ratio* is the error that matters, and on these axes that is a
constant vertical offset.

**Read the spread, not the r.** The correlations run 0.955 to 1.000, and the
ordering is informative, but r is a poor guide to whether a model is usable:
``2021-01-01`` sits at 0.955 with 203 of its 768 points beyond 2x, and
``2022-01-01`` at 0.994 with 10. What the scatter shows and a correlation
cannot is *which* points move, and which way. Every point beyond 2x at every
cutoff here moves **upward**, and they are the rarest contexts: a thin corpus
cannot resolve a rate below its own half-count floor, so the low end of the
panel lifts off the diagonal. That is an artefact of corpus size rather than a
shift in the mutation process, and it is the specific way a short corpus
flatters rare mutation types.

**What this deliberately does not draw.** A pooled cutoff still fits per-era
tables, and they are not here, because nothing reads them.
``glm/neutral_model_drift.csv`` measures them, and the contrast is the point:
at ``2022-01-01`` the Omicron table that cutoff fits but does not serve has
175 of its 384 rates beyond 2x from the full tree's Omicron model, against 10
of 768 for the pooled table it serves instead. Note also that the drift
table's ``pearson_r`` is computed on raw rates and scores that thin fit
(0.9931) *above* the pooled one (0.9876); rank a fit by ``n_params_over_2x``,
not by that column.

**Where the serving rule is read from.** ``glm/<cutoff>/era_fit_summary.csv``
carries a ``serving_model`` column and is authoritative wherever it exists. It
is written by the fitness chain, so on a tree whose fitness chain has not run
the notebook falls back to the configured ``neutral_model_era_split_from``,
which is the rule that file is written from. The table below says which source
each cutoff used.

Run with:

    pixi run marimo edit notebooks/neutral_rate_cutoff_scatters.py
"""

import marimo

__generated_with = "0.24.0"
app = marimo.App(width="medium")


@app.cell
def _():
    import datetime as dt
    import os

    import altair as alt
    import marimo as mo
    import numpy as np
    import pandas as pd
    import yaml

    # A rate table's identity columns. The 384 rows are one per (type, motif,
    # unpaired) on the post-light-switch side of the boundary, which is the
    # half consumers read.
    KEY = ["mut_type", "motif", "unpaired"]
    GRID_ROWS = 384
    ERAS = ["pre_omicron", "omicron"]

    # Where the serving rule is configured. Relative to the repo root, as the
    # output root below is, so the notebook is run from there.
    CONFIG_PATH = "config/config.yaml"

    # Vega-Lite's default row cap. These panels are 10 x 768 = 7,680 rows, so
    # the cap has to come off explicitly or the chart silently truncates.
    alt.data_transformers.disable_max_rows()

    return CONFIG_PATH, ERAS, GRID_ROWS, KEY, alt, dt, mo, np, os, pd, yaml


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
def _(CONFIG_PATH, ERAS, GRID_ROWS, KEY, cutoffs, dt, mo, np, os, pd, root, yaml):
    def split_date_from_config(path=CONFIG_PATH):
        """The date before which a cutoff serves every clade from one fit."""
        if not os.path.isfile(path):
            return None
        value = (yaml.safe_load(open(path)) or {}).get("neutral_model_era_split_from")
        # fromisoformat rather than a string compare: a malformed value should
        # raise here, not silently mis-order the cutoffs against it.
        return None if value is None else dt.date.fromisoformat(str(value))

    def serves_pooled(root_dir, cutoff, split_date):
        """Does ``cutoff`` serve every clade from its pooled fit, and how do we know?

        ``era_fit_summary.csv`` records what the pipeline actually served and
        is authoritative where it exists. Where it does not -- a tree built
        before #167, or one whose fitness chain has not run -- fall back to the
        configured split date, which is the rule that file is written from.
        """
        summary = os.path.join(
            root_dir, "glm", f"upto_{cutoff}", "era_fit_summary.csv"
        )
        if os.path.isfile(summary):
            served = set(pd.read_csv(summary)["serving_model"].dropna())
            return "pooled" in served, "era_fit_summary.csv"
        if split_date is None:
            raise ValueError(
                f"{cutoff} has no glm/upto_{cutoff}/era_fit_summary.csv and "
                f"{CONFIG_PATH} carries no neutral_model_era_split_from, so "
                f"which model serves this cutoff cannot be determined. Run the "
                f"notebook from the repo root, or point it at a tree whose "
                f"fitness chain has run."
            )
        return dt.date.fromisoformat(cutoff) < split_date, "config"

    def rates_path(root_dir, cutoff, era, pooled):
        """The rate table that *serves* ``era`` on this arm.

        ``pooled`` says the arm serves every clade from its single fit, so that
        table is what a consumer reads for both eras. Otherwise the per-era
        table is, falling back to the pooled one where the era has no clades
        here and only one table was fitted. Returning the path (not the frame)
        keeps *which file was read* visible to the caller, which the
        ``served_pooled`` column below reports.
        """
        sub = "" if cutoff is None else f"upto_{cutoff}/"
        per_era = os.path.join(root_dir, f"{sub}rates_table_{era}.csv")
        if not pooled and os.path.isfile(per_era):
            return per_era, False
        return os.path.join(root_dir, f"{sub}rates_table.csv"), True

    def load_pairs(root_dir, cutoff_list):
        """One tidy frame: a row per (cutoff, era, grid cell)."""
        split_date = split_date_from_config()
        rows, sources = [], {}
        for cutoff in cutoff_list:
            pooled, sources[cutoff] = serves_pooled(root_dir, cutoff, split_date)
            for era in ERAS:
                # The full tree always splits by era: it is never short of
                # data, so the split date does not apply to it.
                full_path, full_pooled = rates_path(root_dir, None, era, False)
                cut_path, cut_pooled = rates_path(root_dir, cutoff, era, pooled)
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
                joined["served_pooled"] = cut_pooled
                rows.append(joined)
        return pd.concat(rows, ignore_index=True), sources

    mo.stop(not cutoffs, mo.md("*Nothing to plot.*"))

    pairs, serving_source = load_pairs(root, cutoffs)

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

    _pooled_cutoffs = sorted(
        pairs.loc[pairs["served_pooled"], "cutoff"].unique()
    )
    _sources = sorted(set(serving_source.values()))
    mo.md(
        f"**{len(pairs):,} points**: {len(cutoffs)} cutoff(s) x {len(ERAS)} "
        f"era(s) x {GRID_ROWS} grid cells.\n\n"
        f"Served from the **pooled** fit: "
        + (", ".join(f"`{c}`" for c in _pooled_cutoffs) or "none")
        + f". Serving rule read from: {', '.join(f'`{s}`' for s in _sources)}."
    )
    return pairs, serving_source


@app.cell
def _(mo):
    mo.md("""
    ## How far each cutoff's model sits from the full tree's

    Pearson is reported **on log rates**. On raw rates it is dominated by
    the largest of a 1860x spread and stops discriminating: on this tree it
    rates the thin `2022-01-01` Omicron fit *above* the pooled fit that
    replaces it. `median |ln ratio|` and `n > 2x` are what separate the
    cells.

    `serving` says which table a consumer reads at that cutoff -- one pooled
    fit for every clade, or one per era -- and `rule_from` says whether that
    came from the pipeline's own `era_fit_summary.csv` or from the configured
    split date.
    """)
    return


@app.cell
def _(mo, np, pairs, pd, serving_source):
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
                    # What a consumer reads at this cutoff, which is the whole
                    # point of the comparison: a cutoff before the configured
                    # split date serves one fit to every clade, whether or not
                    # it also fitted per-era tables.
                    "serving": (
                        "pooled"
                        if grp["served_pooled"].all()
                        else "per-era"
                        if not grp["served_pooled"].any()
                        else "mixed: "
                        + ";".join(
                            sorted(grp.loc[grp["served_pooled"], "era"].unique())
                        )
                    ),
                    "rule_from": serving_source[cutoff],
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
                    "Served by the **pooled** fit: one table for both eras."
                    if row["serving"] == "pooled"
                    else "Served **per era**: each era reads its own table."
                    if row["serving"] == "per-era"
                    else f"Served **{row['serving']}**."
                )
                + f" (rule from `{row['rule_from']}`)"
            ),
            alt.layer(_diag, _pts).properties(width=520, height=520),
        ]
    )
    return


if __name__ == "__main__":
    app.run()
