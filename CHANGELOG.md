# Changelog

This file tracks changes to the mat-pcp pipeline outputs and schema that affect downstream consumers.

## Version Policy

- **Simple integer versioning**: v1, v2, v3, etc.
- **Version bumps**: Any change to output format, filtering logic, or schema that affects downstream consumers should bump the version
- **Breaking changes**: In our use case, essentially any change is a breaking change since models trained on one version's outputs may not work with another's
- **Version in outputs**: The pipeline version is automatically appended to the output directory (e.g., `results/public_2022-06-01_v1`)

## How to Bump Version

1. Update the version number in the `VERSION` file in the repository root
2. Document the changes in this CHANGELOG under a new version heading
3. Update `OUTPUT_SCHEMA.md` if the schema has changed
4. Commit the changes and create a git tag matching the version (e.g., `git tag v2`)

## Versions

### v14 (in progress)

**The reason for the bump is that PCPs are extracted from one tree per
cutoff instead of one tree per clade.** This is
[#169](https://github.com/matsengrp/mat-pcp/issues/169). Two things follow
from it, and neither is reachable while the corpus is assembled from 56
per-clade extractions.

A branch shared by several clades was emitted once per clade, so the corpus
counted it more than once. On the public tree's S gene that is 5,596
(parent, child) pairs carried on 96,773 rows. A whole-tree extraction emits
each branch once by construction.

The holdout also becomes computable. Branches are withheld by projecting a
globally defined set into each cutoff tree by descendant leaf set (#162);
inside a clade subtree the leaves that separate two backbone branches belong
to *other* clades and were excluded, so the projection cannot tell them
apart. In a whole-cutoff tree it can.

#### One tree per unit (#169, step 1)

New outputs `mat/whole/{arm_dir}{cut_dir}samples.txt`, `tree.pb` and
`clades.tsv`: one subtree per unit holding every clade at once, plus the
clade roots in that tree's own node namespace. These sit **beside** the
per-clade subtrees rather than replacing them -- the counting chain still
reads `mat/clades/{cut_dir}{clade}_tree.pb` -- and a cutoff at or past the
tree's last leaf reproduces the full tree's three files byte-for-byte.

`clades.tsv` comes from a second `matUtils` call against the written
`tree.pb`, because `matUtils extract -C` ignores `-s` and would otherwise
report the input tree's annotations in the input tree's namespace. For the
same reason nothing downstream may re-extract: `-s -t` and `-s -o` do not
agree on node names for one sample list.

#### One PCP extraction per unit (#169, step 2)

New output `pcps/{gene}/{arm_dir}{cut_dir}whole/pcps.csv.gz`, with
`whole/filtered_branches.csv` beside it: the unit's PCPs from its whole
tree, where a branch appears once rather than once per clade containing
it. Written **beside** the per-clade tier for now; step 5 retires that
tier and makes this the unit's table.

It carries `clade` itself, in `all_pcps.csv.gz`'s leading position,
because one extraction spans every clade and there is no filename to
read it off. A branch takes its child node's clade, resolved to the
nearest ancestor annotated with a **roster** clade -- which is what
makes the label agree with the per-clade path's and what guarantees the
`max_reversions_to_clade_founder` filter a founder. `parent_name` and
`child_name` are not comparable with the per-clade tables': each
extraction numbers its own nodes.

`pcp_from_tree.py` gained an optional `clade_founder_nts` input, the
per-clade founder FASTAs in one file. The per-clade path is unchanged:
all 120 of the test config's per-clade PCP files are byte-identical
across the change.

Remaining entries are filled in as the work lands.


#### Duplication measured on production (#169)

`workflow/scripts/measure_pcp_duplication.py` reports criteria 1, 3, 4 and 5
for one unit and gene by differencing a whole-tree PCP table against the
per-clade aggregate it replaces. Standalone, like `verify_withholding.py`.

On `public_2026-08-06_v13`, gene S, full tree: duplicate copies are **263 rows
of 771,940 (0.034%)**, not the 0.9% the issue forecast. Re-resolved stems add
45 rows, so the net is -218 (-0.03%); at `upto_2023-01-01` the net is +26.
`child_name` is unique in both whole-tree tables. All 53,181 repeated names in
the v13 corpus are namespace collisions -- none shares a `(parent, child)`
pair -- so repeated names measure the per-clade renumbering, not duplication.
Cross-clade pairs survive nearly intact in *number* (5,559 against 5,596), so
most are convergence -- but their *breadth* collapses, the widest going from
36 clades to 7, which is where the duplication sat: backbone branches
re-extracted into every clade subtree. Within-clade recurrence is preserved
at 291,201 rows.


#### `extract_pcps_whole` asks for memory per gene (#169, criterion 8)

New config key `pcp_gene_nt`: each PCP gene's CDS length in nucleotides, summed
over its blocks. It restates what the GTF and `pcp_gene_cds_blocks` already
determine, because the Snakefile needs the length at DAG time to size `mem_mb`
and the GTF is a rule output that may not exist yet. `pcp_from_tree.py`
re-derives the length from the blocks it resolves and raises on a mismatch, so
the two cannot drift silently, and the Snakefile requires an entry for every
gene in `pcp_genes`.

Peak memory is linear in both the tree's size and the gene's length -- the MAT
load scales with the `.pb` and is gene-blind, the PCP frame holds two copies of
the gene per branch. Fitting v13's 192 per-clade benchmarks gives
`slope(gene) = 70.6 + 0.0104 * gene_nt` MB of peak per MB of `.pb`, which
reproduces each gene's own fitted slope to within 0.5%. The declaration is that
times 1.3, which leaves 16% above the one whole-tree point measured directly
(S on the full tree, 90.9 GB where the model says 81.1). The full tree now asks
~199 GB for ORF1a and ~70 GB for E, against a single gene-blind 300x that asked
226 GB for both; worst-case concurrent footprint under the documented
`--resources mem_mb=600000` falls from 2 lanes of everything to 2 ORF1a lanes
at 397 GB, with 8 lanes for E.

This changes scheduling, not outputs.

#### One PCP table per unit; the per-clade tier is retired (#169, step 5)

`extract_pcps_whole` now writes `pcps/{gene}/{cut_dir}all_pcps.csv.gz` directly
instead of a `whole/` subdirectory, and eight rules are gone:
`extract_pcps_by_clade`, `aggregate_clade_pcps`, `curate_pcps_for_dasm`,
`dasm_ready_pcps_all_clades` and each one's `_upto` twin. The two
`aggregate_filtered_branches` rules merged into one `curation_report` on the
`{arm_dir}{cut_dir}` prefix. Four `ruleorder` directives went with them: they
existed only to stop `all_pcps.csv.gz` matching a `{clade}` pattern, and there
is no `{clade}` PCP rule left to collide with.

`{clade}_pcps.csv.gz`, `{clade}_pcps_dasm_ready.csv.gz` and
`{clade}_filtered_branches.csv` are no longer produced -- about 7,200 files and
15 GB per tree, which nothing read. Every unit keeps
`all_pcps_dasm_ready.csv.gz`, which is what downstream training consumes, and
`pcp_curation_report.txt`. The report keeps its per-clade breakdown because
`pcp_from_tree.py` now writes a `clade` column beside `child_name` in
`filtered_branches.csv`; it used to read the clade off each per-clade filename.

`validate_pcp_vs_counts` is deliberately unwired rather than rewired. It
compares PCP-derived amino-acid counts against per-clade `aamut_fitness`
tables, and the two sides are now computed on different branch sets, so
"rewired" has no defined target. `extract_mutations_from_pcps` drops out with
it, being its only consumer.

**`DASM_READY_ALL_SENTINEL_MD5` moved, for the first time, and the reason is
recorded at its declaration.** The whole-tree extraction numbers its own nodes,
so `parent_name`/`child_name` changed. That was verified rather than assumed:
the pre-#169 pipeline was rebuilt at commit `0094d68` and compared column by
column. `clade`, `parent`, `child`, `branch_length` and `in_train` are
identical, the same row is held out, row order is unchanged, and the old build
reproduces the old value `5e538bd088e676b485a11a04745221e9` exactly. The
sentinel now pins `content_checksum`, the decompressed stream with the two name
columns dropped, so it survives a renumbering instead of breaking on one. Its
claim is unchanged -- filters 1-5 plus the train/val RNG match `dasm2
preprocess` -- and a negative test confirms it still fails when one `in_train`
value is flipped.
### v13

**The reason for the bump is that a date cutoff is now a self-contained
training world: mutation counts, the neutral model and counts-based fitness are
all recomputed on that cutoff's own corpus.** This is EPIC
[#162](https://github.com/matsengrp/mat-pcp/issues/162), landed as
[#163](https://github.com/matsengrp/mat-pcp/issues/163),
[#165](https://github.com/matsengrp/mat-pcp/issues/165),
[#166](https://github.com/matsengrp/mat-pcp/issues/166) and
[#167](https://github.com/matsengrp/mat-pcp/issues/167). Until v12 a date cutoff
truncated only the PCP corpus: counts, the neutral model and counts-based
fitness were computed once on the full tree and reused at every cutoff, so a
model trained at *T* was scored against quantities derived from sequences
collected after *T*.

#### Mutation counts per date cutoff (#163)

New per-cutoff outputs, each produced by the same rule body as its full-tree
counterpart, reached through an optional `upto_{cutoff}/` path segment:
`mutations/upto_{cutoff}/`, `mutation_counts/upto_{cutoff}/`,
`upto_{cutoff}/counts_all.csv`, `upto_{cutoff}/clade_founder_nts.csv` and
`glm/upto_{cutoff}/annotated_counts.csv`. Because the rules are shared rather
than duplicated, a cutoff at or past `max_leaf_date` reproduces the full tree's
counts byte-for-byte by construction.

**Moved**: a cutoff's per-clade sample lists and subtrees were at
`mat/cutoffs/upto_{cutoff}/{clade}_samples.txt` and `{clade}_tree.pb` in v12;
they are now at `mat/clades/upto_{cutoff}/`. A consumer reading the v12 paths
must be repointed.

**Rejected input**: a cutoff whose clade roster does not include
`reference_clade` now fails as the fan-out resolves, naming the cutoff and its
roster. `annotate_counts` takes `ref_codon`/`ref_motif` from that clade's
founder row, so such a cutoff cannot be annotated. No production cutoff is
affected -- 19A carries 11,271 samples at the public tree's earliest rung,
2021-01-01.

#### Neutral model per date cutoff (#165)

The GLM chain from `curate_counts` to `get_rates_table`, and its `_era` twins,
now carry the same optional `upto_{cutoff}/` segment: a cutoff refits the
neutral model on its own corpus instead of reading one fitted on the full tree.
New per-cutoff outputs are `glm/upto_{cutoff}/curated_counts*.csv`,
`glm/upto_{cutoff}/master_table*.csv`, `upto_{cutoff}/rates_table*.csv` and
`glm/upto_{cutoff}/era_fit_summary.csv`.

**Subsampling arms are unchanged.** The pin that kept `curate_counts` off
`{arm_dir}` moved rather than disappearing: an arm thins a corpus collected
before the same date and still reads the full tree's model, while a cutoff is
defined by not having seen later sequences and must refit.

**Every era present at a cutoff is refit, however thin, and nothing is
substituted.** `glm/upto_{cutoff}/era_fit_summary.csv` gains a `source` column
(`refit` or `absent`), and the new `glm/neutral_model_drift.csv` reports, per
(cutoff, era), the correlation against the full tree's same-era rates, the worst
per-parameter log2 fold change and the cell attaining it, how many of the 384
rates move by more than 2x.

**A thin era can be unfittable.** `glm.predict` looks up trained weights per
mutation type, so a partition that has not observed all twelve raises -- being
non-empty is not sufficient, which contradicts what #165 assumed. Before this
change every fit was on a full tree, where all twelve always appear, so the case
could not be reached. `master_table.py` now preflights it and names the table it
could not fit.

#### A rule's `params` may not resolve a checkpoint that is not its input

Snakemake evaluates `input` while it builds the DAG but `params` when it
*submits* a job. An input function may resolve a checkpoint freely -- Snakemake
defers the job and re-plans once the checkpoint lands -- but a params function
that resolves one raises `WorkflowError: Rule parameter depends on checkpoint
but checkpoint output is not defined as input file for the rule` whenever that
checkpoint is still queued.

Four rules did this: `era_fit_summary` and `neutral_model_drift` (added here),
and `subsample_correlations` (#151) and `censor_table` (#144), which carried the
same defect latent. Each now declares the roster it reads via
`roster_checkpoint_inputs`.

The failure needs the checkpoint to be *mid-execution* when the dependent job
becomes ready, so it is invisible on a tree whose checkpoints are up to date and
whose checkpoint finishes instantly -- the whole CI fixture. On
`public_2026-08-06` the same checkpoint ran for 25 minutes and the run died at
849 of 6,795 jobs. `tests/test_checkpoint_params_guard.py` now checks the
property statically, which also covers rules not yet written.

#### Neutral rates are strictly positive (#166)

**`rate` changes definition, and with it every counts-based fitness value.**
The GLM fits `log(count + 0.5)` and the pipeline inverted that transform
pointwise as `exp(Xw) - 0.5`, which is negative at every condition whose
predicted raw count falls below the offset. A rate here is linear, so a
negative one is meaningless: it propagates into a negative expected count, and
the DASM whichmut loss takes its log and gets `NaN`, which makes the trainer
discard the whole training window. Measured over 1,594,774 spike PCPs, 0.0892%
contain a substitution in such a context -- 36.7% of batches at size 512,
against the trainer's 1% skip ceiling.

`rate` is now the fitted `exp(Xw)` itself, rescaled as before. It is strictly
positive by construction, with no free parameter, and
`Rates.populate_rates` asserts it, covering `master_table*.csv`,
`rates_table*.csv` and the sliding-window path at once. The public tree's v13
run carried 69 non-positive cells across 13 of its 31 master tables; the CI test
config carried 35 of 384 on its full tree and 36 on its truncating cutoff. Both
are now 0.

**The sliding-window fitness trajectory moves too**, and by more than its rate
tables do. `windows/fitness_trajectory.csv` normalizes by a per-window
`T = observed synonymous / summed synonymous rate`, which divides out a
multiplicative rate factor but not an additive one, so shifting the rate's zero
point shifts every expected count that is not synonymous-calibrated.
`WINDOW_FITNESS_SENTINELS["expected_sum"]` is re-baselined from 5929.9540 to
8513.2937 for that reason; the other three sentinels are unchanged, which is
the signature of a scale change rather than a structural one. That 44% is a
property of the CI fixture, where `tot_mut` is small enough that the offset is
100% of a median rate and 244 of 512 contexts were non-positive before this
change. On `public_2026-08-06_v13` the offset is 1.9% of a median rate, no
full-tree context is non-positive, and total rate mass moves 0.3%.

**This is a deliberate divergence from SARS2-mut-fitness-v2**, which keeps the
subtraction. mat-pcp's rate exceeds the reference's by
`0.5 * n_training_rows / total_mutations`, constant within a table and differing
between tables; `tests/test_glm_reference_equivalence.py` subtracts the offset
explicitly and still pins the rest exactly, and `Rates.rate_offset` exposes it.

**Counts-based fitness moves and is not byte-identical to v12's.** The
evolutionary-opportunity normalizer `T = N_mut / (gen_comp @ rate)` makes
expected counts invariant to *scaling* `rate` but not to shifting it, so
`expected_count = T * rate` changes by
`[a/(a - 0.5)] * [(D - G/2)/D]` -- a factor that is near 1 wherever the fit saw
real counts and large only where it predicted under a count or two. The total
expected count is conserved exactly (`sum(g * e) = N_mut` before and after), so
this is a redistribution toward rare contexts, which get larger expected counts
and hence lower `delta_fitness_ratio`. Measured by rerunning
`expected_counts_by_clade.py` on the public v12 tree's own inputs, over all
5,023,704 rows: median absolute change in `delta_fitness_ratio` 0.0037, p99
0.1399, maximum 0.5536, and the total expected count moves 0.096%. The 16,471
negative expected counts (0.33% of rows) are gone.
`aamutfit.ratio_fitness` keeps its pseudocount unchanged.

`pearson_r` and `spearman_r` are unaffected -- adding a constant changes
neither -- but per-parameter fold changes between two tables carry a
smoothing-dependent offset that is larger the thinner the fit.

#### Counts-based fitness per date cutoff (#167)

The last chain to be keyed by cutoff. `expected_counts_by_clade`,
`ntmut_counts_by_clade`, `ntmut_fitness_by_clade`, `aamut_fitness_by_clade` and
their two aggregates now carry the optional `upto_{cutoff}/` segment, so a
cutoff's fitness estimates rest on that cutoff's observed counts and that
cutoff's neutral model. New per-cutoff outputs are
`fitness/upto_{cutoff}/expected_counts_by_clade.csv` and
`ntmut_fitness_aggregated.csv`,
`fitness/{ntmut_counts,ntmut_fitness}/upto_{cutoff}/{clade}_*.csv`, and
`aamut_fitness/upto_{cutoff}/{clade}_aamut_fitness.csv` and
`all_aamut_fitness.csv`.

**Both of `expected_counts_by_clade`'s inputs moved, and they had to move
together.** They are the two halves of one estimate: the per-era curated tables
are *which neutral model* serves each clade, and `annotated_counts.csv` is *what
it is applied to*. Keying only the first would have left every cutoff's fitness
resting on the full tree's observed counts, and would not have run at all --
`eras_present` is cutoff-aware, so a cutoff with no Omicron clades supplies no
Omicron model while the full tree's grid still carries Omicron clades.

**Nothing from the full tree is ever substituted**, at any cutoff. Substituting
the full tree's model for a thin cell would hand a 2021 cutoff a model fitted on
sequences through 2026, which is the leak this EPIC exists to close.

**New config key `neutral_model_era_split_from`** (per-tree, nullable; `null`
reproduces the previous behaviour). A cutoff strictly before this date serves
*every* clade from that cutoff's own **pooled** fit rather than from its per-era
fits. Everything stays pre-cutoff: this trades the era covariate for estimation
precision, it does not reach forward in time. The production config sets
`2022-06-01`, measured: across the whole public tree the two era models differ by
a median factor of 0.97 with 12 of 384 rates beyond 2x, while the Omicron model
refitted at `2022-01-01` on 71,250 curated mutations differs from the full tree's
Omicron model at **175** of 384 rates, with a dynamic range of 42x against the
full tree's 1860x. The split's own signal is an order of magnitude smaller than
the noise it introduces there; that cutoff's pooled fit has 2,581,275 mutations
and lands within 10 of 384. On the shipped ladder the key changes exactly one
cutoff: at `2021-01-01` and `2021-07-01` every clade is pre-Omicron so pooled and
per-era are the same table, and from `2022-07-01` on the Omicron refit is sound.

**`glm/{cut_dir}era_fit_summary.csv` gains a `serving_model` column** —
`own_era`, `pooled`, or empty for an era with no clades. The per-era tables are
still fitted and shipped at a pooled cutoff (`neutral_model_drift.csv` needs
them), so their presence does not mean they are the model to use. `source` stays
`refit`/`absent` and says what was *built*; `serving_model` says what should be
*consumed*. **A downstream trainer that builds per-era neutral archives from
`glm/upto_{cutoff}/master_table_{era}.csv` must consult it.** Two readings of it matter to a consumer: **correlation does
not separate the cells** -- every refit is >= 0.98 against the full tree, so a
correlation threshold would accept everything -- while **per-parameter movement
does**. On the public tree `2022-01-01 x omicron` moves 175 of 384 parameters by
more than 2x at `pearson_r` 0.993, `2021-01-01 x pooled` moves 100, and from
`2022-07-01` on no cell moves a single parameter that far. Part of any
forecasting degradation measured at the earliest rungs is therefore a
less-resolved neutral model rather than shifting fitness effects alone.

**Subsampling arms are unchanged, byte-for-byte.** An arm's
`expected_counts_by_clade` still reads the unprefixed `glm/curated_counts_{era}.csv`
and the arm's own `glm/{arm}/annotated_counts.csv`; `cut_dir_of` returns `""` on
every arm path. Verified by md5 over all 42 fitness outputs of the test tree
before and after the change.

**Known and not fixed**: [#161](https://github.com/matsengrp/mat-pcp/issues/161)
(a tree-masked founder nucleotide zeroing a codon's counts while leaving its
expectation) is now replicated at every cutoff, since each cutoff runs the same
chain.

### v12

**The reason for the bump is `chronumental_kwargs: --variance_dates 30`
([#146](https://github.com/matsengrp/mat-pcp/issues/146)): every node date moves,
and with it `windows/subtree_counts.csv` and `windows/fitness_trajectory.csv`.**
Trajectories built on v11 node dates should not be mixed with v12 ones.

#### Adopted `--variance_dates 30`

[#145](https://github.com/matsengrp/mat-pcp/issues/145) established that
chronumental buys leaf-date accuracy with inflated branch durations: durations are
free parameters under a flat `Uniform(0, 365 * 10000)` prior while every
day-resolution leaf date is asserted to sd `0.3 * 1 day`, three orders of magnitude
tighter than the Poisson term on a 0–1 mutation branch. #146 swept the prior. The
adopted arm is A3:

| metric | v11 (`0.3`, the default) | v12 (`30`) |
|---|---|---|
| root-to-tip / fitted rate | 4.31x | **1.48x** |
| fitted rate vs the 23.9 subs/yr nominal | 0.40x | **1.14x** |
| final `length_cor` | 0.40 | **0.85** |
| zero-mutation share of total branch-time | 45.9% | **1.4%** |
| branches longer than `window_size` (90 d) | 2.87% | **0.51%** |
| median \|tip residual\| (gate: 30 d) | 1.0 d | 10.0 d |
| p95 \|tip residual\| | 1.0 d | 35.0 d |
| root date (window `[2019-10-01, 2020-02-29]`) | 2019-12-10 | 2019-12-11 |

Measured on `public_2026-08-06_v11` at `--steps 1000`; the full six-arm table,
including the two `HorseShoeLike` arms blocked by
[#147](https://github.com/matsengrp/mat-pcp/issues/147), is in #146.

**What this spends is tip-residual margin.** The gate
(`chronumental_max_median_abs_tip_residual_days`) reads the *median*, which moves
1 d → 10 d against a 30 d bound, so it still passes with 3x headroom — but the p95
lands at 35 d, above the bound the median clears. The gate value is deliberately
unchanged: retuning it in the same version that changes the prior would leave
nothing measuring whether the change was affordable.

**A caveat on the framing.** #145 and #146 quote the deficit against
chronumental's own pre-fit root-to-tip slope (40.38 subs/yr on the public tree,
r=0.94 over 8.37 M tips), and that slope is itself **1.69x the nominal** 23.9
subs/yr. Nothing measured here explains that gap — saltational stems plus the
tip-weighting of heavily sampled post-jump lineages are the plausible mechanisms,
but that is a hypothesis — so the root-to-tip line is not a neutral yardstick.
Against the nominal instead, v11's aggregate implied rate is 9.47 subs/yr (0.40x)
and v12's is 27.25 (1.14x). Both references agree on the direction and on which
arm to adopt; the nominal is the fairer one for judging magnitude.

What the choice of reference does *not* affect is where the deficit lives. On the
v11 public tree, 91.1% of all mutations sit on branches carrying 1–5 of them, and
the cumulative implied rate over exactly those branches is 8.88 subs/yr — so this
is not a tail artifact. The high-count bins run the other way (57.9 and 72.0
subs/yr above 20 mutations): the default fit *compresses* the saltational branches
while parking 45.9% of the tree's elapsed time on zero-mutation ones.

**The window *grid* moves, not just the counts within it.** Every shipped config
leaves `window_end_time: null`, so the grid is anchored at the tree's *latest
predicted* node date and tiled backwards. Loosening the leaf-date likelihood moves
that anchor, so the whole grid slides and every branch re-buckets — on the test
tree the anchor went 2022-05-13 → 2022-06-03 and the first window 2019-11-25 →
2019-12-16, a 21-day slide at an unchanged 19 windows. **A consumer joining v11 and
v12 on `window_start` will silently mis-align**, which is a different and worse
failure than comparing shifted counts within a shared grid. Note also that the
anchor can now sit slightly *past* the metadata's own `max_leaf_date` (2 days, on
the test tree), since a predicted tip date is no longer pinned to its observed one;
pin `window_end_time` if a fixed grid matters for your comparison.

The windowing regression sentinels in `workflow/scripts/validate_windowing.py` are
re-baselined accordingly, with the v11 values retained in comments. The move is
attributable rather than assumed: `data/test_data/expected_summary.json` passes
**unchanged**, so the whole clade-based path — PCPs, mutation counts, GLM rates,
fitness — is byte-stable under the new prior and only the node-date-dependent
`windows/` outputs shifted. Every structural and invariant check passed at the new
values, including the per-window synonymous calibration and the
`delta_fitness_ratio` identity.

`--variance_dates 30` is added to every config that runs chronumental, including
`config_test_data.yaml`. The test tree was already healthy (it is 3,204 nodes and
cannot show the inflation), and its aggregate rate moves only 24.17 → 24.89
subs/yr with the zero-mutation share of branch-time going 1.4% → 0.1%.

#### Added: date-cutoff PCP subtrees

New per-tree config key `pcp_date_cutoffs`
([#149](https://github.com/matsengrp/mat-pcp/issues/149)). For each cutoff, the
whole per-gene PCP family is rebuilt under `pcps/{gene}/upto_{cutoff}/` from the
subtree of samples collected **at or before** that date, so DASM can be trained on
what was knowable then. Filenames inside the cutoff directory are identical to the
full-tree ones, so a consumer points at a different root and its existing globbing
works unchanged. New outputs:

- `pcps/{gene}/upto_{cutoff}/{clade}_pcps.csv.gz`, `all_pcps.csv.gz`
- `pcps/{gene}/upto_{cutoff}/{clade}_filtered_branches.csv`,
  `filtered_branch_ids.csv`, `pcp_curation_report.txt`
- `pcps/{gene}/upto_{cutoff}/*_pcps_dasm_ready.csv.gz` + `*_dasm_filter_report.txt`
  + `*_dasm_filter_stats.json`, and `dasm_ready_per_clade.done`
- `pcps/cutoff_summary.csv` — the roster (one row per (cutoff, clade))
- `mat/clade_counts_by_cutoff.csv` — the checkpoint's counts
- `mat/cutoffs/upto_{cutoff}/{clade}_samples.txt`, `{clade}_tree.pb`

`config-2026-08-06-six-genes.yaml` carries one cutoff, `2023-01-01`.

**The truncated PCPs are re-extracted, not filtered — and this is measurable, not
theoretical.** `matUtils extract -s` returns the subtree *induced* on the retained
samples, so internal nodes that lose all but one child are collapsed and their
mutations merged onto the surviving branch. On the test data's `2020-06-01` arm, 2
of 7 ORF1ab cutoff PCPs have a (parent, child) sequence pair that occurs nowhere in
the full-tree table: sample `MEX/SEARCH-3636-TIJ/2020` has parent `node_13` at
branch length 1 in the full tree and parent `node_1` at branch length **4** at the
cutoff. A row filter over `all_pcps.csv.gz` would therefore have kept a PCP whose
parent is not reconstructible from pre-cutoff samples *and* dropped three mutations
outright, leaving a set of parent-child pairs that is the branch set of no tree.

**The degenerate case is the ordinary path.** A cutoff equal to the tree's
`max_leaf_date` selects every sample, so its outputs are **byte-identical** to the
full-tree ones — verified on the test data across all four genes for both
`all_pcps.csv.gz` and `all_pcps_dasm_ready.csv.gz`.
`config_test_data.yaml` carries that arm alongside a truncating one.

**A clade needs at least two samples at a cutoff, and the configured
`min_clade_size` does not guarantee it.** Every production config sets
`min_clade_size: 0`, which is harmless on the full-tree path — a clade only reaches
the roster because metadata rows carry it, so it always has samples — but at a
cutoff a clade that does not exist yet keeps zero, and `0 >= 0` marked all 26 such
(cutoff, clade) pairs on the 2026-08-06 trees `adequate`. The checkpoint committed
the fan-out, and `samples_upto_cutoff`'s empty-list guard then raised on every one,
taking the downstream aggregates with it. `cutoffs.MIN_SAMPLES_AT_CUTOFF` now floors
the configured value at **2**, not 1: a one-sample subtree writes a well-formed
`.pb` and then kills `bte.MATree` with **SIGSEGV** (observed on 25C at 2023-01-01,
once per gene; 2- and 3-leaf subtrees cut from the 5-leaf 23E tree both load
cleanly, so the boundary is exactly one leaf). Only the sub-2 cases are floored — a
clade with a handful of samples is kept even when it yields zero rows for some gene,
matching what the full-tree path already ships under the same setting. No CI run can
observe any of this, since `config_test_data.yaml`'s `min_clade_size: 2` floors the
comparison by accident; `tests/test_pcp_date_cutoffs.py` drives the real checkpoint
at `min_clade_size=0` and mutation-tests the floor in `modules/cutoffs.py`.
`validate_cutoff_pcps` additionally flags a surviving
`mat/cutoffs/{clade}_samples.txt` for an `included=False` row as a stale
intermediate.

**Cutoff selection also drops samples the tree dates past the cutoff
([#149](https://github.com/matsengrp/mat-pcp/issues/149)).** Some metadata
collection dates are wrong by years, so answering a cutoff from the `date` column
alone admits post-cutoff genomes: on the v12 public tree's 2023-01-01 set, 16
leaves are JN.1 / KP.3.1.1 genomes — lineages that did not exist in 2023 —
reported 2020–2022 and predicted 337–570 days past the cutoff, arriving in
batches that share one placeholder date. The new optional
`pcp_max_predicted_days_past_cutoff` (shipped at **30**) drops a sample whose
chronumental predicted date lands more than that many days after the cutoff.

The tolerance is non-zero because the predicted date is fitted: median
|predicted − reported| is 10 days on both production trees (p95 35–37), so a
sample collected days before the cutoff can predict past it on fit noise. At 30
days the filter removes 826 (0.011%) and 2,695 (0.018%) leaves from the two
2026-08-06 trees, catching every one of the 36 / 272 that sit more than 90 days
past the cutoff. It is deliberately tested against the **cutoff** rather than
against the reported date: dropping on mere disagreement is a broader filter that
also removes records whose dates disagree while both sit before the cutoff, which
are untrustworthy but not leaks.

Three consequences for consumers. `pcps/cutoff_summary.csv` gains
`n_predicted_late_dropped`, `n_undated_kept` and `max_predicted_days_past_cutoff`,
so the published set records the bound that produced it. The cutoff sets now
depend on the **node dating**, so changing `chronumental_kwargs` changes which
PCPs exist — the filter is confined to the cutoff path because the full-tree
outputs never read the reported date. And a cutoff equal to `max_leaf_date`
reproduces the full tree byte-for-byte only when the filter removes nothing;
`validate_cutoff_pcps` reads the drop count and asserts byte-equality or
byte-inequality accordingly rather than assuming either. At the shipped bound the
filter removes nothing on the test data, so CI outputs do not move.

**Known leakage, stated rather than hidden.** `pcps/{gene}/masked_nt_sites.csv`
(`{gene}_codon_sites_to_mask.txt` until #158, below) and
`pcps/{gene}/censored_mutations.csv` are *not* recomputed per cutoff; they come
from the full tree's count table and from `data/usher_masked_sites.yaml`. A strict
holdout would rebuild the mask from pre-cutoff data only, which means re-running
the whole counting and GLM path per cutoff. The leak is confined to which sites are
flagged as sequencing artifacts — not to any fitness signal — and the censor table
is keyed by clade, so extra post-cutoff clades in it are inert for a consumer that
looks masks up per clade.

Clade founders are likewise not recomputed: a clade's founder is a property of its
defining mutations, not of which of its samples have been collected yet.

#### Landed after the initial v12 tagging (the tag was moved)

The items below were merged onto `main` after `v12` was first tagged at
`d0fa417`, and the `v12` tag was moved forward to include them rather than
bumping to v13: v12 has no downstream consumers yet -- no model has been trained
on its PCPs and they are not registered in `data-central` -- so a bump would
create a version whose only distinction is a v12 nobody used.

**The first four changed no data.** Two are additive files, one is a
payload-neutral gzip-header fix, and one changes only `threads`/`mem_mb` and log
lines. **The fifth does.** #158 changes which PCPs survive the DASM-ready drop
filter, so a tree built from `d0fa417` and one built from the final moved tag do
*not* carry the same `*_pcps_dasm_ready.csv.gz` -- any v12 output copied or
hashed before that re-run is stale. Every *other* v12 output is unaffected: only
the four `curate_pcps_for_dasm*` rules are downstream of the mask, so the
rebuild is those rules and their collectors (1,123 jobs across both trees) and
nothing else -- not node dating, not the count table, not the GLM, not fitness,
and not PCP generation itself, since `all_pcps.csv.gz` is *upstream* of the
filter.

#### Fixed: `mat/filtered_metadata.tsv.gz` is now byte-reproducible

`filter_metadata.py` was the one gzip writer in the pipeline still on bare
`compression="gzip"`, so pandas embedded `mtime=now` and an unchanged re-run
produced a different md5. v12 shipped that way -- the released public tree's
copy reads `mtime=1787704712` (2026-08-26 00:38 UTC) -- which matters because
`data-central` manifests pin `md5`/`xxh3` per file, so a re-run reads as a data
change. It now takes the shared policy from `modules/pcpio.py`.

**Payload-only.** Verified on the test tree: the decompressed md5 is unchanged
(`fb209217e33ad6e4182f2549a2d380a7` before and after), only the gzip header
moved, and a forced re-run is now byte-identical. The nine rules that read this
file therefore produce identical output; every byte-equality check in
`validate_test.py` (degenerate cutoff arms, degenerate cap arm) still passes
after a full 273-job test-data rebuild.

`pcpio.REPRODUCIBLE_GZIP` is the policy's new, non-PCP-specific name;
`PCP_CSV_COMPRESSION` remains as an alias so no PCP script's body changes --
editing one is a `code` rerun trigger and would restate every PCP in the tree
(17 GiB apparent on gisaid v12) to produce byte-identical output.

**Guarded by a sweep, not a unit test.** `validate_test.py::validate_gzip_reproducibility`
walks every `.gz` the pipeline *wrote* and asserts `mtime == 0` (113 files on
the test tree; the 2 symlinked upstream inputs are skipped, since their headers
are not ours to set). That covers any future writer that forgets, which a test
aimed at this one call site would not, and it is the check whose absence let
this ship: the payload was always correct, every consumer reads the decompressed
stream, and nothing compared bytes across runs. It was confirmed to fail on the
pre-fix tree before the fix was applied.

#### Added: the global mask at nucleotide granularity (`pcps/{gene}/masked_nt_sites.csv`)

Per-gene, per-nucleotide **clade-independent** mask for DASM training
([#153](https://github.com/matsengrp/mat-pcp/issues/153)). Additive -- a new
file, reading no existing schema and read by no current consumer -- so the
`CLAUDE.md` additive-output carve-out applies and it ships without a version
bump.

The other half of #144's coordinate contract. `censored_mutations.csv` carries
the two *clade-specific* reasons of `masking.compute_exclusions`' five; this
carries the three *clade-independent* ones (`sites_to_exclude`,
`vcf_masked_sites`, `site_include_range`) with a `reason` column naming which,
at nucleotide rather than codon granularity. Together the two give a consumer
the complete nucleotide mask with no codon widening anywhere. Columns:
`nt_site`, `nt_index`, `reason`, sorted by `(nt_index, reason)`.

**What the codon widening costs.** `{gene}_codon_sites_to_mask.txt` is this
same mask widened to codons, so one suspect nucleotide takes its two innocent
neighbours with it: 121 masked nucleotide sites become 345 masked nucleotides
across the six v12 production genes, a **2.85x** over-mask (ORF1a 53 -> 156,
ORF1b 39 -> 105, S 18 -> 51, N 8 -> 24, M 2 -> 6, E 1 -> 3). Those totals are
sums over genes: ORF1a and ORF1b overlap by 39 nt and share one masked site
(13476), so the six files hold 121 (gene, site) pairs over **120** distinct
sites -- and the per-gene sum is the right accounting for the over-mask, since
the two genes read 13476 at different codon offsets and each pays the full
three nucleotides. #144 measured the
downstream effect: restricting the DASM-ready drop rule to masked *nucleotides*
recovers 12,240 S PCPs and 5,523 N PCPs on the v10 tree.

**One row per `(nt_index, reason)`, not per `nt_index`.** 18 of those 121 sites
are in both the ProblematicSites VCF and the config list, so they emit two rows
at one index and the six genes' 121 sites give 139 rows. The file is long-form
rather than `;`-joining reasons into one cell -- `CLAUDE.md` pattern 10 records
what positionally-paired joined cells cost a consumer that flattens them.

**A separate rule, not a second output on `get_problematic_sites`.** That rule
already computes this exact set (`site_all_excluded`) and throws it away after
widening it, so adding the output there would have been the smaller diff. But
its `{gene}_codon_sites_to_mask.txt` has seven consumers, one of them
`curate_pcps_for_dasm`, and re-running it to add a file would restate every
PCP in the tree for a file nothing yet reads.

**Nothing was retired in #153, and both deferrals were then taken up by #158
below.** As shipped in #153, `{gene}_codon_sites_to_mask.txt` still drove the
DASM-ready drop filter, and changing that drop rule to nucleotide granularity
was out of scope because `curate_pcps_for_dasm.py` assigns the train/val split
*after* filtering (`rng.random(len(pcp_df))`), so any change to the row count
reshuffles every row's assignment. #158 accepted that reshuffle -- no model had
been trained on the v12 PCPs -- retired the codon file, and rebuilt both trees.

**Three guards, all of which pass today.** The new rule reads the codon file as
an *input* and raises unless widening these nucleotide indices reproduces it
exactly -- the anti-drift check that makes retiring the codon file later
mechanical rather than a re-derivation. It is not a tautology: the two sides
reach codons by different routes (`get_problematic_sites.py` reads
`counts_all.csv`'s `codon_site` column for a GTF-carried gene and inverts CDS
blocks for a `pcp_gene_cds_blocks` gene; this script inverts blocks for both),
and it was verified to hold with exact set equality on both v12 production trees
and the v12 test tree before being specified. The emitted site set also
reconciles against `site_all_excluded` from `counts_all.csv` in **both**
directions -- 628 globally excluded sites genome-wide, and the two derivations
agree exactly on all three v12 trees -- with distinct messages, because the two
failures mean different things: a site the count table excludes everywhere but
no global reason explains is masked clade-specifically in every clade, which
`reason` cannot describe, while the reverse means the count table was built
against a different config or VCF. And `nt_index` round-trips as a *string*
identity against the reference, which catches a blocks-vs-sequence mismatch that
index arithmetic passes.

**`site_include_range` is in the schema and in no shipped output.** Every config
bounds the genome at 266-29674 and no PCP gene has a nucleotide outside that, so
only two of the three reason values ever appear. The third is exercised on a
fixture; assuming two would leave a future config's rows unhandled.

**What no pipeline run can check.** The CI run builds this file non-vacuously
(23 rows for S, 104 for ORF1ab, 39 for ORF1b, 1 for E on the test tree), which
is more than #144's censor table manages -- but no VCF or config entry falls on
ORF1b's shared nucleotide 13468, so the one place the genomic->index map is
one-to-many is unreachable from any run; the `site_include_range` reason is
likewise unreachable; every configured gene's mask is non-empty on every shipped
tree, so the legitimate header-only case is too; and all three guards pass on
both production trees, which says nothing about whether they fire.
`tests/test_masked_nt_sites.py` covers all four on fixtures, and mutation-tests
each guard against deliberately corrupted copies of the shipped script -- and,
for the reason vocabulary, of `workflow/modules/masking.py`, where the
definition actually lives.
`validate_test.py::validate_masked_nt_sites` is the end-to-end counterpart: as
shipped in #153 it re-checked the codon pair *as it sits on disk* (the rule
checks the inputs it was handed, so refreshing the codon file alone is the
failure a run can see) -- #158 removed that half with the file -- and it checks
`nt_index` against the length of the gene's founder slices, the coordinate
system the PCP sequences are actually in, which no single rule compares against.

`masking.global_masked_sites` now delegates to a new reason-bearing
`global_masked_site_reasons`, so the three membership tests are written once.
The set it returns is unchanged, pinned by test.

#### Thread and memory allocations corrected to their measured values

No output changes. `threads` and `mem_mb` are scheduler reservations and
neither is a Snakemake rerun trigger, but the `-T {threads}` insertions below
change the `shell:` body of six rules, which **is** the default `code` trigger
-- and one of them, `filter_mat_tree`, is the root of the DAG. The released
v12 trees' stored provenance records the pre-change command (verified: their
`filter_mat_tree` and `export_newick` metadata contain no `-T`), so extending
either tree requires `--rerun-triggers mtime` or Snakemake rebuilds everything
downstream, the PCPs included -- 17 GiB apparent on gisaid v12, 7.4 GiB on
public, not the 470 GiB of the pre-gzip v8 tree. The outputs themselves are
byte-identical, so a tree already built stays *correct*; it is the provenance,
not the data, that moved.

No script in the pipeline reads `snakemake.threads`, and only
`optimize_mat_tree` interpolates `{threads}` into a shell command, so every
other allocation above 1 was reserving cores that idled -- at `threads: 4` a
`-j 32` run schedules 8 concurrent jobs, not 32. Six rules measured
single-threaded on the v12 gisaid tree (`cpu_time/wall`: `ntmut_fitness` 0.97
over 8.0 h, `mat_clade_subset` 0.86 over 5.1 h, `window_subtree_counts` 0.98,
`window_expected_counts` 1.00, `master_table` 0.48, `filter_mat_tree` 0.54) and
are now 1. `chronumental` measured 1.25 and keeps 4; `optimize_mat_tree` keeps
12.

**Two of those hour totals were wrong when this entry was first written, each
by a different pooling, and #158 corrected them.** `ntmut_fitness` was quoted
at "31.5 h across 224 jobs" -- that is the **v11 and v12 trees pooled** (228
jobs / 32.1 h), the same rule counted once per version of the same two trees --
and `mat_clade_subset` at 7.1 h, which is **both v12 trees** (198 jobs / 7.4 h).
On gisaid v12 alone they are 57 jobs / 8.0 h and 101 jobs / 5.1 h. The
`cpu_time/wall` ratios are unaffected, since a ratio does not care how many
trees were pooled, so every `threads: 1` here still follows from its
measurement. What does not survive is the magnitude claim: `ntmut_fitness` is
the largest single contributor but only ~25% of the tree's 32.0 h of
benchmarked job time, and no concurrency setting can beat `chronumental`'s
single 6 h 10 min job, so "roughly a 3x speedup of a full run" was an
overstatement of a real but smaller gain.

`mem_mb` was corrected the same way, and it was wrong in both directions.
Three rules were *under*-declared -- `extract_pcps_by_clade` at 8000 against a
measured 77.3 GB peak, `window_subtree_counts` at 16000 against 67.3 GB,
`filter_mat_tree` at 16000 against 31.5 GB -- which is the dangerous direction:
under a scheduler that honours the request, that is a killed job or an
oversubscribed node. Four were over-declared, `master_table` by 68x (8000
against 118 MB). Two of those figures come from a rule's *sibling* rather than
from itself and are recorded that way rather than silently attributed: the
77.3 GB peak is 77330 MB on `extract_pcps_by_clade` and 77347 MB on
`extract_pcps_by_clade_upto`, and the 118 MB is from
`benchmarks/master_table_pre_omicron.tsv`, since `master_table.tsv` itself
records `max_rss` as `NA` on both production trees. `extract_pcps_by_clade` spans 160x across the 422 full-tree jobs it and
`extract_pcps_by_clade_upto` share (197 + 225), so no scalar describes it; it is
now `max(6000, 300 * input.size_mb) * attempt`, which leaves the median job
under 500 MB rather than reserving for the tail. The floor is what most jobs
actually get -- 307 of the 449 checkable full-tree jobs are floor-bound and
*all 684* of the #151 arm jobs are, since thinning shrinks a clade's subtree
without shrinking its PCP expansion proportionally -- so it is sized against
the arms, where 4000 under-granted 2 jobs (`cap_50000_0` ORF1a/21J peaks at
5304 MB from an 8.4 MB subtree). 6000 gives zero under-grants across all 1133
checkable jobs.

All seven `matUtils extract` / `matUtils summary` calls now pass `-T {threads}`.
matUtils' own default is 32, so raising concurrency without pinning it would
multiply oversubscription instead of removing it. Verified output-neutral:
`extract -o`, `-t` and `-S` are byte-identical at `-T 1`, `-T 32` and the
default, and a full test-data rebuild byte-matches the previous tree.

Three of those call sites -- `export_newick`, `translate_mat` and
`mat_sample_paths` -- declare no `threads:`, so they do not consult the config
block at all (not even its `default`) and `{threads}` resolves to Snakemake's
own 1. None carries a `benchmark:` either, so that 1 is the one value here
inferred rather than measured. `export_newick` is the case to watch: a single
job over the whole tree, so it trades 32 matUtils threads for 1 with no
concurrency to gain in return.

#### Counts and PCPs for clade subtrees at reduced sampling depth

[#151](https://github.com/matsengrp/mat-pcp/issues/151). Additive by the
`CLAUDE.md` carve-out: `{arm_dir}` is an *optional* path segment, so every
existing output path is byte-for-byte unchanged — pinned by a degenerate arm
(a cap above every clade's size) rather than by inspection. No existing schema is
read or moved, and the arm rules read one existing output
(`glm/curated_counts*.csv`) without changing it. Ships no-bump and rides the next
schema-breaking bump.

**New config section.** `clade_subsamples` — a list of entries, each expanding
to one **arm** per cap:

```yaml
clade_subsamples:
  - max_samples: [50000, 20000, 5000]   # every clade above the cap
    seed: 0
```

`max_samples` thins **every clade above the cap** down to it and leaves smaller
clades untouched, giving one arm per cap, named `cap_{max_samples}_{seed}` (e.g.
`cap_50000_0`). An arm therefore intervenes on the tree's **composition** rather
than only its size. Its unit is *derived* from the tree's clade sizes rather than
named, which is what lets one arm span a wide range of effective depths at once —
at `max_samples: 50000` on the v12 gisaid tree, 30 of 56 clades are capped with
effective fractions from 1.15% (21J) to 100% — and makes the untouched clades
byte-identical controls by construction. Membership is *strictly* above the cap.
A cap at or above every clade's size thins nothing: that is the **degenerate
arm**, and must be byte-identical to the full tree.

`sampling_fractions` and `unit` are rejected **by name** rather than as unknown
keys: they belonged to an earlier fraction-based arm that never shipped, so a
config written against them says what happened instead of reading as a typo. See
`CLAUDE.md` pattern 15 for why a cap replaced them.

Empty in every production config; the arms are launched by naming their paths,
since a full-size arm costs ~8 CPU-hours.

**New outputs.** Per arm, under an inserted `{arm}/` path segment:
`mat/clades/{arm}/`, `mutations/{arm}/`, `mutation_counts/{arm}/`,
`{arm}/counts_all.csv`, `glm/{arm}/annotated_counts.csv`, `fitness/{arm}/`,
`aamut_fitness/{arm}/` and `pcps/{gene}/{arm}/`.

A nominal cut is not an evidence cut — a branch survives whenever any sample
below it does, so the measured production caps keep 23.2% of the tree's mutation
counts from 11.5% of its sequences at `max_samples: 50000`. `count_fraction` in
`correlation_summary.csv` is where that measured retention is reported, and it
is the only retention fraction the arms ship.

**No roster file.** Unlike #137's `glm/era_fit_summary.csv` and #149's
`pcps/cutoff_summary.csv`, the arms ship no `(arm, clade)` roster. A clade
excluded for falling below `min_clade_size` after thinning therefore contributes
no row and no files, so it is indistinguishable from one a wiring mistake
dropped; that exclusion needs `min_clade_size > max_samples`, which no config
sets, and `tests/test_clade_subsamples.py` is its only coverage. Each producer's
per-limit branch-QC tallies are **log** lines rather than sidecar files.

**The analysis, not just the arms.** `correlation_summary.csv` at the output root
is the headline deliverable: one row per `(arm, clade, estimator, population)`
with `pearson_r`, `spearman_rho`, `rmse`, `bias`, `regression_slope` and —
always — the `n_mutations` they were computed on and the evidence they rest on.

**What the thinning cost is `count_fraction`**, and it is the only retention
fraction reported. `sum(actual_count_arm) / sum(actual_count_full)` over the
whole grid, beside `sum_actual_full` / `sum_actual_arm`. A fraction of *distinct
scored mutations* is deliberately not also shipped: counting mutations rather
than observations treats one falling from 900 counts to 3 as fully retained, it
diverges from the count fraction by up to 30× in practice (21J at cap 5,000:
0.0033 against 0.103), and it predicts the fitted slope worse (Spearman 0.940
against 0.985 over the 120 completed cap fits). `n_scored_full` /
`n_scored_arm` remain as the raw deletion counts.

The population is a **fixed ground-truth set defined on the full-depth row**:
`max(actual_count, expected_count) >= subsample_count_threshold` at full depth,
so it is the same set of mutations at every sampling depth and coefficients are
comparable across arms. Two alternatives are both wrong and both look reasonable.
Reading the threshold off the *arm's* row is survivorship bias — it drops exactly
the mutations the thinning destroyed, so the denominator moves with the cut and a
degrading estimator reports a flat correlation over an ever-easier population.
Correlating over the whole grid measures the grid: every grid row carries a
fitness value even when nothing was observed and those rows do not depend on
sampling depth, a mistake that reads 0.619 on the test tree where the 29
genuinely scored mutations give 1.000.

`pearson_r` is never reported alone, because it is invariant to any linear
transform of the arm's estimates and so can see neither a systematic shift nor
the shrinkage toward zero that thin evidence produces: at `cap_5000_0` 21J's
`regression_slope` is **0.117** while `pearson_r` still reads 0.431, and its
estimates' sd falls from 1.77 to 0.48 — an 8.5× compression that r prices at a
halving.

Clades an arm did not thin are reported as controls (`thinned=False`) and must
reproduce full depth exactly, which is the end-to-end evidence that an arm did
not reach a clade it was never meant to touch.
`notebooks/cap_arm_scatters.py` (marimo) opens tree-wide — sequences per clade
against the cap lines, coloured by when each clade appeared, then the tree-level
sequence and mutation totals — and then reports each clade's count fraction,
count eCDFs and ground-truth scatter.

**What an arm does not rebuild.** The GLM neutral fit
(`glm/curated_counts*.csv`, `glm/master_table*.csv`, `rates_table*.csv`), the
clade founders, `ref/`, `mat/node_dates*`, `windows/`, and each gene's codon mask
and censor table. The fit being shared hands the counts arm full-tree neutral
information it would not have if the clade were genuinely this thinly sampled,
which is conservative for the hypothesis being tested. The codon mask being
shared is a *no-op* rather than a leak — it is derived from config, the
ProblematicSites VCF, `usher_masked_sites.yaml` and the founder grid, never from
a count column — unlike #149's temporal carve-out.

**Operational note.** `pcp_from_tree.py` and `count_mutations.py` changed, so
snakemake's `code` trigger marks the released v12 trees out of date. No output
is missing there, though — both scripts only gained log lines — so
`--rerun-triggers mtime` leaves the released trees alone. The count and PCP
payloads are unchanged.

The three test-data arms also add **13.7 min** of benchmarked job time to a
**6.0 min** baseline (`ntmut_fitness_by_clade` at ~72 s per (arm, clade) is ~11
min of it), so CI's `Run test pipeline` timeout moves 30 -> 45 minutes. The arms
are not trimmed to fit: one is degenerate (the byte-identity check), one
truncates, and one thins a clade below `min_clade_size` so it drops out of the
grid, and no other arm covers any of the three.

#### Housekeeping: `config/` slimmed from 14 files to 4, production renamed to `config.yaml`

No output changes. `config-2026-08-06-six-genes.yaml` is renamed to
`config/config.yaml` and ten stale configs are deleted, leaving production plus
the two test configs plus `overlay-subsample-cap.yaml`.

**Nine of the ten could not have run.** Four (`config-2026-04-22-gisaid-and-public.yaml`,
`config-gisaid-and-public-2023-01-01_v4.yaml`, `config-gisaid-and-public-2023-03-01_v4.yaml`,
`config-gisaid-and-public-2026-04-22_v4.yaml`) plus three ad-hoc copies under
`config/_ermine_adhoc_backup/` carry the retired scalar `output_dir` / `mat` /
`metadata` schema that the `trees` mapping replaced, so they fail immediately
against the current Snakefile. That is invisible from a filename, which is how
they accumulated. The other two were current-schema but superseded:
`config-2026-04-22-gisaid-and-public-six-genes.yaml` (the released v10 tree) and
`config-gisaid-and-public-BA2-JN1-XFG.yaml` (three trees, none built).

**Deleting a config does not destroy it.** The config that built any tagged tree
is recoverable with `git show <tag>:config/<file>`, so provenance rides on the
tag rather than on a file kept in `HEAD`. That is what makes deleting the v10
config affordable.

**Three consequences worth stating.** `config/config.yaml` has now meant three
different things -- production, then a 2022/2023 `pcp_genes: [S]` config that
CLAUDE.md carried a paragraph warning was *not* production, and now production
again -- so any stale reference to it should be distrusted rather than trusted.
Its line ending changed from **CRLF to LF**, because the ending travels with the
file's contents and not with the path; the CRLF list in CLAUDE.md says so
explicitly. And CI's `Validate config schema` step opens `config/config.yaml` by
name, so it now validates the production config, where before it validated one
nobody ran -- verified passing, as is
`test_glm_reference_equivalence.py::check_configs_use_reference_boundaries`,
which globs `config/*.yaml` and reports all 4 remaining configs carrying the
reference light-switch boundaries.

**Corrected while answering "why isn't the overlay just part of `config.yaml`?":
`clade_subsamples` is a switch, not a preference.** `rule all` includes
`arm_targets()`, so a non-empty `clade_subsamples` puts every arm's PCP,
fitness and correlation targets into a bare run. Measured on the two
2026-08-06 trees, layering `config/overlay-subsample-cap.yaml` onto the
production config takes a `--rerun-triggers mtime` dry run from **1,123 jobs
to 4,067** -- +528 `extract_pcps_by_clade`, +1,248 `curate_pcps_for_dasm`,
+88 each of `mat_clade_subset` / `translate_mat` / `mat_sample_paths` /
`subsample_clade_samples`, and a full re-aggregation per arm -- at ~8
CPU-hours per full-size arm. Five places (`arm_targets()`' own docstring, the
`rule all` comment beside the call, the overlay header, `README.md`'s config
table, CLAUDE.md pattern 15, and the arms notebook's empty-state message) said
the arms "are launched by naming their paths", which reads as though `rule all`
did not request them and makes folding the overlay in look free. The #151 entry
below still carries the original wording; this is the correction.

#### Changed: the DASM-ready drop filter is nucleotide-granular; the codon mask is retired

**This is the one post-tag change that moves data.** See the note under "Landed
after the initial v12 tagging" above.

`curate_pcps_for_dasm.py`'s filter 6 now drops a PCP only when every
nucleotide-level mutation sits at an `nt_index` listed in
`pcps/{gene}/masked_nt_sites.csv`. Through v12 it dropped a PCP whose every
mutation fell in a masked *codon*, while DASM's loss censors at nucleotide
granularity from `censored_mutations.csv` (#144) and `masked_nt_sites.csv`
(#153) -- so a PCP was discarded here as carrying no signal outside masked
codons while the loss it would have fed *would* have seen signal, at an unmasked
nucleotide inside one of those codons. One mask now serves both ([#158](https://github.com/matsengrp/mat-pcp/issues/158)).

**Removed:** `rule get_problematic_sites`, `workflow/scripts/get_problematic_sites.py`
and the `{gene}_codon_sites_to_mask.txt` outputs. A copy surviving in an output
tree from an older run is a stale artifact -- no rule reads it or keeps it in
step -- and `validate_test.py::validate_masked_nt_sites` reports its presence as
a failure.

**What the codon widening was costing.** 121 masked nucleotide sites occupied
115 codons covering 345 nucleotides across the six v12 production genes, a
**2.85x** over-mask. Per gene: S 18 -> 17 codons -> 51 nt, ORF1a 53 -> 52 ->
156, ORF1b 39 -> 35 -> 105, M 2 -> 2 -> 6, N 8 -> 8 -> 24, E 1 -> 1 -> 3. The
ratio is not a uniform 3x because masked sites share codons. (Measurement trap:
none of those files ended in a newline, so a `wc -l` census undercounted each by
one and reported E's one-codon mask as 0. `grep -c ''`.)

**The new rule keeps a superset, weakly, and strictly wherever a codon is
masked.** #153's guard 2 asserted that widening `masked_nt_sites.csv`'s indices
reproduced the codon file exactly, so every masked nucleotide lies in a masked
codon, so an unmasked codon holds no masked nucleotide -- hence any difference
the old rule found is also a difference at an unmasked index. That guard passed
with exact set equality for every configured gene on both v12 production trees
and the test tree, which is the one-time evidence that this was a substitution
rather than a change of mask; it is deleted along with the file it compared
against, and `tests/test_masked_nt_sites.py` is now the sole coverage of the
CDS-block inversion.

**Coordinate change, and the trap in it.** `{gene}_codon_sites_to_mask.txt` held
1-based codon positions and its reader subtracted one; `nt_index` is 0-based
into the gene's PCP sequence and is read as-is. The `mask_zero_indexed` param
was removed rather than set `True`, so no call site can reintroduce the
subtraction. The file is long-form -- one row per `(nt_index, reason)`, 139 rows
over 121 pairs -- so the filter and `num_masked_sites` take `set(nt_index)`.

**`*_dasm_filter_stats.json` changes meaning**: `num_masked_sites` now counts
distinct masked `nt_index` values (121 / 18 on the production genes) rather than
codon sites.

**No pipeline run can see this change.** Applying both predicates to the v12
test tree's PCPs gives identical row sets for every gene -- S 8/8, ORF1ab 23/23,
ORF1b 13/13, E 1/1 -- because no test-data PCP mutates an unmasked nucleotide
inside a masked codon. So CI is green whether the filter is nucleotide-granular,
codon-granular, or shifted by one; `data/test_data/expected_summary.json` needs
no regeneration and no md5 moves. `validate_test.py::validate_nt_filter_superset`
reports **VACUOUS** rather than success on such a tree, and the new
`tests/test_dasm_ready_nt_filter.py` is the only non-vacuous coverage: it execs
the real script against a stub `snakemake`, checks the off-by-one in both
directions, covers the ORF1b frameshift junction (unreachable from any run), and
mutation-tests the reader by corrupting `workflow/modules/masking.py`, where
`masking.read_masked_nt_indices` now lives.

**`DASM_READY_ALL_SENTINEL_MD5` is unchanged, and its claim is narrowed in
writing** to filters 1-5 plus the train/val RNG. dasm2's own masking is still
codon-granular, so the two implementations now deliberately disagree wherever a
masked codon holds an unmasked mutated nucleotide. The value does not move
because the sentinel never exercised filter 6 in either implementation:
`summarize_dasm_ready_pcps` runs only on `pcps/S/`, where the codon filter
dropped 0 of 8 valid PCPs.

`validate_test.py::validate_spike_mask_all_clades` becomes
`validate_global_mask_all_clades`, fanned over every PCP gene rather than
hardcoded to S, and reconciles `masked_nt_sites.csv` against `counts_all.csv`'s
`site_all_excluded` in genomic coordinates. One direction -- every emitted site
is all-clades-excluded -- holds for any gene; the converse needs the count
table's GTF-derived `gene` column, which a `pcp_gene_cds_blocks`-only gene
(ORF1b) never appears in, so genes where it could not run are named in the
summary rather than passing on an empty expectation. That silent-empty shape is
exactly how #133 happened.

**Rebuild scope, measured rather than assumed.** A dry run against the
production config with `--rerun-triggers mtime` schedules **1,123 jobs across
both trees, all of them `curate_pcps_for_dasm*` or their collectors**
(`curate_pcps_for_dasm` 672, `_upto` 402, `curate_all_pcps_for_dasm` 12, its
`_upto` 12, the two collectors 12 each). The two shared mask files need no
rebuild and were verified not to want one: all six `masked_nt_sites.csv` are
**byte-identical** under the new code (the edited script re-run against the
released public tree's own inputs, md5-compared per gene), and `censor_table.py`
changed only a log line, so `censored_mutations.csv` is unchanged by
construction.

The `mtime` trigger is **required**, for a reason predating this change: `main`
already carries a `filter_metadata` code edit from #156, which under snakemake's
default `code` trigger cascades from the DAG root. A default-trigger dry run
reports 199 jobs, but that is an *underestimate* rather than a smaller cascade --
`get_clades` re-runs, so the per-clade fan-out stays hidden behind an unresolved
checkpoint. Both prior post-tag changes were established payload-neutral
(#156's gzip fix differs in exactly the 4 MTIME bytes; #154's `-T {threads}`
insertions were byte-compared at `-T 1`, `-T 32` and the default), so a
`mtime`-scoped rebuild and a from-scratch one produce the same data.

The retired `{gene}_codon_sites_to_mask.txt` files must be **deleted by hand**
from any pre-existing output tree: no rule owns them once #158 lands, so nothing
will clean them up, and `validate_test.py::validate_masked_nt_sites` reports a
survivor as a failure.

All four `curate_pcps_for_dasm*` rules gained a `benchmark:`; none had one, so
the cost of the rules this change touches was unrecorded.

### v11

**The reason for the bump is `data/usher_masked_sites.yaml`: the UShER clade mask
is regenerated against the 2026-08-06 tree, so masking flags in `counts_all.csv`
move, and with them the GLM training set, `fitness/` and `aamut_fitness/`.** Models
trained on v10 fitness outputs should not be mixed with v11 ones.

The mask file is a generated artifact (see
[`s2-clade-mask`](https://github.com/matsengrp/s2-clade-mask)) whose masks are
accumulated down the tree topology, so regenerating it against a newer MAT can move
masks for clades that already existed, not only add the new ones. The vendored UCSC
spec `branchSpecificMask.yml` is unchanged (25 lineages, same pinned commit) — every
difference comes from the tree.

This is what forces the bump rather than the two script fixes below, neither of
which moves an existing output on its own: once the mask file differs, the
`results/*_v10` trees are no longer reproducible from `HEAD`, and the version is the
only thing distinguishing them. `gisaid-and-public_2026-04-22` remains a **v10**
artifact, built with the v10 mask file, and is not rebuilt.

- **Clade era mapping**: `workflow/modules/era.py`'s `CLADE_ERA` gains `25D`-`25I`
  (all Omicron). The 2026-08-06 trees carry 58 Nextstrain clades against the
  2026-04-22 tree's 52, and `era_for_clade` raises on an unmapped clade rather than
  defaulting (#137), so the run stopped at `era_fit_summary` until they were added.
  No existing clade's era changes. `tests/test_era_mapping.py` now checks a frozen
  fixture per tree, with the "maps nothing extra" direction taken against the union
  so it stays two-sided.
- **Per-clade censor table for DASM training** (#144, additive): new per-gene
  `pcps/{gene}/censored_mutations.csv` plus a `censored_mutations.clades.txt`
  roster sidecar, giving the training loss the clade-specific UShER masks at
  nucleotide and direction granularity. UShER masking *deletes* mutations from
  the MAT rather than marking sites ambiguous, so a masked site is censored, not
  ambiguous — the correction belongs in the observation model, not in the
  sequence. The existing `{gene}_codon_sites_to_mask.txt` cannot serve: it never
  reaches the loss, it is codon-granular, and `site_all_excluded` keeps only the
  reasons holding in *every* clade, so the whole clade-specific half of
  `data/usher_masked_sites.yaml` was invisible to training. Both files must be
  applied — this one carries two of `compute_exclusions`' five reasons, and the
  two are not disjoint by site. No existing output changes and no current
  consumer reads it, so the additive-output carve-out applies; it ships inside
  v11 rather than forcing a further bump. New `sequences.cds_nt_positions` /
  `sequences.genomic_to_pcp_indices`, and `tests/test_censor_table.py`, which is
  the only non-vacuous coverage: the CI clades (19A/19B/20A) predate the yaml's
  earliest clade (20B), so the table is empty in every CI run.
- **Unparseable dates no longer abort the run**: `filter_metadata.py`'s
  `robust_fromisoformat` guards all four branches, not only the exact-length-10 one.
  The 2026-08-06 metadata carries 231 rows per tree with the Solr-style range
  `[2022 TO 2024]`, which raised `ValueError` and killed the run in `filter_metadata`.
  `determine_resolution` already classifies such a value `MISSING`, which every
  config lists in `invalid_date_resolutions`, so the intended disposition was always
  to drop it. The count and the distinct offending values are now reported, because
  an unparseable date means an unfamiliar metadata format rather than an ordinary
  missing value. Verified over every distinct date value in all three trees: no
  previously-parsed value changes.
  A **config** date is held to the opposite standard: `config_date` parses
  `min_leaf_date` and raises rather than returning `NaT`. Widening the row
  parser's guard had made a malformed `min_leaf_date` silently disable the
  min-date filter -- it is used only as `date < parsed`, and every comparison
  against `NaT` is False, so zero samples were dropped at exit 0 -- while
  `max_leaf_date`, parsed with a bare `datetime.fromisoformat`, still failed
  loudly. The accepted formats are unchanged. Both halves are pinned by the
  new `tests/test_date_parsing.py`, which execs the real script.
- **New trees**: `config/config-2026-08-06-six-genes.yaml` adds
  `public_2026-08-06` and `gisaid-and-public_2026-08-06`. Kept as a separate config
  from the 2026-04-22 one — `roemer_nextstrain_to_pango` is passed whole as a rule
  param to `clade_founder_fasta`, so adding an entry for a new clade invalidates
  every clade founder of every tree sharing the config. `25I` (BA.3.2) is excluded:
  it resolves in neither founder source, and since #129 that is a hard failure
  rather than a silent fallback to the reference.
- **Aggregate clock rate in `chronumental_qc` check 5** ([#146](https://github.com/matsengrp/mat-pcp/issues/146), additive; no schema change): the `branch_dt_vs_mutations` REPORT row in `mat/node_dates_qc.tsv` now also carries the tree's own implied rate -- Sigma mutations / Sigma branch-years, exact over the per-branch arrays -- as a ratio to the nominal clock and to chronumental's pre-fit root-to-tip estimate, plus the zero-mutation share of total branch-*time*. The existing days/mutation figure is the **incremental** slope between adjacent single-count bins, which cancels the zero-mutation intercept by construction; [#145](https://github.com/matsengrp/mat-pcp/issues/145) confirmed that the intercept is exactly where chronumental's duration inflation lives, so the slope read 11 d/mutation against a ~15.3 d nominal and looked healthy while the aggregate sat 4.3x below root-to-tip. No data output moves and nothing programmatically consumes this file, so the additive carve-out applies -- but note the already-built v11 trees do not carry the new detail until `chronumental_qc` is re-run against them. New `node_date_qc.implied_clock_summary` / `implied_clock_note` / `parse_root_to_tip_rate`, four new checks in `tests/test_node_date_qc.py`, and `workflow/scripts/chronumental_sweep.py` (a standalone harness, no pipeline rule).
- **Per-bin implied clock rate in `chronumental_qc` check 5** ([#146](https://github.com/matsengrp/mat-pcp/issues/146), additive): three new columns in `mat/node_dates_branch_dt_summary.csv` (`mutations`, `branch_years`, `subs_per_year`) and a per-bin rate list in the `branch_dt_vs_mutations` REPORT row, each bin tagged with its share of total branch-time. The aggregate rate added above says the clock is 0.40x nominal but not where the deficit is; this decomposes it, and distinguishes two stories that aggregate cannot. If the fit were tracking gradual evolution and letting saltational branches sit as Poisson outliers, the low-count bins would land near the clock and the high-count bins far below it. On the v11 trees the reverse holds: bins 1-5 climb 13.5 -> 25.1 subs/yr, arriving at the ~23.9 nominal; the >20-mutation bins run *above* it at 57.9 and 72.0, so the fit compresses the jumps rather than stretching them; and the entire deficit is the zero-mutation bin, 5.77 M branches averaging 22.5 days that hold 46% of the tree's elapsed time and contribute no mutations. `mutations` sums real per-branch counts rather than bin midpoints (a midpoint reading moves the aggregate 9.47 -> 9.59, and the ranged bins are exactly where the punctuation lives), and the zero-mutation bin is reported rather than dropped as undefined, since 0 subs/yr over 46% of the time is the finding. Adds columns to an existing QC file rather than a new output, which no rule consumes; the unit test asserts the bins sum back to the aggregate.
- **Root-to-tip scatter** ([#146](https://github.com/matsengrp/mat-pcp/issues/146), additive; no schema change): two new outputs, `mat/node_dates_rtt.csv` (the exact joint histogram of collection date x root-to-tip divergence over day-resolution tips) and `mat/node_dates_rtt_scatter.png` (its rendering, from the new `chronumental_rtt_plot` rule on the new `workflow/envs/plot.yml`), plus a `root_to_tip_regression` REPORT row in `mat/node_dates_qc.tsv`. The aggregate check above divides by chronumental's pre-fit root-to-tip slope because that is the only *independent* reference available -- the fitted rate is near-identity with the aggregate under a learned clock -- but chronumental prints that slope and discards the cloud it regressed, and one number describes a tight line and a fan of recombinants equally well. Both axes are integers, so the histogram is the joint distribution rather than a summary of it and the figure's regression is bit-identical to the per-tip cloud's (asserted in `tests/test_node_date_qc.py` against an expanded point array). Plotting gets its own env rather than widening `default.yml` or `bte.yml`, either of which would hand every rule sharing it a `software environment has changed` trigger. The figure also draws chronumental's **fitted** clock -- not as a third slope but as the model's own prediction, `rate * (date - root_fitted_date)` from zero divergence on the root's fitted date, which is exact under chronumental's parameterization because a node's date is the root date plus the cumsum of its path's durations. The vertical gap between that line and the cloud is #145 in mutations: on `public_2026-08-06_v11` a fitted 9.36 subs/yr predicts 62 mutations at the last collection date, where the cloud's own regression reads 247. Its origin comes from a third new output, `mat/node_dates_rtt_anchor.csv` (the root's fitted date), a sidecar because finding the root needs the tree that `chronumental_qc` has loaded and the plot rule deliberately has not -- and because chronumental's logged `root_date` field is an internal parameterization rather than a date in days (the two arms whose fields read -17.5946 and -17.5023 wrote root dates 0.81 days apart; read as days the field predicts 2.2 hours, as years 34 days). The rate is read from the **last** logged progress line with its step number: `step:0` carries the pre-fit estimate after one update, so a first-match parse yields a plausible clock agreeing with its own starting point and 4.3x wrong. Additive carve-out applies; as with the check above, already-built v11 trees do not carry these files until `chronumental_qc` is re-run.
- **`rule chronumental` resource declarations** ([#146](https://github.com/matsengrp/mat-pcp/issues/146)): `mem_mb` 16000 -> 64000 and `runtime` 240 -> 480, against a measured 46.6 GB peak RSS over 282 minutes on `gisaid-and-public_2026-08-06` at `--steps 1000`. The old values were under the real peak on both axes; production runs use a local executor with no `--resources` ceiling, so nothing enforced them -- the same situation `chronumental_qc` was in before #139. Affects scheduling only, no output.

### v10 (EPIC [#138](https://github.com/matsengrp/mat-pcp/issues/138))

**The reason for the bump is [#137](https://github.com/matsengrp/mat-pcp/issues/137):
the neutral rate model is now fitted once per era instead of once globally, so
`fitness/` and `aamut_fitness/` move on any tree spanning both eras.** Models
trained on v9 fitness outputs should not be mixed with v10 ones.

The other three items in this release change no output on their own — #135 and
#139 are measurement-only, #136 is an environment pin that reproduced v9's md5s
exactly — and ride the coordinated bump rather than carrying one each.

- **[#136](https://github.com/matsengrp/mat-pcp/issues/136)**: `workflow/envs/bte.yml`
  now pins `bte>=0.9.3` with `python>=3.10,<3.11`. `bte<=0.9.2`'s
  `MATree.get_haplotype()` keeps the *first* mutation at a twice-mutated position and
  discards later non-reversions, which would corrupt every PCP parent haplotype
  (`pcp_from_tree.py:206`) and every window founder mutation set
  (`windows/founder_muts.csv`). v9 was unaffected only by luck of the solve.
  **No output change**: the re-solved env moved (bte build `py310h184ae93_1` →
  `py310h1153794_2`, python 3.10.19 → 3.10.20) and a full test-data run still
  reproduced `data/test_data/expected_summary.json` exactly, including every md5.
  So this needs no bump of its own (#138 decision 4). New guard:
  `tests/test_bte_haplotype.py`.
- **[#135](https://github.com/matsengrp/mat-pcp/issues/135)** (measurement only, no
  behaviour change): `workflow/scripts/audit_off_grid_drop.py` +
  `analysis/135-off-grid-drop/` decompose `build_count_table`'s 46,284-row /
  210,111-count "absent from the founder grid" drop. **100%** of it is off-founder
  background at the nucleotide level (the twin of #130's codon-level filter), of
  which **97.8% of counts restore the founder base** -- a reversion the grid cannot
  represent by construction. Those two are strictly *nested*, not competing causes,
  so their ratio is decided by cascade order; and `unexplained` is unreachable by
  construction, so its being zero is a tautology rather than a completeness result.
  Both are stated as such in the README and the script docstring.
  Stable v8 -> v9 (-473 rows), with 100% of the change in the five
  clades #129 fixed. Criterion 3's disposition table is in the README; nothing
  adopted yet.
- **[#139](https://github.com/matsengrp/mat-pcp/issues/139)** (additive outputs,
  report-only): `chronumental_qc` now checks the **internal** node dates, not just
  tips. Five new `REPORT` rows in `mat/node_dates_qc.tsv` plus three new binned
  artifacts: `mat/node_dates_branch_dt.csv`,
  `mat/node_dates_branch_dt_summary.csv` (per-bin median / IQR / p95 for branch Δt
  binned by branch length in mutations, plus a pooled `all` row) and
  `mat/node_dates_internal_checks.csv`. They gate nothing — the existing
  `tip_residual` gate and its threshold are untouched. Internal dates are what
  `modules/windowing.py` uses to bucket every branch into a time window, and until
  now nothing checked them; `tip_residual` passing at `p95|res|=1.0d` over 17 M tips
  is near-circular, since tip collection dates are the priors chronumental is fit
  to. The five rows split into two kinds, which the report now labels: the checks
  comparing an inferred date to an *observed* one measure metadata consistency and
  downstream impact (and `internal_date_vs_min_descendant_observed` is *bounded* by
  the tip residuals, so it is an amplified view of their positive tail rather than
  independent evidence about internal placement), while
  `internal_dt_to_closest_descendant` compares two inferred dates and so tests the
  algorithm. On the v9 tree the latter reads median 8 d, p95 37 d, max 862 d, with
  4.45% of internal nodes dated *simultaneously* with their nearest descendant.
  Production distributions are committed under `analysis/139-node-dates/`, since
  #141 picks thresholds from them. New guard: `tests/test_node_date_qc.py`.
- **[#137](https://github.com/matsengrp/mat-pcp/issues/137) Task 1** (diagnostic only,
  no pipeline rule reads it yet): `workflow/modules/era.py` carries the explicit
  52-clade pre-Omicron/Omicron mapping and its year-prefix audit;
  `analysis/137-era-offsets/` records the 51 × 12 synonymous offset table. G→T
  separates completely by era (gap +0.393), so the era split is justified. Eleven of
  twelve types do *not* separate — see
  [#140](https://github.com/matsengrp/mat-pcp/issues/140).
- **[#137](https://github.com/matsengrp/mat-pcp/issues/137) Tasks 2 and 3 — the
  neutral model is now fitted per era.** This is the change the v10 bump is for:
  it moves `fitness/` and `aamut_fitness/` on any multi-era tree.

  **New outputs** (per tree, per era present): `glm/curated_counts_{era}.csv`,
  `glm/master_table_{era}.csv`, `rates_table_{era}.csv`, and
  `glm/era_fit_summary.csv`. The pooled `glm/master_table.csv`,
  `glm/curated_counts.csv` and `rates_table.csv` are **retained unchanged** — the
  pooled fit is the control arm of the per-era comparison, not legacy baggage.
  Three separate files rather than one with an `era` column: DASM2's
  `TabularRatesNeutralModel` reads rates in a row loop, so an unrecognized column
  would be applied last-row-wins with no error.

  **Changed outputs**: `fitness/expected_counts_by_clade.csv` and everything
  derived from it (`fitness/ntmut_fitness*`, `aamut_fitness/*`) now take each
  clade's `expected_count` and `tau_squared` from its **own era's** fit, dispatched
  on the clade label via `modules/era.py`. Upstream dispatches on the positional
  slice `clades[0:11]`, correct only while the counts file happens to arrive in
  Nextstrain clade order; mat-pcp does not.

  **Unchanged on a single-era tree, byte-for-byte.** `add_expected_count` is now
  `add_expected_count_by_era` with one era, so the pooled path *is* the degenerate
  per-era path. A full test-data run reproduced every v9 md5 —
  `curated_counts.csv`, `master_table.csv`, `rates_table.csv`,
  `expected_counts_by_clade.csv`, `ntmut_fitness_aggregated.csv`,
  `all_aamut_fitness.csv` — and `data/test_data/expected_summary.json` is
  unchanged. That makes the CI run a regression check on the split rather than a
  new path with no baseline.

  **Empty era → the rule is skipped, and the skip is recorded.** The GLM cannot
  fit an empty partition, and single-era trees are normal (the test config's three
  clades are all pre-Omicron; the BA.2/JN.1/XFG trees are single-era by
  construction). `eras_present` resolves the `get_clades` checkpoint and requests
  only non-empty eras, rather than emitting a header-only placeholder that would
  look like a fit. Because a missing file cannot distinguish "legitimately absent"
  from "dropped by a wiring mistake", `glm/era_fit_summary.csv` names every era
  with `fitted` true/false and its clade list.

  **Conserved sites are computed over all clades before the partition**, matching
  upstream. Computing conservation within era would give each era a different
  training site set and break comparability with the pooled fit.

  **`window_expected_counts` deliberately stays on the pooled table** (EPIC #138
  decision 7). The windowed path keys on `founder_id` with no clade to dispatch on,
  and a per-window date label is wrong exactly across the transition. `T_window`
  absorbs any constant rate factor, so only the split's relative structure leaks
  through. Documented at the call site; era dispatch there is a follow-up.

  **`OUTPUT_SCHEMA.md` now documents `glm/master_table.csv`**, which had shipped
  since v1 with no schema entry.

  New guards: `tests/test_era_rate_dispatch.py` (the *only* two-era coverage — no
  shipped config is two-era, so CI's pipeline run cannot exercise the dispatch; it
  execs the real `curate_counts.py` and `expected_counts_by_clade.py`, and is
  mutation-tested against four separate breaks of them) and
  `validate_test.py::validate_era_rate_tables`.

### v9

**Three of these fix outputs that were silently wrong in v8, so v9 is not an optional
upgrade for anyone consuming v8 fitness or count data.** All five clade founders affected by
[#129](https://github.com/matsengrp/mat-pcp/issues/129) and every clade affected by
[#130](https://github.com/matsengrp/mat-pcp/issues/130) produced plausible-looking output
with no error, and the two estimators were corrupted by different mechanisms, so no internal
cross-check disagreed.

**Changes**:

- **An unresolvable clade founder is now a hard failure, not the Wuhan reference
  ([#129](https://github.com/matsengrp/mat-pcp/issues/129)).**
  `clade_founder_fasta.py` builds each clade's founder by applying its defining mutations to
  the reference. When a clade resolved in none of its three sources it applied *zero*
  mutations and wrote the unmodified reference — exit 0, logged as ordinary output. Nothing
  downstream caught it because the wrong founder propagated consistently. It surfaced only
  when an outside consumer noticed implausible cross-clade correlations (24H/24I/25A/25B/25C
  in v8). Two guards now cover the two routes to that output: a missing source, and a
  resolved source yielding no effective mutations. Both raise. `allow_reference_identical_founders`
  is a new (normally empty) config key for clades whose founder legitimately equals the
  reference; the `reference_clade` is exempt automatically.
- **Every config now covers clades 24H–25C
  ([#129](https://github.com/matsengrp/mat-pcp/issues/129), absorbing
  [PR #124](https://github.com/matsengrp/mat-pcp/pull/124)).** `roemer_nextstrain_to_pango`
  gained entries for `24H`–`25C`, and the BA.2/JN.1/XFG tree configs landed. Each config
  carries its own copy of that map, which is *how* #129 happened: adding a clade to one
  config does not add it to the others.
- **Counts include only mutations off the clade founder's *codon*
  ([#130](https://github.com/matsengrp/mat-pcp/issues/130)).** matUtils reports each branch's
  mutations relative to its parent, so the same nucleotide substitution also appears on codons
  that had already mutated — a different amino-acid change sharing one nucleotide event.
  `build_count_table.py` joined observed counts onto the founder grid on
  `(clade, nt_mutation)` alone, dropping `codon_change` (the only column distinguishing the
  two), so off-founder observations were relabelled onto the founder codon and kept as extra
  rows for the same mutation: **6,415 duplicated keys / 13,146 rows in v8, every clade
  affected, concentrated in the highest-count mutations.** `delta_fitness_bayesian`
  inverse-variance-averaged the phantom row in while `delta_fitness_ratio` summed its expected
  count, so reported amino-acid uncertainty got *smaller*. The `from_founder_codon` filter and
  a one-row-per-mutation invariant are restored; a structural mismatch raises rather than
  reading as off-founder.
  **`actual_count` semantics therefore change for affected mutations.**
  **The v8 blast radius is wider than the duplicated keys.** `genome_composition` counts grid
  rows, so v8's 6,731 extra rows (4,581,890 − 4,575,159 = 13,146 − 6,415) inflated the
  denominator of every clade's `evol_time` normalization. Measured v8→v9 on the
  `2026-04-22` tree, per-clade `T` moves from **+5.91% (21J)** down to **−1.26% (21M)**, so
  **every expected count in an affected clade was scaled wrong, not just the 6,415 duplicated
  mutations.** For 21J S:A67V the fitted rate moved only +0.49% while `T` moved +5.91%,
  giving the +6.43% change in `expected_count` (105.629 → 112.416) — i.e. the normalization,
  not the rate table, is the dominant term. Treat v8 fitness values as unusable clade-wide
  rather than mutation-wise.
- **The light-switch boundary site is served the rate it was fitted with
  ([#125](https://github.com/matsengrp/mat-pcp/issues/125)).** `modules/glm.py` trains with
  `global_context = (nt_site > boundary)`, so `site == boundary` is fitted into the
  before-regime, but both label producers used `site < boundary` — and `not (site < b)` is
  `site >= b`, not `site > b`. The boundary site was fitted into one bucket and served the
  other's rate. The convention now has one definition,
  `modules/lightswitch.py::before_boundary` (`site <= boundary`), used by both the clade path
  and the windowed trajectory path. Affects one site per bounded mutation type (A→T at 21562:
  51 rows / 82 counts in v8). mat-pcp deliberately diverges from `SARS2-mut-fitness-v2` at
  site 21562, which carries the same inconsistency between its two codepaths.
- **PCP outputs are gzipped ([#134](https://github.com/matsengrp/mat-pcp/issues/134)).** The
  four PCP families — `{clade}_pcps`, `all_pcps`, `{clade}_pcps_dasm_ready`,
  `all_pcps_dasm_ready` — are now `.csv.gz`. **Every PCP path gained a `.csv.gz` suffix;
  contents and column schemas are unchanged.** `pandas.read_csv` and
  `dasm2.data.registry.load_dataframe` both handle it transparently, the latter by extension.
  Motivation: on `gisaid-and-public_2026-04-22_v8`, `pcps/` was 504 GB apparent (470 GiB), 93% of
  the whole 542 GB output tree; measured gzip level 9 gives ~125× on ORF1a and ~110× on S. On the
  v9 run `pcps/` is **8.3 GB apparent** — across *six* genes where v8 had two, so the ratio
  understates the per-file gain. `mtime=0` is pinned so re-runs are byte-identical, which matters because
  `data-central` manifests pin `md5`/`xxh3` per file.
  `{clade}_filtered_branches.csv` and `filtered_branch_ids.csv` stay plain — **note that this is
  what dominates `pcps/` for a short gene**: the gzipped PCP data for E is 7 MB, while its
  uncompressed rejected-branch ID lists are 592 MB, 98.8% of `pcps/E/`. Because
  `pcp_rows + reject_rows` is the same branch universe for every gene (8,408,804 on the
  `2026-04-22` tree), those lists grow as the gene shrinks, and across six genes they come to
  ~3.0 GB that no known consumer reads. Candidate for a follow-up.
- **ORF1b PCPs, and a validation that was passing vacuously
  ([#133](https://github.com/matsengrp/mat-pcp/issues/133)).** New optional config
  `pcp_gene_cds_blocks` gives explicit CDS blocks for PCP genes the reference GTF does not
  carry, adding `ORF1b` (nsp12–nsp16) as `[[13442, 13468], [13468, 21552]]` — 8112 nt / 2704
  codons, spanning the −1 ribosomal frameshift rather than starting after it, since nsp12's
  first 9 residues are translated in ORF1a's frame. **New additive outputs:** `pcps/ORF1b/`,
  `clade_founders/ORF1b/`, `ORF1b_codon_sites_to_mask.txt`, `validation/ORF1b/`. Fitness
  outputs are untouched — the override is deliberately not fed to `edit_ref_gtf` /
  `ref_coding_sites`.
  Separately, `validate_pcp_vs_aamut.py` filtered `aamut_fitness` on `gene == {gene}`, but
  `aamutfit.get_coding` drops ORF1a, so **through v8 the ORF1a validation compared against
  zero rows and reported no discrepancies because it had nothing to compare.** New
  `pcp_gene_to_fitness_gene` names the fitness gene and codon offset; the correspondence is
  derived from genomic positions (so ORF1a's four post-frameshift codons, 4402–4405, are
  excluded rather than mis-mapped onto ORF1b's frame) and an empty fitness slice is now fatal.
  **`validation/{gene}/pcp_vs_counts_report.txt` contents change**: the report names the
  fitness gene compared against, and for remapped genes the codon offset and corresponding-codon
  count; it also prints the compared row counts on both sides, and reports `VACUOUS` rather
  than `SUCCESS` when zero discrepancies coincide with zero matches.
- **The production config extracts every non-accessory protein.**
  `pcp_genes` for the `2026-04-22` tree is `[S, ORF1a, ORF1b, M, N, E]`: the four structural
  proteins plus the two replicase polyproteins. The accessory ORFs (3a, 6, 7a, 7b, 8, 9b, 10)
  are deliberately out of scope. `M`, `N` and `E` are single-block, codon-aligned GTF features
  (666 / 1257 / 225 nt), so only `ORF1b` needs `pcp_gene_cds_blocks`, and none of the three
  needs a `pcp_gene_to_fitness_gene` entry or a `gene_overlaps` entry.
  **Additive only** — each new protein adds `pcps/{gene}/`, `clade_founders/{gene}/`,
  `{gene}_codon_sites_to_mask.txt` and `validation/{gene}/`, reading no existing schema and
  changing no existing file.
- Guarded the GLM's synonymous-only training set and its equivalence to
  `SARS2-mut-fitness-v2`'s reference rate table
  ([#127](https://github.com/matsengrp/mat-pcp/issues/127)). Tests and assertions only; no
  output change. The neutral-rate restriction lives in `modules/load.py`, not in curation, so
  `glm/curated_counts.csv` deliberately holds every mutation class.
- `validate_test.py` no longer silently validates the previous version's outputs when the
  current `VERSION` directory does not yet exist
  ([#88](https://github.com/matsengrp/mat-pcp/issues/88)). It warns loudly and always prints
  which directory it validated. This triggers exactly at a version bump, which is when it
  matters.

**Not in v9**: `window_expected_counts`'s optimization
([#123](https://github.com/matsengrp/mat-pcp/issues/123)) shipped inside the v8 tag and its
entry stays under v8; v9 carries only its deferred cleanups (a helper extraction and a rename,
with the trajectory output bit-identical).

**Corrections to the released `### v8` entry for
[#123](https://github.com/matsengrp/mat-pcp/issues/123).** Recorded here rather than by
editing a tagged version's section, which stays as published:

- It says the rule was cut "from ~20 h to tens of minutes on the 2026-04-22 tree." The
  measured figure is **1:32:14** (5,534.6 s, 99.4% mean CPU, 9.5 GB max RSS, 1,495,938
  founder-windows). The ~20 h was a *projection*, never a measured baseline, so the speedup is
  ~13× against a projection.
- It calls the output "bit-for-bit identical to the old output" while citing a ~1e-16 max
  difference, which cannot both be true. Delta accumulation reorders floating-point sums, so
  the correct claim is *numerically identical to float precision* (`assert_frame_equal` at
  `rtol=1e-6`, `atol=1e-9`). v9's own cleanup of that code **is** bit-identical, having moved
  statements without reordering arithmetic — hence the care to distinguish the two.
- It names the fast path `ExpectedCounts._founder_rec`; v9 renames it to
  `_recompute_founder_touched_rows`.

### v8

**Always run metadata QC; remove `skip_qc_filtering` (issue
[#121](https://github.com/matsengrp/mat-pcp/issues/121)).** The `skip_qc_filtering`
option — a development convenience that made `filter_metadata` a pass-through to match
legacy SARS2-mut-fitness behavior — is removed. Metadata QC now always runs, so every
tree is filtered by date cutoff (`min_leaf_date` / `max_leaf_date`), date resolution
(MISSING/MONTH/YEAR dropped), host, and genome length before tree filtering. This is a
breaking change: production configs previously ran with QC skipped, so the set of
sequences entering the tree — and therefore all downstream counts, fitness, and windowed
outputs — changes.

**Changes**:

- Removed the `skip_qc_filtering` config key and the corresponding branch in
  `workflow/scripts/filter_metadata.py` / the `filter_metadata` rule params. Leftover
  `skip_qc_filtering` keys in any config are now silently ignored (unknown global keys are
  not validated).
- `max_leaf_date` (per-tree) now actually takes effect; it was a no-op whenever
  `skip_qc_filtering: true`. `subset_frac` likewise now applies on every run.
- Fixes the `chronumental_qc` crash on production configs: the QC path emits the
  `date_resolution_str` column that `chronumental_qc` requires, which the skip path never
  created (`ValueError: Usecols do not match columns` on the missing column).
- Removed the redundant `pcp_max_nt_mutations` / `pcp_max_reversions_to_ref` /
  `pcp_max_reversions_to_clade_founder` config keys. PCP extraction now reuses the shared
  Mutation-Counting keys (`max_nt_mutations` / `max_reversions_to_ref` /
  `max_reversions_to_clade_founder`), so PCP extraction and clade/window mutation counting
  filter branches with the same thresholds. (Config values were already identical, so this
  is a no-op on the shipped configs.)
- Fixed a crash in `window_expected_counts` (`modules/expected_counts.py`) on founders
  whose touched sites are all noncoding: `_touched_sites` now intersects against the coding
  keep-sites, so such a founder short-circuits to the reference table instead of building an
  empty frame whose codon/merge-key columns come back `float64` and raise
  `AttributeError: Can only use .str accessor with string values!`. Behavior-preserving on
  founders that touch any coding site (noncoding rows were always dropped downstream); it
  only surfaced on full-scale production trees, not the test data.
- Performance: `window_expected_counts` now scales to full production trees. The driver
  previously rebuilt and re-reduced the full ~90k-row genome-wide rate table for **every**
  founder-window (~1.5M on a full tree → ~20 h). It now (a) accumulates each window's
  per-ID rate as a *delta* on a once-computed reference base (`N·base − touched-site
  reference rows + founder recomputed rows`), and (b) recomputes each founder's touched
  codons via O(#touched-sites) dict lookups (`ExpectedCounts._founder_rec`) instead of
  per-founder pandas. On the test data this is bit-for-bit identical to the old output
  (max abs diff ~1e-16 in `expected_count` / `delta_fitness_ratio`), and the per-founder
  rate-table build drops ~50× (≈19 ms → ≈0.38 ms), cutting the rule from ~20 h to tens of
  minutes on the 2026-04-22 tree. Output schema is unchanged. (#123)

### v7

**Time-resolved fitness (EPIC [#115](https://github.com/matsengrp/mat-pcp/issues/115)).**
The coordinated version bump for the three phases below. Each phase was purely
additive (new output files, reading no existing schema and read by no current
downstream consumer) and shipped no individual bump per maintainer decision; this
is the single bump that lands the whole EPIC. The new outputs are `mat/node_dates*`
+ `mat/chronumental_timetree.nwk` (Phase 1), `windows/subtree_counts.csv` +
`windows/founder_muts.csv` (Phase 2), and `windows/fitness_trajectory.csv`
(Phase 3). Everything that existed at v6 is byte-identical apart from the version
dir name.

**chronumental node dating** — Phase 1 of EPIC
[#115](https://github.com/matsengrp/mat-pcp/issues/115) (issue
[#116](https://github.com/matsengrp/mat-pcp/issues/116)). Adds time estimates for
every node of the filtered tree; nothing existing changes.

**Changes**:

- New per-tree outputs under `mat/`: `node_dates.tsv` (chronumental-inferred
  date for every tip and internal node), `chronumental_timetree.nwk` (the dated
  time-scaled tree), plus the always-on QC artifacts `node_dates_qc.tsv` and
  `node_dates_residuals.csv`.
- New rules `export_newick`, `chronumental`, `chronumental_qc` and a new conda
  env `workflow/envs/chronumental.yml`.
- New config keys `chronumental_kwargs` and
  `chronumental_max_median_abs_tip_residual_days`.

**sliding-window subtree counts** — Phase 2 of EPIC
[#115](https://github.com/matsengrp/mat-pcp/issues/115) (issue
[#117](https://github.com/matsengrp/mat-pcp/issues/117)). Buckets observed branch
mutations into overlapping time windows over the full dated tree and emits, per
window, each subtree founder plus per-mutation actual counts. No expected counts
or `delta_fitness_ratio` yet (Phase 3).

**Changes**:

- New per-tree outputs under `windows/`: `subtree_counts.csv` (per-window,
  per-mutation actual counts — coding only, with the same multi-gene `;`-collapse
  as `aggregated.csv`) and `founder_muts.csv` (per-window subtree founders +
  reconstructed haplotypes).
- New module `workflow/modules/windowing.py` (`WindowedMAT` + pure helpers) and
  thin wrapper `workflow/scripts/window_subtree_counts.py`; new rule
  `window_subtree_counts` (bte env). Windows are anchored at the end date and
  tiled backwards, so the most recent window is always the full `window_size`.
- Branch QC is identical to the clade path (`count_mutations.py`): it reuses the
  existing `max_nt_mutations` / `max_reversions_to_ref` /
  `max_reversions_to_clade_founder` keys and the unconditional
  drop-branches-with->1-nt-mutation-per-codon filter.
- New config keys `window_size`, `window_step`, `window_start_time`,
  `window_end_time`.
- New correctness harness: `workflow/scripts/validate_windowing.py` (pure +
  output-CSV checks + test-data count regression sentinels, base env) and the
  CI-only `validate_windowing` rule
  (`workflow/scripts/validate_windowing_tree.py`, bte env). The tree-level rule
  is **not** in `results_files`.

**windowed expected counts + `delta_fitness_ratio`** — Phase 3 of EPIC
[#115](https://github.com/matsengrp/mat-pcp/issues/115) (issue
[#118](https://github.com/matsengrp/mat-pcp/issues/118)). Turns the Phase-2
per-window founders + actual counts into a mutation × time-window fitness
trajectory: for each window's subtree founder it enumerates all possible coding
mutations from the founder sequence and looks up mat-pcp's GLM neutral rate for
each mutation's founder-sequence context. Expected counts use mat-pcp's **own
clade-path `evol_time` normalization** (`rates.py`) applied **per window** — the
same neutral-model application as the clade-based `aamut_fitness`, so the two are
directly comparable — rather than s2trajectory's `rate × subtree_mut_count`. Then
`delta_fitness_ratio = log((actual + p) / (expected + p))` per mutation per
window (matching `aamutfit.ratio_fitness`).

**Changes**:

- New per-tree output `windows/fitness_trajectory.csv` (per `(window_start,
  amino-acid ID)`: actual count, expected count, `delta_fitness_ratio`). Coding
  only; ORF1a dropped in favor of ORF1ab (aamutfit convention).
- New module `workflow/modules/expected_counts.py` (a pure-`pandas`/`numpy`
  founder-context enumeration ported from s2trajectory's `PossibleMutations` — no
  `bte`) and thin wrapper `workflow/scripts/window_expected_counts.py`; new rule
  `window_expected_counts` (default env, after the GLM stage).
- Expected counts come **only** from the GLM (via `glm/master_table.csv`); there
  is no synonymous-average fallback. Per window,
  `T = (observed synonymous count) / (rate summed over all possible synonymous
  mutations)` and `expected(ID) = T × Σ_founders rate(context)`, so total expected
  synonymous equals total observed synonymous **by construction** (the calibration
  that makes synonymous `delta_fitness_ratio` center at 0). Because `T` divides out
  the rate's absolute scale, mat-pcp's `rate` is used as-is (no `n_sites`/fraction
  renormalization).
- New shared helper `masking.global_masked_sites` — the single definition of the
  clade-independent global site mask (config `sites_to_exclude` ∪ ProblematicSites
  VCF ∪ outside `site_include_range`), reused as the windowed path's "bad sites".
- **Founder→reference reversions are masked** on the windowed path, mirroring the
  clade path's `to_nt == ref_nt` exclusion (`build_count_table`): a possible
  mutation whose destination is the reference base (arising only at
  founder-mutated sites) is dropped from both the expected enumeration and the
  actual counts, so these artifact-prone reversions are treated identically to
  the clade-based path and windowed fitness stays comparable to `aamut_fitness`.
- New config key `window_min_subtree_size` (default 0 — keep all subtrees).
- `validate_windowing.py` gains a per-window synonymous-calibration proof
  (`sum(actual_syn) == sum(expected_syn)` per window, exact by construction), a
  synonymous-centering sanity check, a formula check, and test-data regression
  sentinels for the trajectory.

### v6

**Multi-protein pipeline** — generalizes PCP extraction, founder slicing, DASM
codon masking, DASM-ready filtering, and PCP-vs-counts validation from a single
hardcoded gene (Spike) to a config-driven list of proteins. Tracks EPIC
[#84](https://github.com/matsengrp/mat-pcp/issues/84).

**Changes**:

- **`pcp_genes` list replaces the scalar `pcp_gene_region` + `masking_gene`
  config keys.** A single Snakemake invocation fans PCP extraction, gene-sliced
  founders, codon masks, DASM-ready filtering, and validation over every protein
  in `pcp_genes` (must be non-empty). Production `config/config.yaml`
  ships `pcp_genes: [S]` to keep v5->v6 Spike outputs byte-identical; the
  test configs exercise the multi-protein path with `[S, ORF1ab, E]`.
  Per-protein coordinates are derived from the reference GTF
  (`cds_blocks_for_gene`) rather than a hardcoded region.

- **Per-gene output layout.** Outputs that were previously Spike-only now live
  under a per-gene subdirectory or filename (gene symbol verbatim):
  - `pcps/{gene}/{clade}_pcps.csv`, `pcps/{gene}/all_pcps.csv`, and the
    `pcps/{gene}/*_pcps_dasm_ready.csv` / `*_dasm_filter_report.txt` /
    `*_dasm_filter_stats.json` / `*_filtered_branches.csv` /
    `filtered_branch_ids.csv` / `pcp_curation_report.txt` siblings.
  - `clade_founders/{gene}/{clade}.fa` (was `clade_founders/spike/{clade}.fa`;
    the `GENE_FOUNDER_DIRNAMES` `S`->`spike` mapping is retired).
  - `{gene}_codon_sites_to_mask.txt` (was `spike_codon_sites_to_mask.txt`).
  - `validation/{gene}/pcp_vs_counts_report.txt` (+ `pcp_aa_counts.csv`,
    `pcp_vs_counts_discrepancies.csv`), one set per protein.

- **ORF1ab is handled as one frameshift-reconstructed CDS**, not split into
  nsps: its two GTF CDS blocks share nt 13468, giving a single in-frame
  21288 nt = 7096 codon founder slice. Gene-sliced founders are now emitted
  natively by the pipeline, superseding the post-hoc `slice_spike_founders.sh`
  step ([#97](https://github.com/matsengrp/mat-pcp/issues/97)).

- **Delta-fitness columns renamed in the amino-acid fitness outputs**
  ([#89](https://github.com/matsengrp/mat-pcp/issues/89)): `naive_delta_fitness`
  -> **`delta_fitness_ratio`** (the primary per-mutation signal) and
  `delta_fitness` -> **`delta_fitness_bayesian`** (inverse-variance-weighted
  estimate). Pure rename (values unchanged), applied consistently across the
  per-clade `{clade}_aamut_fitness.csv` files and the aggregate
  `all_aamut_fitness.csv`.

- **Consolidated production config**
  ([#113](https://github.com/matsengrp/mat-pcp/issues/113)): the four per-tree
  production configs are merged into a single four-tree `config/config.yaml`.
  `min_clade_size` now defaults to `0` for every tree; the `public_2022-06-01`
  tree was previously `10000`, which biased its GLM rates
  ([#81](https://github.com/matsengrp/mat-pcp/issues/81)) — its v6 rate outputs
  therefore differ from v5. Removed the `masking_gene` and `clade_synonyms`
  config keys and the soft `min_clade_size` Snakefile guardrail.

- **`get_problematic_sites` uses exact gene-membership matching**
  ([#114](https://github.com/matsengrp/mat-pcp/issues/114)): compound `gene`
  cells (e.g. `S;ORF3a`) are split on `;` and matched exactly, so a gene symbol
  can no longer bleed into a longer one (e.g. `ORF1a` into `ORF1ab`) once fanned
  over `pcp_genes`. Latent-correctness fix; no shipped config had colliding
  symbols, so the S mask is byte-identical (17 sites).

- **Internal cleanups** (no output-schema impact): consolidated the by-path
  `load_workflow_module` helper into a single `workflow/modules/workflow_loader.py`
  ([#111](https://github.com/matsengrp/mat-pcp/issues/111)); removed the orphan
  `validate_pcp_vs_counts.py` script and a dead `ref_fasta` rule input
  ([#94](https://github.com/matsengrp/mat-pcp/issues/94)); `validate_test.py`'s
  default output dir is VERSION-aware
  ([#88](https://github.com/matsengrp/mat-pcp/issues/88)).

- **Spike outputs are byte-identical to v5** for every Spike-specific artifact
  (PCPs, gene-sliced founders, codon mask, DASM-ready PCPs) apart from the delta
  column renames above and the version dir name. Regression anchors held: 19A
  Spike founder md5 `b948f2a1f20edbce64cfff1dc540c119`, S DASM-ready aggregate
  md5 `5e538bd088e676b485a11a04745221e9`, 17-site S codon mask.

### v5

**Run multiple trees from one config** — tracks issue
[#104](https://github.com/matsengrp/mat-pcp/issues/104).

**Changes**:

- **New `trees:` config schema**: the pipeline now processes a mapping of named
  trees in a single Snakemake invocation. Shared parameters (reference genome,
  GLM, genes, masking, thresholds, fitness, clade settings, and all
  `qc_filter_options`) stay at the top level; a new top-level `trees:` mapping is
  keyed by a short tree **label**, and each entry supplies that tree's `mat` and
  `metadata` (both required). `max_leaf_date` is the only per-tree-overridable
  key; it is optional and defaults to `None` (no upper date cutoff). When a
  global `qc_filter_options.max_leaf_date` is set, a tree without its own value
  inherits it.

- **`output_dir` removed; derived automatically**: output paths are now
  `{output_root}/{label}_{version}` (e.g. `results/public_2022-06-01_v5`), where
  `output_root` is an optional global key defaulting to `results`. The scalar
  `output_dir`, `mat`, and `metadata` top-level keys no longer exist.

- **Parameter renames** (parallel naming for the two leaf-date bounds):
  `qc_filter_options.datetime_cutoff` → `max_leaf_date` and
  `qc_filter_options.min_date` → `min_leaf_date`.

- **Site masking now applied to the fitness outputs**
  ([#106](https://github.com/matsengrp/mat-pcp/issues/106)): masked mutations
  (`exclude == True` in the count table — the union of UShER/ProblematicSites-VCF
  masks, config `sites_to_exclude`, sites outside `site_include_range`, and
  founder→reference reversions) are now dropped in `ntmut_counts_by_clade.py`
  before nucleotide and amino-acid fitness are computed. Previously the fitness
  branch flagged but never removed these rows, so `ntmut_fitness_aggregated.csv`
  and `all_aamut_fitness.csv` included artifactual counts from masked sites; the
  masking had only ever been applied to the GLM training data (`curate_counts`).
  Rows for masked mutations no longer appear in the fitness outputs. The
  filtering is per `(clade, mutation)`, so the `"all"` cross-clade aggregate
  still counts a mutation from clades where it is not masked.

- **`"all"` cross-clade nucleotide aggregation now pools by mutation identity.**
  `ntmut_counts_by_clade` previously grouped the `"all"` cluster by *every*
  non-count column, including clade-founder-derived annotations (`motif`,
  `clade_founder_codon`/`aa`, `mutant_codon`/`aa`, `aa_mutation`, `synonymous`,
  `four_fold_degenerate`, `mut_class`) that can differ between clades for the
  same nucleotide mutation. That silently split a mutation into multiple `"all"`
  rows (one per context) and fragmented its pooled counts. The `"all"` cluster
  now keys strictly on `(nt_site, nt_mutation)`, summing counts across clades
  into one row per mutation; the differing annotation columns keep a
  representative (first contributing clade's) value. Per-clade rows are
  unchanged. In the test data this collapses 36 fragmented mutations (all
  zero-count) in `ntmut_fitness_aggregated.csv`.

- **`exclude` / `masked_in_usher` columns removed from the fitness outputs.**
  After masking is applied, every surviving row has `exclude == False`, so these
  now-constant flags are dropped in `ntmut_counts_by_clade` rather than carried
  as uninformative columns into `fitness/ntmut_counts/*`, `fitness/ntmut_fitness/*`,
  and `fitness/ntmut_fitness_aggregated.csv`. (They remain in `counts_all.csv`.)

- **`tau_squared` removed from the amino-acid fitness outputs**
  (`aamut_fitness/{clade}_aamut_fitness.csv`, `aamut_fitness/all_aamut_fitness.csv`).
  `tau_squared` is a nucleotide-level log-scale variance of the neutral expected
  count, consumed only by `probfit` when estimating nucleotide fitness. It never
  fed the amino-acid `delta_fitness` (an inverse-variance weighted average of the
  nucleotide estimates) or `naive_delta_fitness` (from summed counts); it was
  merely summed over the constituent nucleotide mutations and carried as an
  unused column. It remains in the nucleotide outputs
  (`fitness/ntmut_fitness_aggregated.csv`), where it is used.

- **Per-tree output layout is byte-identical to v4 for everything except the
  fitness outputs**, apart from the version dir name: a single-tree run writes
  the same files under `{output_root}/{label}_v5/...` that a v4 run wrote under
  `{output_dir}_v4/...`, except that the fitness files
  (`fitness/ntmut_counts/*`, `fitness/ntmut_fitness/*`,
  `fitness/ntmut_fitness_aggregated.csv`, `aamut_fitness/*`) now exclude masked
  mutations, drop the `exclude`/`masked_in_usher` columns, and pool the `"all"`
  cluster by nucleotide identity (see above).

- **Multi-tree CI coverage** (test-infra, no schema impact):
  `config/config_test_data_multitree.yaml` and a step in the Test Pipeline job
  build two trees from one config and assert their `get_clades` checkpoints
  resolve independently — guarding against a regression where a per-tree
  `max_leaf_date` override is ignored.

### v4

**Overhaul UShER masking, mask all founder→reference reversions, and make the codon mask
clade-agnostic** — tracks issues [#99](https://github.com/matsengrp/mat-pcp/issues/99) /
[#100](https://github.com/matsengrp/mat-pcp/pull/100) and
[#103](https://github.com/matsengrp/mat-pcp/issues/103).

**Changes**:

- **New UShER mask source**: `data/usher_masked_sites.yaml` is now the generated,
  Nextstrain-clade-keyed file produced by the standalone
  [`s2-clade-mask`](https://github.com/matsengrp/s2-clade-mask) repository (from the UCSC
  branch-specific mask), replacing the hand-maintained file. Each block carries whole-site
  `sites` masks and an optional per-clade `mutations` list of directional reversions;
  `masking.compute_exclusions` consumes both (site masks and mutation masks set
  `exclude` + `masked_in_usher`).

- **Mask all founder→reference reversions**: any count-grid mutation whose destination base
  equals the reference base at that site (`to_nt == reference_nt`) — i.e. a clade-defining
  base reverting to the reference — is now excluded (`exclude = True`, but **not**
  `masked_in_usher`). `build_count_table` gains the reference FASTA as an input to supply the
  per-site reference base. This is unconditional (no config toggle). The GLM is unaffected
  (these sites are clade-defining, hence non-conserved, and were never in GLM training).

- **Clade-agnostic codon mask**: `get_problematic_sites` now emits a codon site in
  `spike_codon_sites_to_mask.txt` only if it is excluded **across all clades** (every row at
  the `nt_site` has `exclude == True`). This keeps clade-independent masks
  (`site_include_range`, `sites_to_exclude`, ProblematicSites VCF) and drops clade-specific
  ones (UShER per-clade masks and founder→reference reversions), which should not
  clade-specifically mask the target gene.

- **Config consolidation**: `additional_sites_to_ignore` is removed; its sites are merged into
  `sites_to_exclude` (de-duplicated), so all globally-excluded sites follow one downstream
  path (`exclude = True`). Original upstream comments from `jbloomlab/SARS2-mut-fitness` are
  restored on `sites_to_exclude`. The merged sites now show `exclude = True` in
  `counts_all.csv` (previously absent from that flag). GLM training set and the codon mask are
  otherwise unchanged.

### v3

**Unify the count table, make the GLM the single neutral expectation, and simplify masking**
— tracks issue [#101](https://github.com/matsengrp/mat-pcp/issues/101).

**Changes**:

- **Single unified count table** (`build_count_table`, `workflow/scripts/build_count_table.py`):
  - New `counts_all.csv` replaces `expected_vs_actual_mut_counts.csv`. It enumerates the full
    grid of all possible mutations per clade (supplying the zero-`actual_count` rows the GLM
    trains on), joins the aggregated actual counts, and computes `exclude` / `masked_in_usher`
    **once**.
  - Removed rules/scripts: `synonymous_mut_rates`, `expected_mut_counts`,
    `merge_expected_and_actual_counts`, `aggregate_mutations_to_exclude`. Removed intermediates:
    `synonymous_mut_rates/rates_by_clade.csv`, `expected_mut_counts/expected_counts.csv`,
    `mutations_to_exclude.csv`, `expected_vs_actual_mut_counts.csv`.

- **Masking computed once** (`workflow/modules/masking.py`):
  - `count_mutations.py` no longer computes masking; `mutation_counts/{clade}.csv` and
    `mutation_counts/aggregated.csv` **lose the `exclude` column** (raw counts only).
  - `exclude` / `masked_in_usher` are computed in `build_count_table` via
    `masking.compute_exclusions`, from `sites_to_exclude`, the ProblematicSites VCF, the UShER
    yaml `sites`, and `site_include_range`.
  - The `exclude_ref_to_founder_muts` config key is removed. The count grid enumerates only
    mutations *away from the clade founder* (`nt_mutation` = founder_nt + site + to_nt), so
    clade-defining ref→founder mutations (`ref_nt` + site + founder_nt) can never appear in it
    and need no explicit exclusion — including in the GLM training set.
  - The now-unused `clade_founders/{clade}_ref_to_founder_muts.csv` output is removed;
    `clade_founder_fasta` still applies those mutations in-memory to build the founder FASTA.

- **The GLM is the single neutral-expectation estimator**:
  - The synonymous 4-fold `expected_count` is gone. The GLM output column `predicted_count` is
    **renamed `expected_count`** everywhere, and is used as the neutral baseline for **both** the
    pseudocount (`naive_delta_fitness`) and the Bayesian (`delta_fitness`) estimators.
  - Fitness outputs (`fitness/*`, `aamut_fitness/*`) carry `expected_count` in place of
    `predicted_count`; the separate synonymous `expected_count` column no longer exists.
  - The `predicted_counts_by_clade` rule and its output `fitness/predicted_counts_by_clade.csv`
    are renamed to `expected_counts_by_clade` / `fitness/expected_counts_by_clade.csv`.
  - The `synonymous_spectra_min_counts` config key is removed.

- **Behavior:** `naive_delta_fitness` now compares actual counts against the GLM expectation
  (previously the synonymous-rate expectation); `delta_fitness` shifts slightly because
  ref→founder mutations are now excluded from GLM training.

### v2

**Bundled v2 cut** — tracks issues [#75](https://github.com/matsengrp/mat-pcp/issues/75), [#76](https://github.com/matsengrp/mat-pcp/issues/76), and [#80](https://github.com/matsengrp/mat-pcp/issues/80). [#81](https://github.com/matsengrp/mat-pcp/issues/81) ships the first three production runs against this version.

**Changes**:

- **Fused PCP extraction and curation** ([#75](https://github.com/matsengrp/mat-pcp/issues/75)):
  - The `curate_pcps_by_clade` rule, `workflow/scripts/curate_pcps_by_clade.py`, and `workflow/modules/pcp_validation.py` are removed.
  - `extract_pcps_by_clade` now writes the final curated `pcps/{clade}_pcps.csv` directly (no `mat/clades/{clade}_pcps_raw.csv` intermediate) and emits `pcps/{clade}_filtered_branches.csv` alongside it.
  - The identical-parent/child filter is applied inside `pcp_from_tree.py` after the gene-region slice, replacing the separate curation step.
  - Output schema is unchanged: `pcps/{clade}_pcps.csv`, `pcps/all_pcps.csv`, `pcps/{clade}_filtered_branches.csv`, `pcps/filtered_branch_ids.csv`, and `pcps/pcp_curation_report.txt` all keep their v1 columns and content.
  - The unit-test file `tests/test_pcp_validation.py` is removed along with the module it covered.

- **`min_clade_size` guardrail** ([#75](https://github.com/matsengrp/mat-pcp/issues/75)):
  - The Snakefile prints a `WARNING` to stderr at config-load time if any config matching `config-public-*.yaml` sets `min_clade_size > 0`. v1 production configs shipped with `min_clade_size: 10000` and biased the GLM rate estimation; the guardrail makes a recurrence of that mistake noisy.

- **DASM-ready PCP outputs** ([#80](https://github.com/matsengrp/mat-pcp/issues/80)):
  - New `pcps/{clade}_pcps_dasm_ready.csv` and `pcps/all_pcps_dasm_ready.csv` outputs land alongside the existing `*_pcps.csv` files. These absorb the post-processing that `data-central/scripts/filter_viral_pcps.sh` does today (invalid-PCP filtering, masked-only-mutation filtering, 90/10 train/val split).
  - Schema: all columns from `*_pcps.csv` are preserved verbatim; one new column `in_train` (boolean) is appended. `True` means the row is in the train split, `False` means val.
  - Seed convention: per-clade `seed=1729`, aggregate `seed=42` (matches the guardrail in `filter_viral_pcps.sh`).
  - Byte-equivalence to `dasm2 preprocess` is asserted on the test pipeline: the aggregate has md5 `5e538bd088e676b485a11a04745221e9` (sentinel in `validate_test.py`).
  - The filter is a NumPy-only reimplementation of `dasm2.preprocess_command.preprocess`, vendored into `workflow/scripts/curate_pcps_for_dasm.py` so the new rule stays in `envs/default.yml` (no torch/dasm2 dep).
  - Companion files emitted alongside each output: `{clade}_dasm_filter_report.txt` (human-readable per-filter drop counts) and `{clade}_dasm_filter_stats.json` (machine-readable).
  - Once v2 ships, these outputs make `data-central/scripts/filter_viral_pcps.sh` redundant.

- **Gene-sliced clade founder FASTAs** ([#76](https://github.com/matsengrp/mat-pcp/issues/76)):
  - `rule clade_founder_fasta` now also emits a gene-sliced founder FASTA at `clade_founders/{gene_dir}/{clade}.fa` whenever `pcp_gene_region` is configured. For the canonical Spike slice this is `clade_founders/spike/{clade}.fa` (3819 nt, positions 21563-25381, 1-based inclusive, excludes the trailing stop codon).
  - The slice uses the same `seq[start-1:end]` convention as PCP extraction, so the founder slice byte-aligns with the parent/child sequences in `pcps/{clade}_pcps.csv`.
  - Cross-version integrity sentinel: the 19A spike slice has md5 `b948f2a1f20edbce64cfff1dc540c119`; this is asserted in `validate_test.py`.
  - The `pcp_gene_region` block in all production configs and the slicing helper in `workflow/scripts/pcp_from_tree.py` are now documented as 1-based inclusive on both ends.
  - Once v2 ships, this replaces the post-hoc `data-central/scripts/slice_spike_founders.sh` step.

### v1

**Initial release** - Pipeline combining mat-pcp, SARS2-mut-fitness, and SARS2-mut-fitness-v2

**Output Schema**: See [OUTPUT_SCHEMA.md](OUTPUT_SCHEMA.md) for complete schema documentation.

**Key Features**:
- Parent-child pair (PCP) extraction from mutation-annotated trees
- Expected vs actual mutation count computation
- Neutral mutation rate estimation via GLM
- Nucleotide and amino acid fitness estimation
- Per-clade and aggregated outputs

**Main Output Files**:
- `pcps/all_pcps.csv` - Curated parent-child pairs across all clades
- `aamut_fitness/all_aamut_fitness.csv` - Amino acid fitness estimates
- `fitness/ntmut_fitness_aggregated.csv` - Nucleotide fitness estimates
- `rates_table.csv` - GLM-estimated neutral mutation rates
- `validation/pcp_vs_counts_report.txt` - Internal validation report

**Configuration Parameters**: Pipeline behavior is controlled by configuration files (see `config/config.yaml` for full parameter documentation).
