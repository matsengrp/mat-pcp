# Output Schema Reference

This document describes the column schemas for the primary consumer-facing output files produced by the mat-pcp pipeline. These schemas are fixed and do not vary based on configuration.

For information on running the pipeline, see [README.md](README.md).

## Whole-Unit Trees (v14+)

### `mat/whole/{cut_dir}tree.pb`, `clades.tsv`, `samples.txt`

One subtree per unit holding every clade at once, beside the per-clade subtrees rather than replacing them — the counting chain still reads `mat/clades/{cut_dir}{clade}_tree.pb`.

| file | contents |
|---|---|
| `samples.txt` | the union of that unit's `mat/clades/{cut_dir}{clade}_samples.txt` lists, sorted and deduplicated. On the public tree the full-tree union is 8,368,919 samples against 8,371,155 in `mat/filtered_metadata.tsv.gz`, short by the 2,236 leaves of the excluded clades `21A` and `25I`. |
| `tree.pb` | `matUtils extract -s samples.txt` from the same filtered tree `mat_clade_subset` reads |
| `clades.tsv` | `matUtils extract -C` on **that** `tree.pb`: `clade<TAB>root_id<TAB>from_tree_root`, in that tree's own node namespace |

A cutoff at or past the tree's last leaf reproduces the full tree's three files byte-for-byte, by construction rather than by two rule bodies agreeing.

**Three things about `clades.tsv` a consumer has to handle.** It lists pango lineages as well as Nextstrain clades, so match `^[0-9]{2}[A-Z]` and ignore the rest. A Nextstrain clade is spelled inconsistently between extractions — `21J (Delta)` in one table, `21J` in another — so match the code and drop what follows it. And it is a superset of the roster, since `matUtils` annotates every clade the tree carries including those `clades_to_exclude` and `max_clades` left out: 58 against a 56-clade roster on the public tree.

**Node names do not survive a re-extraction**, so anything keyed on them must read this exact `tree.pb`. `matUtils extract -s -t` and `matUtils extract -s -o` disagree on node names for one sample list; at `upto_2023-01-01` they write Newicks of 433,780,653 and 434,018,257 bytes. For the same reason `-C` is a second call against the written `.pb`: `-C` ignores `-s` and would otherwise report the *input* tree's annotations, in the input tree's namespace.

## Parent-Child Pairs (PCPs)

### One table per unit (v14+)

Since v14 (#169) there is one PCP table per unit — `pcps/{gene}/{cut_dir}all_pcps.csv.gz` — extracted from `mat/whole/{cut_dir}tree.pb` in a single pass, rather than one file per clade concatenated into an aggregate. A branch appears **once per unit** instead of once per clade containing it. The per-clade tier (`{clade}_pcps.csv.gz`, `{clade}_pcps_dasm_ready.csv.gz`, `{clade}_filtered_branches.csv`) is gone; nothing read it.

Measured on `public_2026-08-06`, gene S: duplicate copies were 263 rows of 771,940 (0.034%), and the rebuild adds 45 rows from collapsed stems that re-resolve, for a net of −218. The duplication was concentrated on the backbone — the widest cross-clade `(parent, child)` pair spans 36 clades in the old corpus and 7 in the new.

The `clade` column is written by the extraction itself rather than added from a filename, since one extraction spans every clade. A branch takes the clade of its **child** node, resolved to the nearest ancestor annotated with a clade that is in the unit's roster. Restricting to the roster is what makes this agree with the per-clade label: `matUtils` annotates every clade the tree carries, including ones `max_clades` or `clades_to_exclude` left out, while a per-clade extraction labels a branch by the subtree it came from. It is also what guarantees the `max_reversions_to_clade_founder` filter a founder to run against.

`parent_name`/`child_name` are **not** comparable with a v13 table's: each extraction numbers its own nodes. Compare on `(clade, parent, child)` instead.


### `pcps/{gene}/all_pcps.csv.gz`

Curated parent-child sequence pairs extracted from the mutation-annotated tree. These represent evolutionary transitions along tree branches and are suitable for training sequence models (e.g., DASM).

> **Renamed in v9 (#134):** these were `.csv` through v8. Contents are unchanged — the column schema below is identical — but every path gained a `.csv.gz` suffix. `pandas.read_csv` and `dasm2.data.registry.load_dataframe` both handle it transparently; the latter matches on the extension, so the name must end in exactly `.csv.gz`. The motivation was size: on `gisaid-and-public_2026-04-22_v8`, `pcps/` was 504 GB apparent (470 GiB), 93% of the entire 542 GB output tree. Measured gzip level 9 gives ~125x on ORF1a and ~110x on S; on the v9 run `pcps/` is 7.7 GB apparent, across five genes where v8 had two.

| Column | Type | Description |
|--------|------|-------------|
| `clade` | string | Nextstrain clade identifier (e.g., "19A", "20B", "21K"). Written by the extraction since v14, which resolves each branch to the clade of its child node. |
| `parent_name` | string | Internal tree node identifier for the parent node. May be a sample accession (for leaf nodes) or an internal node ID. |
| `child_name` | string | Internal tree node identifier for the child node. |
| `parent` | string | Parent nucleotide sequence, sliced to this protein's coding sequence. PCP extraction is fanned over the `pcp_genes` config list; each protein's CDS blocks come from the `pcp_gene_cds_blocks` config map if it names the gene, otherwise from the reference GTF (`gtf.resolve_cds_blocks`), so outputs live under a per-gene subdirectory (`pcps/{gene}/`). ORF1ab is reconstructed as one frameshifted CDS (its two blocks share nt 13468); `ORF1b` (v9+, nsp12–nsp16) is a config-supplied gene using the same two-block form, 8112 nt = 2704 codons. |
| `child` | string | Child nucleotide sequence after applying branch mutations. Same length as `parent`. |
| `branch_length` | integer | Number of nucleotide mutations on this branch (within the gene region). |

**Notes:**
- Sequences are already sliced to the gene region of interest, so they can be used directly for training.
- PCPs have been curated to remove branches with identical parent/child sequences (in the gene region). As of v2, this filter is applied during extraction in the same pass that builds the table; there is no separate `mat/clades/{clade}_pcps_raw.csv` file.
- The filtering criteria (max mutations, max reversions) are controlled by the shared Mutation-Counting config parameters `max_nt_mutations`, `max_reversions_to_ref`, and `max_reversions_to_clade_founder` (as of v8; PCP extraction and clade/window mutation counting filter branches identically).

### `pcps/{gene}/all_pcps_dasm_ready.csv.gz` (v2+; gzipped in v9+; per-clade tier retired in v14)

DASM-training-ready sibling of `*_pcps.csv.gz`. Same row schema as the parent file plus one column (`in_train`). The filter set + train/val split are applied in the pipeline so downstream consumers (e.g. `data-central` manifests) can read these files directly without any post-processing step.

| Column | Type | Description |
|--------|------|-------------|
| (all columns from `*_pcps.csv.gz`) | — | Preserved verbatim. |
| `in_train` | boolean | `True` for the train split, `False` for the val split. The 90/10 split is realized by `np.random.default_rng(seed).random(N) < val_fraction` (with `val_fraction=0.10`), then `in_train = ~val_mask`. |

**Filters applied (in order)**:

1. Empty parent OR empty child sequence
2. Length mismatch parent vs child
3. Length not divisible by 3 (non-codon-aligned)
4. Ambiguous nucleotides (`N`) in either sequence
5. Stop codons (`TAA`, `TAG`, `TGA`) in parent or child
6. Every nucleotide-level mutation falls at an `nt_index` listed in `pcps/{gene}/masked_nt_sites.csv` (no-signal PCP). Take `set(nt_index)` — the file is long-form, one row per `(nt_index, reason)`. Through v12 this filter read `<gene>_codon_sites_to_mask.txt`, the same clade-independent mask widened to codons, and so discarded a PCP whose only mutation sat at an *unmasked* nucleotide of a masked codon — signal the loss, which censors at nucleotide granularity, would have seen. [#158](https://github.com/matsengrp/mat-pcp/issues/158) retired the codon file, so the drop rule and the loss now apply one mask at one granularity

**Seed convention**:

- **Per-clade**: `seed=1729` (matches `data-central/scripts/filter_viral_pcps.sh`).
- **Aggregate (`all_pcps_dasm_ready.csv.gz`)**: `seed=42` (matches the explicit-seed guardrail in `filter_viral_pcps.sh`; the different seed prevents accidentally producing the aggregate with the per-clade default).

**Byte-equivalence to `dasm2 preprocess`**: this rule is a NumPy-only reimplementation of `dasm2.preprocess_command.preprocess` (which `filter_viral_pcps.sh` wraps). On the test pipeline, the aggregate file is byte-identical to the dasm2 reference output; md5 `5e538bd088e676b485a11a04745221e9` is asserted in `validate_test.py`. Since v9 our side is gzipped while the reference writes plain CSV, so that md5 is taken over the **decompressed** stream — the sentinel value is unchanged by compression. Writes pass `mtime=0`, so a re-run of the same file is byte-reproducible; note that gzip headers also embed the filename, so two identically-contented files under different names are not byte-comparable.

**Companion files**:

- `pcps/{gene}/{clade}_dasm_filter_report.txt` — human-readable per-filter drop counts.
- `pcps/{gene}/{clade}_dasm_filter_stats.json` — machine-readable equivalent for downstream tooling.

### `pcps/{gene}/{cut_dir}filtered_branches.csv`

Branch identifiers excluded during PCP curation, one file per unit since v14. Deliberately **not** gzipped in v9 (#134): a small ID column where staying readable with plain shell tools is worth more than the space.

| Column | Type | Description |
|--------|------|-------------|
| `child_name` | string | Tree node identifier for branches that failed curation filters. |
| `clade` | string | That branch's clade (v14+). Written by the extraction, which is how `pcp_curation_report.txt` keeps its per-clade breakdown now that there are no per-clade filenames to read it from. |

### `pcps/{gene}/{cut_dir}filtered_branch_ids.csv`

The same IDs, written by `rule curation_report` beside the report. Not gzipped, as above.

> **Correction (v9):** earlier revisions of this document described the per-clade `{clade}_filtered_branches.csv` as "used internally to harmonize mutation counting with PCP extraction." That is stale. Nothing in the pipeline reads either file; harmonization comes from PCP extraction and mutation counting sharing the `max_nt_mutations` / `max_reversions_to_ref` / `max_reversions_to_clade_founder` config keys. Both files are retained for inspection only. (v14 retired the per-clade file; the per-unit one is still inspection-only.)

| Column | Type | Description |
|--------|------|-------------|
| `child_name` | string | Tree node identifier for filtered branches. |
| `clade` | string | Clade from which the branch was filtered. |

### `pcps/{gene}/censored_mutations.csv` and `pcps/{gene}/censored_mutations.clades.txt` (v11+)

Per-clade, per-nucleotide censor table for DASM training (#144), plus the clade roster it was built over. Additive: no existing output changed, and nothing in this repository reads it — the consumer is [matsengrp/dasm2-experiments#1079](https://github.com/matsengrp/dasm2-experiments/issues/1079).

UShER masking does not mark a site ambiguous; it **deletes** the mutations from the MAT, so the node inherits its parent's state. A masked site is therefore *censored, not ambiguous* — the state is known, the event was destroyed — which is why this is a table of coordinates for the loss rather than an `N` written into the PCP sequence.

| Column | Type | Description |
|--------|------|-------------|
| `clade` | string | Nextstrain clade. Matches the `clade` column of `pcps/{gene}/all_pcps_dasm_ready.csv.gz`; note that column exists **only** in the aggregate, so a per-clade consumer must key on the filename. |
| `nt_site` | int | 1-based genomic coordinate, as it appears in `data/usher_masked_sites.yaml`. |
| `nt_index` | int | 0-based index into this gene's PCP nucleotide sequence. |
| `from_nt` | string | Empty for a whole-site mask; the required parent base for a directional mask. |
| `to_nt` | string | Empty for a whole-site mask; the censored destination base for a directional mask. |

Sorted by `(clade, nt_index, to_nt)`. The sort is required, not cosmetic: `masking.load_usher_masks` returns unordered *sets*, and `data-central` manifests pin `md5`/`xxh3` per file.

**CSV contract.** A whole-site mask writes the empty string in both `from_nt` and `to_nt`; a row has both populated or neither. Read with `keep_default_na=False`, or pandas turns the empty cells into `NaN` and a `from_nt == ""` test silently matches nothing.

**`nt_index` is one-to-many.** Coordinates are gene-local because the consumer has no CDS knowledge — the PCP sequence *is* the gene. Where two CDS blocks share a nucleotide at a −1 ribosomal frameshift, `slice_cds` reads it twice, so one `nt_site` yields **two rows**. ORF1b's blocks `[[13442, 13468], [13468, 21552]]` put genomic 13468 at both index 26 and index 27, in different codons. A masked site outside the gene is dropped silently and counted in the per-gene log.

**This table is one of two, and a training run must apply both.** It carries two of `masking.compute_exclusions`' five reasons — `usher_clade_sites` and `usher_clade_mutations`, the clade-specific ones. The ProblematicSites VCF, the config `sites_to_exclude` and the `site_include_range` bound are in `pcps/{gene}/masked_nt_sites.csv` below, at the same nucleotide granularity since [#158](https://github.com/matsengrp/mat-pcp/issues/158) retired `{gene}_codon_sites_to_mask.txt`; founder→reference reversions are in neither (they are a selection filter, not an artifact mask). The two are *not* disjoint by site: a site can be both clade-masked in the yaml and in the VCF (32 such `(clade, nt_site)` pairs on the v11 gisaid-and-public tree).

**The roster sidecar is part of the deliverable.** A clade with nothing censored contributes zero rows, so in the CSV alone it is indistinguishable from a mistyped clade name. `censored_mutations.clades.txt` lists every clade the run processed, one per line, sorted; a consumer materializes `{clade: [] for clade in roster}` before filling from the CSV so that absence-from-roster (an error) and absence-from-rows (normal) stay distinguishable.

### `pcps/{gene}/masked_nt_sites.csv` (v12+)

Per-gene, per-nucleotide **clade-independent** mask for DASM training ([#153](https://github.com/matsengrp/mat-pcp/issues/153)). Since [#158](https://github.com/matsengrp/mat-pcp/issues/158) it is also what the DASM-ready PCP drop filter reads (filter 6 above), replacing `{gene}_codon_sites_to_mask.txt`.

The companion to `censored_mutations.csv` above, and the other half of the same coordinate contract. That file carries the two *clade-specific* reasons of `masking.compute_exclusions`' five; this one carries the three *clade-independent* ones, at nucleotide rather than codon granularity. Together the two give a consumer the complete nucleotide mask with **no codon widening anywhere**.

| Column | Type | Description |
|--------|------|-------------|
| `nt_site` | int | 1-based genomic coordinate. |
| `nt_index` | int | 0-based index into this gene's PCP nucleotide sequence, exactly as in `censored_mutations.csv`. |
| `reason` | string | One of `sites_to_exclude` (the config's global site list), `vcf_masked_sites` (the ProblematicSites VCF), `site_include_range` (outside the configured genome bounds). A closed vocabulary, pinned in `masking.GLOBAL_MASK_REASONS`. |

Sorted by `(nt_index, reason)`, which is a total order because a reason cannot repeat at one index. The sort is required, not cosmetic: `data-central` manifests pin `md5`/`xxh3` per file.

**One row per `(nt_index, reason)`, not per `nt_index`.** A site can carry more than one reason — 18 of the 121 masked sites across the six v12 production genes are in both the VCF and the config list — so a consumer building a set of masked positions must take `set(nt_index)` rather than assume one row each. The file is long-form for this rather than `;`-joining the reasons into one cell.

**`nt_index` is one-to-many, for the same reason as the censor table's.** Where two CDS blocks share a nucleotide at a −1 ribosomal frameshift, `slice_cds` reads it twice, so one `nt_site` yields two rows in different codons. No shipped config masks such a site, so this is exercised only in `tests/test_masked_nt_sites.py`.

**What the retired codon file cost.** `{gene}_codon_sites_to_mask.txt` was this same mask widened to codons, so one suspect nucleotide took its two innocent neighbours with it — measured 2.85× over-mask across the six v12 production genes (121 nucleotide sites became 345 masked nucleotides):

| gene | nt sites masked | rows | codons widened to | nt covered at codon granularity |
|---|---|---|---|---|
| ORF1a | 53 | 66 | 52 | 156 |
| ORF1b | 39 | 39 | 35 | 105 |
| S | 18 | 23 | 17 | 51 |
| N | 8 | 8 | 8 | 24 |
| M | 2 | 2 | 2 | 6 |
| E | 1 | 1 | 1 | 3 |
| **total** | **121** | **139** | **115** | **345** |

**Those totals are sums over genes, not distinct-site counts.** ORF1a (266–13480) and ORF1b (13442–21552) overlap by 39 nucleotides, and one masked site falls in the overlap — 13476, from the ProblematicSites VCF — so the six files carry 121 (gene, site) pairs over **120** distinct nucleotide sites. The per-gene sum is the right accounting for the over-mask: the two genes read 13476 at different codon offsets (1 in ORF1a, 2 in ORF1b), so widening to codons genuinely costs three nucleotides in each. A consumer unioning the six files gets 120.

**The codon file is gone, and so is the cross-check that retired it.** Through v12 the producing rule read `{gene}_codon_sites_to_mask.txt` as an *input* and raised unless widening these nucleotide indices to codons reproduced it exactly — an anti-drift check that was not a tautology, since the two sides reached codons by different routes (the codon file from `counts_all.csv`'s `codon_site` column for a GTF-carried gene, this file by inverting CDS blocks for every gene). It passed with exact set equality for every configured gene on both v12 production trees and the test tree, which is the one-time evidence that the retirement in [#158](https://github.com/matsengrp/mat-pcp/issues/158) was a substitution rather than a change of mask. `tests/test_masked_nt_sites.py` is now the sole coverage of the CDS-block inversion.

**A surviving `{gene}_codon_sites_to_mask.txt` is a stale artifact.** No rule produces or reads one as of #158, so a copy left in an output tree by an older run is not kept in step with this file; `validate_test.py::validate_masked_nt_sites` reports its presence as a failure rather than letting it reassure anybody who lists the directory.

**The `site_include_range` reason is in the schema and in no shipped output.** Every config bounds the genome at 266–29674 and no PCP gene has a nucleotide outside that, so only two of the three values appear in practice. The column is worth having rather than assuming, and the third value is exercised on a fixture.

### `pcps/{gene}/upto_{cutoff}/…` — date-cutoff PCP subtrees (v12+)

For each date in the per-tree config key `pcp_date_cutoffs`, the whole per-gene PCP family is rebuilt from the subtree of samples collected **at or before** that date, so a model can be trained on what was knowable then ([#149](https://github.com/matsengrp/mat-pcp/issues/149)). Additive: no existing output changed.

**Filenames inside the cutoff directory are identical to the full-tree ones**, so a consumer points at a different root and its existing globbing works unchanged:

| Path | Same schema as |
|------|----------------|
| `pcps/{gene}/upto_{cutoff}/all_pcps.csv.gz` | `pcps/{gene}/all_pcps.csv.gz` |
| `pcps/{gene}/upto_{cutoff}/filtered_branches.csv` | `pcps/{gene}/filtered_branches.csv` |
| `pcps/{gene}/upto_{cutoff}/filtered_branch_ids.csv` | `pcps/{gene}/filtered_branch_ids.csv` |
| `pcps/{gene}/upto_{cutoff}/pcp_curation_report.txt` | `pcps/{gene}/pcp_curation_report.txt` |
| `pcps/{gene}/upto_{cutoff}/all_pcps_dasm_ready.csv.gz` | its full-tree counterpart |
| `pcps/{gene}/upto_{cutoff}/*_dasm_filter_report.txt`, `*_dasm_filter_stats.json` | their full-tree counterparts |

Supporting outputs: `mat/clades/upto_{cutoff}/{clade}_samples.txt` (the sample list handed to `matUtils`), `mat/clades/upto_{cutoff}/{clade}_tree.pb` (the truncated subtree), and `mat/clade_counts_by_cutoff.csv` (the checkpoint's per-(cutoff, clade) counts). The sample list and the subtree sit under `mat/clades/` rather than a separate `mat/cutoffs/` tree because `mat/clades/{clade}_samples.txt` is the single input determining a clade's subtree: writing the restricted list there is all a cutoff adds, and `mat_clade_subset` then builds the subtree with no second rule (#163). Before v13 these were at `mat/cutoffs/upto_{cutoff}/`.

**Mutation counts are recomputed per cutoff (#163).** Each of these is produced from the cutoff's own subtrees by the same rule body as its full-tree counterpart, reached through an optional `{cut_dir}` prefix:

| Per-cutoff path | Full-tree counterpart |
|---|---|
| `mutations/upto_{cutoff}/{clade}_mutations.tsv`, `{clade}_sample_paths.tsv`, `{clade}_nt_mutations.csv` | their full-tree counterparts |
| `mutation_counts/upto_{cutoff}/{clade}.csv`, `aggregated.csv` | `mutation_counts/{clade}.csv`, `aggregated.csv` |
| `upto_{cutoff}/clade_founder_nts.csv` | `clade_founder_nts.csv` |
| `upto_{cutoff}/counts_all.csv` | `counts_all.csv` |
| `glm/upto_{cutoff}/annotated_counts.csv`, `clade_founder_annotated.csv` | their full-tree counterparts |
| `glm/upto_{cutoff}/curated_counts.csv`, `curated_counts_{era}.csv` | their full-tree counterparts |
| `glm/upto_{cutoff}/master_table.csv`, `master_table_{era}.csv` | their full-tree counterparts |
| `upto_{cutoff}/rates_table.csv`, `rates_table_{era}.csv` | `rates_table.csv`, `rates_table_{era}.csv` |
| `glm/upto_{cutoff}/era_fit_summary.csv` | `glm/era_fit_summary.csv` |
| `fitness/upto_{cutoff}/expected_counts_by_clade.csv`, `ntmut_fitness_aggregated.csv` | their full-tree counterparts |
| `fitness/{ntmut_counts,ntmut_fitness}/upto_{cutoff}/{clade}_*.csv` | their full-tree counterparts |
| `aamut_fitness/upto_{cutoff}/{clade}_aamut_fitness.csv`, `all_aamut_fitness.csv` | their full-tree counterparts |

**The chain is complete as of v13** (#163, #165, #167): counts, the neutral model and counts-based fitness are all computed on the cutoff's own corpus, so nothing below `upto_{cutoff}/` rests on a sequence collected after the cutoff. `expected_counts_by_clade` reads that cutoff's `glm/upto_{cutoff}/curated_counts_{era}.csv` **and** its `glm/upto_{cutoff}/annotated_counts.csv` — the two halves of one estimate, which is why they moved together: the first is which neutral model serves each clade, the second is what it is applied to.

Two things are still shared with the full tree and are documented as such below: the per-gene nucleotide masks and censor tables, and the clade founders.

A cutoff refits **every era that has at least one clade at that cutoff**, however thin, and **nothing from the full tree is ever substituted**. `glm/upto_{cutoff}/era_fit_summary.csv` records each era as `refit` or `absent`. Substituting the full tree's model for a thin cell would hand a 2021 cutoff a model fitted on sequences through 2026, which is the leak the per-cutoff work exists to close, at the cutoffs where a forecasting question is most interesting.

**What a thin cutoff may do instead is serve its clades from its own pooled fit (#167).** `neutral_model_era_split_from` (per-tree, nullable) names a date; a cutoff strictly before it serves *every* clade from that cutoff's clade-pooled model rather than from its per-era ones. Everything stays pre-cutoff — this trades the era covariate for estimation precision, it does not reach forward in time. On the public tree the key is `2022-06-01`.

> **Read `serving_model` before using a per-era table at a cutoff.** The per-era tables are still fitted and still shipped at such a cutoff, because `glm/neutral_model_drift.csv` needs them to report how thin the fit is. Their presence therefore does **not** mean they are the model to use. `era_fit_summary.csv`'s `serving_model` column is the statement: `own_era` where an era's clades are served by that era's refit, `pooled` where they are served by the cutoff's pooled fit, empty for an era with no clades. `source` stays `refit`/`absent` and describes what was *built*; `serving_model` describes what should be *consumed*. A downstream trainer that builds per-era neutral archives from `glm/upto_{cutoff}/master_table_{era}.csv` must consult it.

**`glm/neutral_model_drift.csv` discloses the thinness rather than patching it, and a consumer should read it per cutoff.** Correlation does not separate the cells — every refit is ≥ 0.98 against the full tree's same-era rates, so a correlation threshold would accept all of them. **`pearson_r` is worse than uninformative here: it ranks a thin fit above a well-estimated one.** It is computed on raw rates spanning three orders of magnitude, so the largest rates dominate it. At `2022-01-01` the badly-estimated Omicron refit reads 0.9931 while that cutoff's pooled fit — the model actually served, and the better-estimated one — reads 0.9876. In log space the order reverses and is correct (0.907 against 0.988). Rank a cutoff's fit by `n_params_over_2x` and `max_abs_fold_change`, not by `pearson_r`. Per-parameter movement does: on the public tree `2022-01-01 × omicron` moves 175 of 384 rates by more than 2× while sitting at `pearson_r` 0.993, `2021-01-01 × pooled` moves 100, and from `2022-07-01` onward no cell at any era moves a single rate that far. An analysis comparing cutoffs should expect part of any degradation at the earliest rungs to come from a less-resolved neutral model rather than from the quantity under study.

**A thin era may be unfittable, and that stops the run.** `glm.predict` looks up trained weights per mutation type, so a partition that has not observed all twelve raises — being non-empty is not sufficient. `master_table.py` preflights this and names the table it could not fit.

**The cutoff is inclusive.** A sample collected *on* the cutoff date is in the set — "at or before". The comparison is against the *coerced* `date` column of `mat/filtered_metadata.tsv.gz`, so a month-resolution value would be compared as the 15th; every shipped config lists `MONTH`/`YEAR` in `invalid_date_resolutions`, so in practice every retained sample is day-resolution.

**These are re-extracted, not filtered, and the difference is measurable.** `matUtils extract -s` returns the subtree *induced* on the retained samples: internal nodes that lose all but one child are collapsed and their mutations merged onto the surviving branch. A cutoff PCP table is therefore **not** a subset of the full-tree one. On the test data's `2020-06-01` arm (shipped through v12; #163 moved the truncating arm to `2021-06-01`), 2 of 7 ORF1ab cutoff PCPs carry a (parent, child) sequence pair occurring nowhere in the full table — e.g. `MEX/SEARCH-3636-TIJ/2020` has parent `node_13` at branch length 1 in the full tree and parent `node_1` at branch length 4 at the cutoff. Do not attempt to reconstruct these files by filtering `all_pcps.csv.gz`: the result would keep PCPs whose parent is not reconstructible from pre-cutoff samples and drop the mutations of every branch whose child vanished, leaving a set of pairs that is the branch set of no tree.

**A cutoff equal to the tree's `max_leaf_date` is byte-identical to the full tree.** It selects every sample, and the sample list preserves the full clade list's order, so `upto_{cutoff}/all_pcps.csv.gz` equals `all_pcps.csv.gz` byte-for-byte (`pcpio.PCP_CSV_COMPRESSION` pins `mtime=0`, so byte-equality is available at all). That degenerate arm is what makes "the cutoff machinery did not perturb the ordinary path" a measurement rather than an inspection; `config_test_data.yaml` carries it and `validate_test.py::validate_cutoff_pcps` checks it.

**Not recomputed per cutoff — a known, bounded leak.** `pcps/{gene}/masked_nt_sites.csv` and `pcps/{gene}/censored_mutations.csv` come from the full tree's count table and from `data/usher_masked_sites.yaml`, so a cutoff's DASM-ready files are filtered with a mask that saw post-cutoff data. A strict holdout would rebuild the mask from pre-cutoff data only, which means re-running the whole counting and GLM path per cutoff. The leak is confined to which sites are flagged as *sequencing artifacts* — not to any fitness signal — and the censor table is keyed by clade, so extra post-cutoff clades in it are inert for a consumer that looks masks up per clade. Clade founders are likewise shared: a clade's founder is a property of its defining mutations, not of which of its samples have been collected yet.

### `pcps/cutoff_summary.csv` (v12+)

The roster for the above: one row per (cutoff, clade), including the pairs that were **not** built.

| Column | Type | Description |
|--------|------|-------------|
| `cutoff` | string | The configured cutoff date, `YYYY-MM-DD`. |
| `clade` | string | Nextstrain clade, from the `get_clades` checkpoint's adequate set. |
| `output_subdir` | string | `upto_{cutoff}` — the directory under `pcps/{gene}/`. |
| `n_samples_full` | int | Samples in the clade on the whole filtered tree. |
| `n_samples_upto` | int | Samples actually selected: collected at or before the cutoff **and** not predicted well past it (see below). |
| `n_predicted_late_dropped` | int | Samples reported at or before the cutoff but whose chronumental predicted date lands more than `max_predicted_days_past_cutoff` days after it, so they were dropped. |
| `n_undated_kept` | int | Samples with no `mat/node_dates.tsv` entry, kept because a missing prediction is not a contradicting one. |
| `max_predicted_days_past_cutoff` | int or empty | The configured bound that produced this selection; empty when the filter is disabled. |
| `adequate_sample_counts` | bool | `n_samples_upto >= max(min_clade_size, 2)`. The floor is not the configured threshold: every production config sets `min_clade_size: 0`, under which a clade that does not exist yet at the cutoff would score adequate on `0 >= 0`, and a one-sample subtree segfaults `bte.MATree`. Defined once in `modules/cutoffs.py::adequate_at_cutoff`. |
| `included` | bool | Whether the pipeline actually built this pair's PCPs. |

**Why this file exists.** A clade that does not yet exist at a cutoff, or that falls below `min_clade_size` there, is skipped at DAG-construction time and contributes no files — so in the output tree alone it is indistinguishable from a clade dropped by a wiring mistake. This is the same problem `glm/era_fit_summary.csv` solves for empty eras and `censored_mutations.clades.txt` solves for empty censor tables. A consumer that needs to know whether a clade was omitted deliberately must read this file, not infer from the directory listing.

**Selection is not the `date` column alone.** Some metadata collection dates are wrong by years, so a cutoff answered from that column admits genomes from after it: on the v12 public tree's 2023-01-01 set, 16 leaves are JN.1 / KP.3.1.1 genomes — lineages that did not exist in 2023 — reported 2020-2022 and predicted 337-570 days past the cutoff, arriving in batches sharing one placeholder date. `pcp_max_predicted_days_past_cutoff` therefore also drops a sample whose *predicted* date lands more than that many days after the cutoff. The tolerance is non-zero because the predicted date is fitted: median |predicted − reported| is 10 days on both production trees (p95 35-37), so a sample collected days before the cutoff can predict past it on fit noise. At the shipped 30 days the filter removes 826 (0.011%) and 2,695 (0.018%) leaves from the two 2026-08-06 trees, which reduces the 2023-01-01 rosters from 38 to 33 included clades (public) and 43 to 34 (gisaid-and-public): every clade it touched went to exactly zero pre-cutoff samples.

Two consequences for a consumer. The cutoff sets depend on the **node dating**, so changing `chronumental_kwargs` changes which PCPs exist. And a cutoff equal to `max_leaf_date` reproduces the full tree byte-for-byte only when this filter removes nothing — `validate_cutoff_pcps` reads `n_predicted_late_dropped` and checks byte-equality or byte-*inequality* accordingly, rather than assuming either.

`included` is not a copy of `adequate_sample_counts`: it is reported by the Snakefile function that drove the fan-out, and the two are reconciled **in both directions**, raising on either kind of disagreement. Requested-but-inadequate means an empty or undersized subtree is about to be published; adequate-but-not-requested is a silently declined clade, and recording it as `included=False` would hide a broken fan-out in the artifact meant to expose it.

### `{arm}/…` — clade subtrees at reduced sampling depth (v12+)

For each cap in the config key `clade_subsamples`, one **arm** is defined: the per-clade counts *and* PCP families, rebuilt from subtrees re-extracted at reduced depth ([#151](https://github.com/matsengrp/mat-pcp/issues/151)). Additive: `{arm}` is an *optional* path segment, so every existing output path is unchanged.

**`cap_{max_samples}_{seed}`** — `max_samples` thins **every clade above the cap** down to exactly that many samples and leaves smaller clades untouched, so an arm intervenes on the tree's **composition** rather than only its size. Its unit is *derived* from the tree's clade sizes rather than named, so one arm spans a wide range of effective depths at once — at `max_samples: 50000` on the v12 gisaid tree, 30 of 56 clades are capped, with effective fractions from 1.15% (21J) to 100% — and the untouched clades are byte-identical controls by construction. Membership is **strictly** above the cap: a clade of exactly `max_samples` samples is already at the target and is not thinned.

A `frac_{unit}_{seed}_{fraction}bp` kind, which thinned an explicitly *named* unit of clades by a fraction, was removed in #151. It intervened on **size** — every clade in the unit kept the same share, so the tree's imbalance survived and one arm was one point on a depth curve — which answers a different question, and its controls had to be *chosen* where a cap's fall out of the definition. `sampling_fractions` and `unit` are now rejected by name.

**The `{arm}/` segment is inserted immediately before the basename**, so filenames are identical to the full-tree ones and a consumer points at a different root:

| Path | Same schema as |
|------|----------------|
| `mat/clades/{arm}/{clade}_samples.txt`, `{clade}_tree.pb` | their full-tree counterparts |
| `mutations/{arm}/{clade}_{mutations.tsv,sample_paths.tsv,nt_mutations.csv}` | their full-tree counterparts |
| `mutation_counts/{arm}/{clade}.csv`, `aggregated.csv` | `mutation_counts/{clade}.csv`, `aggregated.csv` |
| `{arm}/counts_all.csv`, `{arm}/clade_founder_nts.csv` | `counts_all.csv`, `clade_founder_nts.csv` |
| `glm/{arm}/annotated_counts.csv`, `clade_founder_annotated.csv` | their full-tree counterparts |
| `fitness/{arm}/expected_counts_by_clade.csv`, `ntmut_fitness_aggregated.csv` | their full-tree counterparts |
| `fitness/{ntmut_counts,ntmut_fitness}/{arm}/{clade}_*.csv` | their full-tree counterparts |
| `aamut_fitness/{arm}/{clade}_aamut_fitness.csv`, `all_aamut_fitness.csv` | their full-tree counterparts |
| `pcps/{gene}/{arm}/…` | the whole full-tree PCP family, as for `upto_{cutoff}/` above |

**An arm and a cutoff never combine.** `{arm}/` and `upto_{cutoff}/` are separate optional segments of the same paths, and `path_clades` raises on a path carrying both: the two rosters are resolved by different checkpoints, so there is no defined roster for the combination.

**Only the unit is thinned; only the unit has arm-local per-clade files.** A non-unit clade was never subsampled, so its per-clade counts and PCPs are read **straight from the full tree's files** rather than recomputed or copied into the arm directory. An arm therefore re-*aggregates* every clade — `build_count_table` needs the whole grid — while re-*counting* only its unit, which is both the correctness guarantee (non-unit rows are bit-identical by construction) and most of the cost saving. A non-unit clade's sample list appearing under `mat/clades/{arm}/` means a fan-out thinned a clade the config never named.

**A nominal cap is not an evidence cut.** A branch survives whenever *any* sample below it is retained, so retention of mutations runs well above the fraction of samples drawn, concavely: on the v11 gisaid tree, 21J's retained/fraction ratio runs 1.79x at p=0.20, 2.22x at 0.10, 2.72x at 0.05 and 4.10x at 0.01, so 1% of the samples is a ~24x evidence cut rather than a 100x one. Read `correlation_summary.csv`'s `count_fraction` for the measured value; do not key an analysis to the configured cap.

**Two thresholds, different in kind, and neither is recorded in an output file.** A unit clade thinned below `min_clade_size` is *excluded* from the arm — reachable exactly when `min_clade_size > max_samples`, which no shipped config sets. A draw of **zero** samples is a **hard failure** at DAG construction, because `matUtils extract -s` on an empty sample list is undefined; no accepted config can produce one (`max_samples >= 1` is validated and membership requires `n > cap`), so that check is defence in depth against a crash inside `matUtils` which nothing above it could attribute to clade size. An excluded clade contributes no row to `correlation_summary.csv` and no files, so in the output tree it is indistinguishable from a clade a wiring mistake dropped; the distinction is covered by `tests/test_clade_subsamples.py` only. This is the one auditable-absence guarantee the arms deliberately do **not** provide, unlike `glm/era_fit_summary.csv` for empty eras and `pcps/cutoff_summary.csv` for absent cutoff clades.

**A cap at or above every clade's size is byte-identical to the full tree.** Its unit is empty, so every clade is a control and every output equals the full tree's byte-for-byte (`pcpio.PCP_CSV_COMPRESSION` pins `mtime=0`, and gzip's FNAME field carries only the basename, so byte-equality survives the change of directory). That **degenerate arm** is what makes "the subsampling machinery did not perturb the ordinary path" a measurement rather than an inspection; `config_test_data.yaml` carries it as `cap_1000_0` against clades of 2/5/46, and `validate_test.py::validate_subsample_arms` checks it. Note where the identity does *not* come from: an untouched clade is never drawn at all — the arm reads the full tree's file, and the sampler raises if a fan-out routes an untouched clade to it.

**The neutral model is not refit — deliberately.** An arm reads the full tree's `glm/curated_counts*.csv`, `glm/master_table*.csv` and `rates_table*.csv` unchanged; only `glm/{arm}/annotated_counts.csv` is rebuilt, because it is count-bearing. This hands the counts arm full-tree neutral information it would not have if the clade were genuinely this thinly sampled, which is conservative for the hypothesis the arms exist to test — it can only make the counts estimator look better. The **per-clade `evol_time` normalization does** track the subsample, which is the intended effect: it is what makes an arm's expected counts fall with the cap.

**Also not recomputed, and here it is a no-op rather than a leak.** Clade founders, `pcps/{gene}/masked_nt_sites.csv` and `pcps/{gene}/censored_mutations.csv` are shared with the full tree. Unlike the temporal carve-out for `upto_{cutoff}/` above, these are *invariant to sampling depth by construction*: a founder is a property of the clade's defining mutations, and `masking.compute_exclusions` derives `exclude` from config, the ProblematicSites VCF, `usher_masked_sites.yaml` and the founder grid — never from a count column.

### `correlation_summary.csv` (output root, #151)

Per-clade fitness effects at reduced sampling depth against full depth. One row
per `(arm, clade, estimator, population)`.

| Column | Description |
|---|---|
| `arm`, `seed`, `max_samples` | The arm and the entry that produced it |
| `clade` | The clade being compared |
| `thinned` | `True` if this arm thinned this clade; `False` rows are **controls** and must reproduce full depth exactly |
| `estimator` | `delta_fitness_ratio` or `delta_fitness_bayesian`, never pooled |
| `population` | `ground_truth_max_full>=N` (the headline) or `scored_at_both_depths` |
| `n_mutations` | Size of the population the coefficients were computed on. **Always present**, including 0 |
| `n_ground_truth` | Size of the fixed ground-truth set for this clade — identical across arms |
| `sum_actual_full`, `sum_actual_arm` | Total observed mutation counts over the whole grid at each depth |
| `count_fraction` | `sum_actual_arm / sum_actual_full` — **the evidence statistic**: what share of the clade's observed mutational evidence the arm still has. Sums *observations*, so a mutation falling from 900 counts to 3 registers as the loss it is |
| `n_scored_full`, `n_scored_arm` | Mutations with `actual_count > 0` at each depth — the raw *deletion* counts, since a mutation that loses its last observation leaves the scored set entirely |
| `max_actual_count_full` | Highest full-depth count anywhere. At 1, `delta_fitness_ratio` is collinear with the expected count and the coefficients are arithmetic, not agreement |
| `pearson_r`, `spearman_rho` | Empty when the population is smaller than 3 or one side is constant; the row is **kept** so an unmeasurable population is distinguishable from an unasked one |
| `rmse`, `median_abs_diff` | Magnitude of the drift in `delta_fitness_ratio`'s own log-fitness units — **not** a ratio of anything |
| `bias` | Signed `mean(arm − full)`. Positive everywhere on the measured arms: thin evidence estimates mutations as *more fit* |
| `regression_slope` | Least-squares slope of arm on full. 1.0 if unbiased in scale; falls toward 0 as estimates shrink to the pseudocount's bound |
| `sd_full`, `sd_arm` | The two spreads, which is what makes the compression readable |

**There is one retention fraction, deliberately.** A *coverage* column —
`n_scored_both / n_scored_full`, the share of full-depth-scored mutations the arm
still scores at all — was reported through an earlier revision of this PR and has
been removed. It counts each mutation once however much evidence it lost, so it
diverges from `count_fraction` by up to 30× on real data (21J at cap 5,000: 0.103
against 0.0033) and predicts the fitted regression slope worse (Spearman 0.940
against 0.985 over the 120 completed cap fits). Shipping both would ship two
retention fractions differing threefold with no stated reason to prefer one.
`n_scored_full` / `n_scored_arm` remain as the raw counts; a consumer who wants
the ratio can divide.

**The population is fixed on the full-depth row**: a mutation is in the
ground-truth set when `max(actual_count, expected_count) >= subsample_count_threshold`
**at full depth**, so it is the same set of mutations at every sampling depth and
the coefficients are comparable across arms. Two alternatives are both wrong.
Reading the threshold off the *arm's* row is survivorship bias — it drops exactly
the mutations the thinning destroyed, so the denominator moves with the cut and a
degrading estimator reports a flat correlation. Correlating over the whole grid
measures the grid: every row carries a fitness value even where nothing was
observed, and those rows do not depend on sampling depth.

**`pearson_r` is never sufficient on its own.** It is invariant to any linear
transform of the arm's estimates, so it can see neither the bias nor the
compression. At `cap_5000_0` on the v12 gisaid tree 21J's `regression_slope` is
**0.117** while `pearson_r` still reads 0.431, and `sd_arm` falls from 1.77 to
0.48 — an 8.5x compression that r prices at a halving.

## Fitness Estimates

### `aamut_fitness/all_aamut_fitness.csv`

Amino acid-level fitness estimates aggregated across all clades. Fitness is computed as log(actual/expected) with Bayesian uncertainty quantification.

| Column | Type | Description |
|--------|------|-------------|
| `gene` | string | Gene name (e.g., "S" for Spike, "N" for Nucleocapsid). |
| `clade_founder_aa` | string | Single-letter amino acid in the clade founder sequence. |
| `mutant_aa` | string | Single-letter mutant amino acid. |
| `aa_site` | integer | 1-indexed amino acid position within the gene. |
| `aa_mutation` | string | Mutation string in standard format (e.g., "D614G"). |
| `subset_of_ORF1ab` | boolean | True if this entry is for an NSP (ORF1ab subset); False otherwise. |
| `expected_count` | float | GLM-predicted neutral count (sequence context + RNA structure + position); the baseline for both `delta_fitness_ratio` and `delta_fitness_bayesian`. |
| `actual_count` | float | Observed mutation count, summed over the nucleotide mutations giving this amino-acid change. Counts observations on the clade founder's codon background only (v9, #130). |
| `delta_fitness_ratio` | float | Pseudocount log-ratio fitness: `log((actual + 0.5) / (expected + 0.5))`. The primary per-mutation signal rendered by the dasm2 dashboard (renamed from `naive_delta_fitness` in v6). |
| `delta_fitness_bayesian` | float | Inverse-variance-weighted Bayesian fitness estimate accounting for uncertainty (renamed from `delta_fitness` in v6). |
| `uncertainty` | float | Standard error of the `delta_fitness_bayesian` estimate. |
| `source_clade` | string | Semicolon-separated list of clades that contributed to this aggregated estimate. |

**Notes:**
- Positive `delta_fitness_ratio` / `delta_fitness_bayesian` indicates the mutation is observed more often than expected (potentially beneficial).
- Negative values indicate the mutation is observed less often than expected (potentially deleterious).
- The `uncertainty` column can be used to filter for high-confidence estimates.
- **Masking:** masked mutations (`exclude == True` in the count table) are dropped before fitness is computed (in `ntmut_counts_by_clade`), so no row here reflects counts from masked sites. Because masking is per-clade, a mutation masked only in some clades still contributes to the aggregate from clades where it is not masked.

### `aamut_fitness/{clade}_aamut_fitness.csv`

Per-clade amino acid fitness estimates. Same schema as above but with `cluster` instead of aggregated fields:

| Column | Type | Description |
|--------|------|-------------|
| `cluster` | string | Clade name (e.g., "19A"). Note: named "cluster" for historical compatibility. |

(Other columns same as `all_aamut_fitness.csv`, excluding `source_clade`.)

> **Column names:** these two delta columns were renamed in v6 (`naive_delta_fitness` → `delta_fitness_ratio`, `delta_fitness` → `delta_fitness_bayesian`) and the new names are used consistently across the per-clade `{clade}_aamut_fitness.csv` files and the aggregate `all_aamut_fitness.csv`.

### `fitness/ntmut_fitness_aggregated.csv`

Nucleotide-level fitness estimates. Similar structure to amino acid fitness but at the nucleotide level.

| Column | Type | Description |
|--------|------|-------------|
| `clade` | string | Clade name for this entry. |
| `nt_mutation` | string | Nucleotide mutation (e.g., "A23403G"). |
| `nt_site` | integer | 1-indexed genomic position. |
| `clade_founder_nt` | string | Nucleotide in the clade founder. |
| `gene` | string | Gene containing this site (semicolon-separated if multiple). |
| `aa_mutation` | string | Amino acid mutation if nonsynonymous (semicolon-separated if multiple). |
| `synonymous` | boolean | True if mutation is synonymous. |
| `actual_count` | float | Observed mutation count, on the clade founder's codon background only (v9, #130). |
| `expected_count` | float | GLM-predicted neutral count (sequence context + RNA structure + position). |
| `tau_squared` | float | Variance component from GLM. |
| `f_max` | float | Maximum a posteriori (MAP) fitness estimate. |
| `left_conf_int` | float | Left 68% credible interval distance from `f_max`. |
| `right_conf_int` | float | Right 68% credible interval distance from `f_max`. |
| `f_mean` | float | Posterior mean fitness estimate. |
| `f_st_dev` | float | Posterior standard deviation of fitness estimate. |
| `source_clade` | string | Semicolon-separated list of clades that contributed to this entry. |

**Notes:**
- Additional technical columns (e.g., `motif`, `unpaired`, `codon_site`, `mut_class`) are present for internal pipeline use but are not documented here.
- **Masking:** as with the amino-acid fitness, masked mutations (`exclude == True`) are dropped in `ntmut_counts_by_clade` before nucleotide fitness is computed, so masked sites do not appear here. The `exclude` / `masked_in_usher` flag columns from `counts_all.csv` are not carried into this file.
- **`cluster == "all"` rows are pooled per nucleotide mutation.** The cross-clade aggregate keys on `(nt_site, nt_mutation)` and sums counts across clades, so there is exactly one `"all"` row per mutation. Annotation columns that derive from the clade founder and can differ between clades (`motif`, `clade_founder_codon`/`aa`, `mutant_codon`/`aa`, `aa_mutation`, `synonymous`, …) hold a representative (first contributing clade's) value on the `"all"` row; the per-clade rows retain the exact per-clade values.

## Mutation Counts

### `mutation_counts/aggregated.csv`

Raw mutation counts aggregated across all clades, with annotations. Masking is no longer
applied here; the `exclude` / `masked_in_usher` flags are computed once, on the full mutation
grid, in `counts_all.csv` (see below).

| Column | Type | Description |
|--------|------|-------------|
| `clade` | string | Clade name. |
| `nt_mutation` | string | Nucleotide mutation (e.g., "A23403G"). |
| `nt_site` | integer | 1-indexed genomic position. |
| `count` | integer | Total mutation count (terminal + non-terminal). |
| `count_terminal` | integer | Count on terminal (leaf) branches. |
| `count_non_terminal` | integer | Count on internal branches. |
| `synonymous` | boolean | True if the mutation is synonymous. |
| `noncoding` | boolean | True if the site is in a non-coding region. |
| `protein` | string | Protein name if in a coding region. |
| `aa_mutation` | string | Amino acid mutation if nonsynonymous. |
| `codon_change` | string | Codon change (e.g., "GAT>GGT"). |
| `reference_nt` | string | Nucleotide in Wuhan-Hu-1 reference. |
| `clade_founder_nt` | string | Nucleotide in the clade founder sequence. |
| `mean_log_size` | float | Mean log of subtree sizes for branches with this mutation. |

### `counts_all.csv`

The unified per-clade count table: every possible mutation in every processed clade (the
zero-`actual_count` rows are what the GLM trains on), with actual counts joined in and the
masking flags computed once via `workflow/modules/masking.py`.

| Column | Type | Description |
|--------|------|-------------|
| `clade` | string | Clade name. |
| `nt_site` | integer | 1-indexed genomic position. |
| `nt_mutation` | string | Nucleotide mutation (e.g., "A23403G"). |
| `mut_type` | string | Two-letter substitution type (e.g., "CT"). |
| `exclude` | boolean | True if the mutation is masked for any reason: config `sites_to_exclude`, the ProblematicSites VCF, the UShER yaml (per-clade site or mutation masks), a founder→reference reversion (destination base equals the reference base), or out of `site_include_range`. |
| `masked_in_usher` | boolean | True if excluded specifically by an artifactual-site mask (UShER yaml or the ProblematicSites VCF). Founder→reference reversions set `exclude` but not this flag. |
| `actual_count` | integer | Observed mutation count (0 if unobserved), counting **only** observations made on the clade founder's codon background. The same nucleotide substitution observed on an already-mutated codon is a different amino-acid change and is excluded (v9; see the note below). |
| `synonymous` | boolean | True if the mutation is synonymous. |
| `noncoding` | boolean | True if the site is non-coding. |

**Notes:**
- Additional annotation columns (`gene`, `clade_founder_nt`, `clade_founder_codon`,
  `mutant_codon`, `mutant_aa`, `aa_mutation`, `codon_position`, `codon_site`,
  `four_fold_degenerate`, `count_terminal`, `count_non_terminal`, `subset`, `mean_log_size`)
  are present for internal pipeline use.
- Replaces the former `expected_vs_actual_mut_counts.csv`; there is no `expected_count` here —
  the neutral expectation is estimated downstream by the GLM.
- **Exactly one row per `(clade, nt_mutation)`** — the table is the full enumeration of possible
  mutations per clade, so this is a structural invariant, checked at write time and by
  `validate_test.py`. Through v8 it did not hold: observations on non-founder codon backgrounds
  were relabelled onto the founder codon and kept as extra rows, so a mutation could appear
  2-5 times, with the copies byte-identical in every column except the counts. Consumers that
  grouped or joined on `(clade, nt_mutation)` silently double-counted those mutations, and both
  fitness estimators were affected (#130).

## Clade Founder Sequences

### `clade_founders/{clade}.fa`

Whole-genome founder sequence (FASTA) for each clade, computed by applying the clade's founder mutations (sourced from Neher and/or Roemer) to the Wuhan-Hu-1 reference (NC_045512.2). One sequence record per file; the header is the clade name (e.g. `>19A`). Length: 29903 nt.

### `clade_founders/{gene}/{clade}.fa`

Gene-sliced founder sequence for each clade and each protein in the `pcp_genes` config list. Contains just that protein's coding sequence, taken from that gene's CDS blocks (via `gtf.resolve_cds_blocks` — the `pcp_gene_cds_blocks` config map where it names the gene, otherwise the reference GTF) and excluding the trailing stop codon; the subdirectory is the gene symbol verbatim (e.g. `clade_founders/S/`, `clade_founders/ORF1ab/`, `clade_founders/E/`). ORF1ab is reconstructed as one in-frame CDS across the ribosomal frameshift — its two GTF blocks share nt 13468 — giving 21288 nt = 7096 codons; Spike is positions 21563-25381 (1-based, inclusive), 3819 nt = 1273 codons. Each slice byte-aligns with the `parent`/`child` sequences in the matching `pcps/{gene}/all_pcps.csv.gz`, so it can be used directly as the wildtype for training ParentIndependent DASM models.

**`ORF1b` (v9+, #133).** A PCP-only gene, added through `pcp_gene_cds_blocks` rather than the reference GTF: blocks `[[13442, 13468], [13468, 21552]]`, 8112 nt = 2704 codons, covering nsp12–nsp16. It is exactly ORF1ab codons 4393–7096, so `clade_founders/ORF1b/{clade}.fa` is byte-identical to `clade_founders/ORF1ab/{clade}.fa[13176:21288]` for every clade — an invariant `validate_test.py` enforces. Note it spans the frameshift rather than starting after it: nsp12's first 9 residues are translated in ORF1a's frame, so the post-slippage block alone would clip them. ORF1b appears in **no** fitness output by design (`counts_all.csv`, the GLM, and `aamut_fitness` are unchanged); adding it to the GTF would have made an 8 kb stretch multi-gene and altered every fitness output.

**Cross-version integrity sentinel**: the 19A Spike slice (`clade_founders/S/19A.fa`, Wuhan-Hu-1 reference founder) has md5 `b948f2a1f20edbce64cfff1dc540c119` and is byte-stable across all SARS-CoV-2 cutoff dates.

## Neutral Mutation Rates

### `rates_table.csv`

Estimated neutral mutation rates by sequence context and RNA structure, derived from synonymous mutations via GLM.

| Column | Type | Description |
|--------|------|-------------|
| `mut_type` | string | Mutation type (e.g., "C>T", "G>A"). |
| `motif` | string | Trinucleotide sequence context (e.g., "TCG" for CpG context). |
| `unpaired` | boolean | True if the site is in an unpaired (single-stranded) RNA region. |
| `rate` | float | Estimated neutral mutation rate for this context. |

**Notes:**
- These rates are used to compute expected mutation counts for fitness estimation.
- **Strictly positive, and offset from SARS2-mut-fitness-v2 by a constant**
  ([#166](https://github.com/matsengrp/mat-pcp/issues/166)). The GLM fits
  `log(count + 0.5)`; mat-pcp keeps the fitted `E[count] + 0.5` as the rate
  where the reference subtracts the 0.5 back off and so emits a negative rate
  wherever it predicts a raw count below it. Both are rescaled by
  `n_training_rows / total_mutations`, so the difference is
  `0.5 * n_training_rows / total_mutations`, constant within a table and
  differing between tables. Rank order and Pearson correlation are unaffected;
  per-parameter fold changes between two tables are not.
- The `unpaired` column reflects RNA secondary structure from Lan et al. 2022.
- **384 rows, not 512.** `get_rates_table.py` drops the `nt_site_before_boundary
  == True` half of the grid, so consumers re-derive the boundary side per gene.
  The full grid is in `glm/master_table.csv` below.

### `rates_table_{era}.csv` (v10+)

One per era present on the tree — `rates_table_pre_omicron.csv` and/or
`rates_table_omicron.csv`. Identical schema and row count (384) to
`rates_table.csv`; only the training population differs. See
`glm/era_fit_summary.csv` for which eras a given run produced.

### `glm/master_table.csv`

The full GLM condition grid: **512 rows**, one per
`(mut_type, motif, unpaired, nt_site_before_boundary)` combination. Documented
here for the first time in v10 — it shipped from v1 with no schema entry.

| Column | Type | Description |
|--------|------|-------------|
| `mut_type` | string | Two-letter mutation type (e.g., `CT`, `GA`) — note this differs from `rates_table.csv`'s `C>T` rendering. |
| `motif` | string | Trinucleotide sequence context. |
| `unpaired` | int | 1 if the site is in an unpaired (single-stranded) RNA region. |
| `nt_site_boundary` | int | The configured light-switch boundary for this `mut_type`; 0 for the eight types that have none. |
| `nt_site_before_boundary` | boolean | Which side of the boundary this row serves. The boundary site itself belongs to the **before** bucket (`site <= boundary`, `modules/lightswitch.py`). |
| `rate` | float | Estimated neutral mutation rate for this condition. Strictly positive; carries the same constant offset as `rates_table.csv` (see its notes). |
| `expected_count` | float | Predicted count for the training population, `exp(Xw) - 0.5`. **Can be non-positive**: this is the un-rescaled reference quantity, not what [#166](https://github.com/matsengrp/mat-pcp/issues/166) made strictly positive. 69 of 15,872 rows across 13 of 31 tables on `public_2026-08-06_v13`. It is `rate` that is strictly positive, and `rate` is what consumers read. |
| `residual` | float | Empirical-Bayes-shrunk residual variance for this condition. |

**Row arithmetic:** 4 boundary types (`AT`, `CG`, `GC`, `CT`) × 16 motifs × 2
unpaired × 2 boundary sides = 256, plus 8 non-boundary types × 16 motifs × 2
unpaired × 1 = 256.

### `glm/master_table_{era}.csv` (v10+)

Same 512-row schema and grid as `glm/master_table.csv`, fitted on one era's
clades only. Both eras' tables share the grid exactly, so they are comparable
cell by cell.

**Three tables, not one with an `era` column.** DASM2's
`TabularRatesNeutralModel` assigns `wt_to_mut_rates[wt][mut]` in a row loop, so
an unrecognized extra column would be read *last-row-wins, silently*. The pooled
`master_table.csv` is retained with its v9 meaning as the control arm of the
per-era comparison, not as backwards compatibility.

### `glm/era_fit_summary.csv` (v10+)

Which eras this tree's run fitted, and which it skipped.

| Column | Type | Description |
|--------|------|-------------|
| `era` | string | `pre_omicron` or `omicron`. **Every** era appears, fitted or not. |
| `fitted` | boolean | Whether a rate table was produced for this era. |
| `n_clades` | int | Clades in this era on this tree. |
| `clades` | string | `;`-joined clade labels, in Nextstrain order. |
| `source` | string | `refit` or `absent` (v13+). Where this era's model was **built** from. |
| `serving_model` | string | `own_era`, `pooled`, or empty for an era with no clades (v13+). Which model this era's clades are **served** by. A cutoff before `neutral_model_era_split_from` reads `pooled`; the full tree and later cutoffs read `own_era`. **Read this, not the presence of a per-era table**: the per-era tables are still built at a pooled cutoff, because `neutral_model_drift.csv` measures them. |
| `master_table` | string | Relative path to the era's master table, or empty if skipped. |
| `rates_table` | string | Relative path to the era's rates table, or empty if skipped. |

A per-cutoff copy lives at `glm/upto_{cutoff}/era_fit_summary.csv` (v13+), recording the same thing for that cutoff's own refit; its two path columns are relative to the tree root and carry the cutoff directory. `source` restates `fitted` exactly and takes only `refit` or `absent`: nothing is ever substituted, so no third value exists. What a cell is *served* by is `serving_model`, a separate column.

**Why this file exists.** An era with no clades on a tree is skipped — the GLM
cannot fit an empty partition, and single-era trees are normal (the test config's
three clades are all pre-Omicron; the BA.2/JN.1/XFG trees are single-era by
construction). But a skipped era leaves *no file*, which is indistinguishable
from an era that went missing through a wiring mistake. This records the absence
explicitly so it is auditable from the output tree alone.

On a single-era tree the era's tables are **byte-identical** to the pooled ones,
which `validate_test.py::validate_era_rate_tables` asserts.

### `windows/` expected counts use the pooled table

`window_expected_counts` reads `glm/master_table.csv`, **not** a per-era table.
The windowed path has no clade column to dispatch on (`subtree_counts.csv` and
`founder_muts.csv` key on `founder_id`, a bare node id), a per-window date label
is wrong exactly across the transition, and a per-founder label breaks the
shared-base-enumeration optimization. Since `T_window` divides out any constant
rate factor, only the split's *relative* structure leaks through — dominated by
G→T. Tracked as a follow-up.

## Node Dates (chronumental)

Time estimates for every node of the filtered tree, produced by the
`chronumental` rule and sanity-checked by the always-on `chronumental_qc` rule.
Added in Phase 1 of EPIC [#115](https://github.com/matsengrp/mat-pcp/issues/115).

### `mat/node_dates.tsv`

chronumental's `--dates_out`: an inferred date for every tip **and** internal
node of `mat/filtered_tree.nwk`.

| Column | Type | Description |
|--------|------|-------------|
| `strain` | string | Node identifier — a strain name for tips, an internal-node id (e.g. `node_123`) for internal nodes. Matches the `bte` `node.id` used downstream. |
| `predicted_date` | date | chronumental-inferred date (`YYYY-MM-DD`). |

**v12 moves every date in this file.** `chronumental_kwargs` gained
`--variance_dates 30` ([#146](https://github.com/matsengrp/mat-pcp/issues/146)),
which loosens the leaf-date likelihood from sd 0.3 d to sd 30 d and so stops the
fit buying leaf-date accuracy with inflated branch durations
([#145](https://github.com/matsengrp/mat-pcp/issues/145)). On
`public_2026-08-06`, the zero-mutation share of total branch-time drops from
45.9% to 1.4%, `length_cor` rises from 0.40 to 0.85, and the fitted clock moves
from 0.40x to 1.14x the 23.9 subs/yr nominal. What it spends is tip-residual
accuracy: the median absolute tip residual rises from 1 d to 10 d against the 30 d
gate, and the p95 to 35 d. **v11 and v12 node dates are not interchangeable**, and
neither are the `windows/` outputs derived from them. The root's own date barely
moves (2019-12-10 → 2019-12-11): the inflation this removes was interior to the
tree, not a displaced root.

### `mat/chronumental_timetree.nwk`

chronumental's `--tree_out`: the input tree rescaled so branch lengths are in
time, with the same topology and node labels as `mat/filtered_tree.nwk`.

### `mat/node_dates_qc.tsv`

Per-check pass/fail report from `chronumental_qc` (one row per check).

| Column | Type | Description |
|--------|------|-------------|
| `check` | string | See the two lists below. |
| `status` | string | `PASS`, `FAIL`, or `REPORT`. |
| `detail` | string | Measured numbers for the check. |

**Gating checks** (`PASS`/`FAIL`): `node_id_correspondence`, `time_monotonicity`,
`date_coverage`, `tip_residual`. The rule raises on any hard-invariant violation, and
on a `tip_residual` median above `chronumental_max_median_abs_tip_residual_days`.

**Report-only checks** (`REPORT`, added by
[#139](https://github.com/matsengrp/mat-pcp/issues/139)) — these validate the
*internal* node dates, which `modules/windowing.py` uses to bucket every branch into
a time window. They **gate nothing**: `status` is always `REPORT` and they cannot
fail a run. Thresholds are deferred to a follow-up, because gating on a distribution
nobody has characterised would fail production runs uninterpretably.

| `check` | measures |
|---|---|
| `branch_dt_vs_mutations` | Δt binned by branch mutation count, plus days/mutation against a nominal ~15.3 (order-of-magnitude only: the MAT is masked and branch-filtered, so the realized slope runs higher). Also reports the **aggregate** rate — Σ mutations / Σ branch-years, exact over the per-branch arrays rather than reconstructed from the ranged bins below — as a ratio to that nominal and to chronumental's own pre-fit root-to-tip estimate parsed from `log/chronumental.stdout`, plus the zero-mutation share of total branch-*time*. The days/mutation figure is the **incremental** slope between adjacent single-count bins, which cancels the zero-mutation intercept by construction and is therefore blind to the duration inflation confirmed in [#145](https://github.com/matsengrp/mat-pcp/issues/145); the aggregate is the statistic that sees it ([#146](https://github.com/matsengrp/mat-pcp/issues/146)). The per-bin **implied rate** is reported next to the per-bin medians, each with the bin's share of total branch-time (`0mut:0.00@45.9%t, 1mut:13.45@27.5%t, ...`): the median answers "how long is a branch with n mutations", the rate answers "what clock would that imply", and only the second is comparable to the nominal or to the aggregate. Both are kept because they answer different questions. When the stdout log is absent (it is a Snakemake `log:` entry, not a declared output) the detail says so and names the path it looked at, rather than silently omitting the comparison. |
| `zero_mut_leaf_predicted_dt` | Predicted Δt on zero-mutation leaf branches. **One-sided**: `time_monotonicity` is a hard gate already forcing Δt ≥ 0, so `frac<0` here is an *invariant rather than a measurement* and must not be quoted as a confirmed prediction. Read `min` instead: `EPS_DAYS = 1` admits a −1 day edge past that gate, and a 4-decimal fraction over 12 M observations hides up to ~600 negatives. |
| `zero_mut_leaf_vs_earliest_observed` | *Earliest observed* date among a parent's zero-mutation leaf children **minus** the parent's predicted date. Note this is the **opposite orientation** to `internal_date_vs_min_descendant_observed`: here a **negative** value is the anomaly. Also reports how many dated strains had no node in the tree and were excluded. |
| `root_date_plausible` | Root date against a deliberately wide window (2019-10-01 … 2020-02-29). A tripwire for a mis-scaled time axis. |
| `internal_date_vs_min_descendant_observed` | Predicted internal date minus the earliest observed descendant date. **Positive is the anomaly** (the ancestor postdates its earliest sample). Compares *inferred* against *observed*, so a violation is a three-way inconsistency between the inferred date, the topology and a collection date — and it is not independent of `tip_residual`: monotonicity forces `pred(ancestor) ≤ pred(tip)`, so a positive gap requires that tip's own residual to be at least as large. Quantifies downstream impact (how many internal nodes, hence branches, land in the wrong window) rather than testing the dating algorithm. |
| `root_to_tip_regression` | The slope of root-to-tip divergence on collection date, recomputed from the exact cloud in `node_dates_rtt.csv` and reported in subs/**year**, with `r` and the tip count. Compared against chronumental's own logged pre-fit slope as a ratio; the two regressions run over **different tip sets** (day-resolution tips here, every dated tip there), so they are expected to be close rather than equal and only a gap beyond `RTT_SLOPE_REL_TOL` (25%) is flagged. Exists because that pre-fit slope is the only *independent* reference the QC has — comparing the tree's implied rate against the *fitted* rate is near-identity under a learned clock (measured 1.027) — and until [#146](https://github.com/matsengrp/mat-pcp/issues/146) it was a single number with nothing behind it: one slope describes a tight line and a fan of recombinants equally well. Also reports chronumental's **fitted** clock with the step it was logged at, and its ratio to the pre-fit slope — pointedly *not* its ratio to the tree's implied aggregate rate, which is near-identity by construction (the Poisson term is stationary at `rate = 365 × Σmut / Σt`, so the fitted clock *is* the aggregate statistic) and would let a "ratio near 1" rule pass a 4.3x-inflated tree. As elsewhere, an absent stdout log is stated with the path, never silently dropped. |
| `internal_dt_to_closest_descendant` | Predicted Δt from an internal node to its **nearest descendant, both dates inferred** — so unlike the row above this *is* a test of the algorithm: given the topology it was handed, how much time does the fit put below each internal node? Equals min-over-*children* of the branch Δt, because monotonicity makes predicted dates nondecreasing along every path, so the nearest descendant is always an immediate child. Also reports how many zero-mutation branches are internal rather than terminal (0 on the v9 tree, so `zero_mut_leaf_predicted_dt` covers all of them). |

Because checks 6 and 8 use opposite sign conventions, `format_stats` prints **both**
`frac<0` and `frac>0`, and the two rows above additionally carry an explicit
`VIOLATING (<0)` / `VIOLATING (>0)` fraction and count. `frac<0 + frac>0` does not
sum to 1 — exact zeros are in neither. `tip_residual`'s detail also now reports its
**positive tail** (count, count beyond 30 d, and max), because the gate is a median
over ~17 M tips and cannot see a tail of any size; that tail is what check 8
re-expresses.

Why report-only rather than gating: `tip_residual` is the only pre-#139 check that
compares an inferred date to evidence, and it is aimed where there is least to
infer — tip collection dates are the priors chronumental is fit to. On
`gisaid-and-public_2026-04-22_v9` it reports `p95|res|=1.0d` over 16,979,190 tips
against a 30-day gate.

### `mat/node_dates_branch_dt.csv`

Long-form Δt distribution per mutation-count bin (#139). Binned rather than
per-branch: `node_dates_residuals.csv` is already 1.6 GB on the production tree, and
Δt in whole days is an integer, so a histogram gives **exact** medians and
percentiles at a few tens of kB.

| Column | Type | Description |
|--------|------|-------------|
| `mut_count_bin` | string | Mutation-count bin (`0`, `1`, …, `6-10`, `11-20`, `21-50`, `51+`). |
| `dt_days` | int | `date(child) − date(parent)` in whole days. |
| `count` | int | Number of branches in that bin with that Δt. |

### `mat/node_dates_branch_dt_summary.csv`

Wide-form per-bin summary of the same distributions — median, interquartile range and
p95 for branch Δt binned by branch length in mutations (#139). One row per
mutation-count bin plus a final `all` row.

Built from the *same* `DayHistogram` objects as `node_dates_branch_dt.csv`, so the two
files cannot disagree, and every statistic is **exact** rather than interpolated: Δt is
whole days and the histogram retains every observation. `iqr` is `p75 − p25` on those
same order statistics, not a separate estimate. The `all` row is the marginal of the
pooled data (via `DayHistogram.merge`), **not** an average of per-bin medians; the
script raises if its `n_branches` does not equal the number of branches with a defined
Δt, so a bin set that stopped partitioning them would fail rather than under-report.

| Column | Type | Description |
|--------|------|-------------|
| `mut_count_bin` | string | Mutation-count bin (`0`, `1`, …, `6-10`, `11-20`, `21-50`, `51+`), or `all` for the pooled row. |
| `n_branches` | int | Branches in the bin with a defined Δt. |
| `min`, `p05`, `p25`, `median`, `p75`, `p95`, `max` | int | Exact order statistics of Δt in whole days. |
| `iqr` | int | `p75 − p25`. |
| `mean` | float | Mean Δt in days, to 2 dp. |
| `frac_dt_zero` | float | Fraction of the bin with Δt exactly 0 — parent and child dated the same day. |
| `mutations` | int | Total mutations on the bin's branches. The **real** per-branch sum, so the ranged bins are as exact as the single-count ones. |
| `branch_years` | float | Total Δt in the bin, in years, to 1 dp. |
| `subs_per_year` | float | `mutations / branch_years` — the clock the bin implies. Empty when the bin spans zero total time. |

**The three rate columns decompose check 5's aggregate** ([#146](https://github.com/matsengrp/mat-pcp/issues/146)),
and they separate two stories a low aggregate could tell. If the fit were tracking
gradual evolution while letting saltational branches sit as Poisson outliers, the
ordinary low-count bins would land near the clock and the high-count bins far below
it. On the v11 trees the reverse holds: bins 1–5 climb 13.5 → 25.1 subs/yr, arriving
at the ~23.9 nominal; the >20-mutation bins run *above* it at 57.9 and 72.0, so the fit
**compresses** the jumps rather than stretching them into long outlier branches; and
the whole deficit is the zero-mutation bin — 5.77 M branches averaging 22.5 days,
holding 46% of the tree's elapsed time and contributing no mutations at all. Under
`--variance_dates 30` that same bin averages 0.24 days and the aggregate moves
9.47 → 27.25.

Two properties are load-bearing. `mutations` sums real per-branch counts rather than
bin midpoints — reconstructing this from the `mean` column instead moved the aggregate
9.47 → 9.59, small in itself but the ranged bins are precisely where the punctuation
lives, so a midpoint is least defensible exactly where it is most tempting. And the
zero-mutation bin is **reported, not dropped as undefined**: 0 subs/yr over 46% of the
tree's time is the finding, so omitting the row would delete the diagnosis. The `all`
row's three columns come from `implied_clock_summary` rather than from re-summing the
bins, so there is one source of truth for the number check 5 quotes; the unit test
asserts the bins sum back to it.

### `mat/node_dates_internal_checks.csv`

Long-form day distributions for the three internal-node checks that produce one
(#139), so a follow-up can choose thresholds from a distribution rather than a
summary line.

| Column | Type | Description |
|--------|------|-------------|
| `check` | string | `zero_mut_leaf_predicted_dt`, `zero_mut_leaf_vs_earliest_observed`, `internal_date_vs_min_descendant_observed`, or `internal_dt_to_closest_descendant`. |
| `days` | int | Signed day difference. Negative values are retained — for the latter two they are the informative direction. |
| `count` | int | Number of nodes with that value. |

### `mat/node_dates_rtt.csv`

The exact joint distribution of collection date and root-to-tip divergence over
day-resolution tips (#146) — the cloud behind chronumental's pre-fit clock estimate,
which chronumental itself computes and discards.

| Column | Type | Description |
|--------|------|-------------|
| `observed_date` | date | Metadata collection date (day resolution only, for the same reason as `node_dates_residuals.csv`: `filter_metadata` imputes month/year dates to a fabricated day, and a fabricated date must not enter a regression). |
| `rtt_mutations` | int | Mutations on the path from the root to that tip. The root's own mutation list is **excluded** — on a MAT it is the root's difference from the reference, not evolution inside the tree, and including it would offset every tip by the same constant. |
| `n_tips` | int | Tips in that `(date, divergence)` cell. |

**Binned, but not a summary.** Both axes are integers, so this *is* the joint
distribution: the regression in `root_to_tip_regression` and the rendered scatter are
identical to what the per-tip cloud would give. That is what lets a 17 M-tip figure
ship as a few tens of kB next to a `node_dates_residuals.csv` that is already 1.6 GB,
and it is asserted in `tests/test_node_date_qc.py` against an explicitly expanded
point array rather than left as a claim.

### `mat/node_dates_rtt_anchor.csv`

One row, holding the fitted date of the tree's root (#146). This is the origin of the
fitted-clock line on the scatter, and it is a sidecar rather than a column because it
is the one quantity that needs the **tree**: finding the root means loading the
newick, which `chronumental_qc` already does and `chronumental_rtt_plot` deliberately
does not (it reads a few tens of kB of histogram, not a 646 MB newick plus a 731 MB
dates file).

It cannot be read off chronumental's log either. chronumental prints a `root_date`
field on every progress line, but that is an internal parameterization, not the root's
date in days: the two [#146](https://github.com/matsengrp/mat-pcp/issues/146) sweep
runs whose fields read `-17.5946` and `-17.5023` wrote root dates `2019-12-10
04:41` and `2019-12-11 00:11` — 0.0923 apart in the field, 0.81 days apart in the
date. Read as days the field predicts 2.2 hours; read as years, 34 days. It is
neither, so decoding it would be a guess that lands near the right answer, which is
worse than not having it.

| Column | Type | Description |
|--------|------|-------------|
| `root_id` | str | The root node's id in the tree (matUtils names internal nodes `node_N`). |
| `root_fitted_date` | datetime | chronumental's predicted date for the root. **Empty** when check 7 found no parseable root date — written as a blank cell rather than by omitting the row, so a consumer distinguishes "the QC ran and the root had no date" from "no sidecar, the QC never ran". |
| `root_day_ordinal` | float | The same date as float days since the epoch, truncated to whole days to match the cloud's day-resolution axis. What the plot actually consumes. |

Cross-checked end-to-end by `validate_test.py::validate_root_to_tip_cloud`: the
sidecar's date must equal the one check 7 reports, and must not postdate the earliest
tip in the cloud. Same script writes both, but they are read by different audiences —
the sidecar by the plot, the report by a person — so a divergence would anchor the
model-implied line somewhere nobody can see, and the line would still look like a
line.

### `mat/node_dates_rtt_scatter.png`

Rendering of the above by the `chronumental_rtt_plot` rule (#146): divergence against
date, coloured by tips per cell on a log scale, with **three** lines.

1. The regression recomputed here, through the same
   `node_date_qc.weighted_linregress` that produced the number in
   `node_dates_qc.tsv`, so the figure and the report cannot disagree.
2. chronumental's own logged **pre-fit** slope, anchored at the cloud's centroid
   because chronumental logs its slope but not its intercept. A slope comparison
   only, and labelled as such.
3. chronumental's **fitted** clock, which unlike the other two is not a slope placed
   near the cloud for comparison but the model's own prediction:
   `rate × (date − root_fitted_date)`, drawn from zero divergence on the root's
   fitted date. That is exact under chronumental's parameterization rather than an
   approximation — a node's date is the root date plus the cumulative sum of the
   branch durations along its path, so those durations telescope and the per-branch
   Poisson expectation `rate × t` sums to `rate × (tip − root)` along any
   root-to-tip path. Anchoring at zero divergence is exact for the same reason
   `rtt_mutations` excludes the root's own mutation list.

**The gap between line 3 and the cloud is the finding, not a plotting artifact.** On
`public_2026-08-06_v11` the fitted clock (9.36 subs/yr) predicts **62** mutations at
the last collection date, where the cloud's own regression reads **247**: the fit
reproduces every leaf date to a median 0.01 d while under-predicting every leaf's
divergence ~4x, having parked the
missing time on interior branches that carry no mutations
([#145](https://github.com/matsengrp/mat-pcp/issues/145)). Note the root's fitted date
barely moves under any prior: 2019-12-10 for the shipped setting and the two milder
sweep arms, 2019-12-11 for `--variance_dates 30`, a total spread of one day on a
6.5-year axis. The inflation is in the interior, not in the root, which is why the
anchor is stable enough to compare arms against.

The fitted rate is read from the **last** logged progress line, and the step number is
reported with it: `step:0` carries the optimizer's starting value, which is the pre-fit
estimate after one update (39.16 against a pre-fit 40.36), so a first-match parse
returns a plausible-looking clock that agrees with its own starting point and is the
exact opposite of the finding. chronumental logs every `--log_every` steps and prints
no final-parameter line, so the last logged step is also not necessarily the last step
taken.

When either logged rate is unavailable, or the anchor is blank, the figure says so **on
its face**: a plot missing a comparison it never announces looks exactly like one where
the comparison agreed. A tree with no day-resolution tips gets a figure stating that
rather than a failure or a stale file.

Its own conda env (`workflow/envs/plot.yml`) rather than an addition to `default.yml`
or `bte.yml`: both are shared by many rules, and widening either changes its hash and
hands every rule using it a `software environment has changed` rerun trigger — on a
released tree, a full rebuild for a figure.

### `mat/node_dates_residuals.csv`

Per-tip comparison of predicted vs. observed collection date (day-resolution tips
only).

| Column | Type | Description |
|--------|------|-------------|
| `strain` | string | Tip strain name. |
| `predicted` | date | chronumental-inferred date. |
| `observed` | date | Metadata collection date. |
| `residual_days` | int | `predicted − observed` in days. |

## Sliding-Window Subtree Counts (windows/)

EPIC [#115](https://github.com/matsengrp/mat-pcp/issues/115) Phase 2
([#117](https://github.com/matsengrp/mat-pcp/issues/117)). The
`window_subtree_counts` rule buckets observed branch mutations into overlapping
time windows over the full dated tree. Windows are anchored at the end date
(`window_end_time`, default = latest node date) and tiled backwards in
`window_step`-day strides, so the most recent window is always the full
`window_size`; the oldest window may extend before the start date. Branch QC is
identical to the clade path (`count_mutations.py`). Counts are **coding only**;
per-window expected counts and `delta_fitness_ratio` are added by
`window_expected_counts` in `windows/fitness_trajectory.csv` (Phase 3, below).

### `windows/subtree_counts.csv`

One row per `(window_start, founder_id, nt_mutation)`; genes overlapping a site
are `;`-collapsed exactly as in `aggregated.csv`.

| Column | Type | Description |
|--------|------|-------------|
| `window_start` | date | Window start (`YYYY-MM-DD`). |
| `founder_id` | string | `bte` node id of the subtree founder. |
| `protein` | string | `;`-joined gene name(s) for the site (e.g. `ORF1a;ORF1ab`). |
| `nt_site` | int | 1-based nucleotide position. |
| `nt_mutation` | string | Nucleotide mutation (e.g. `C8782T`). |
| `aa_mutation` | string | `;`-joined per-protein amino-acid change(s). |
| `codon_change` | string | `;`-joined `orig>alt` codon(s). |
| `synonymous` | bool | `all()` over the collapsed genes' synonymy. |
| `count` | int | # subtree branches carrying exactly this mutation (shared across collapsed genes, not summed). |

### `windows/founder_muts.csv`

One row per `(founder_id, window_start)` subtree founder.

| Column | Type | Description |
|--------|------|-------------|
| `founder_id` | string | `bte` node id of the subtree founder. |
| `window_start` | date | Window start (`YYYY-MM-DD`). |
| `subtree_size` | int | # nodes in the subtree, including the founder. |
| `branches_with_mutations` | int | # subtree branches with ≥1 mutation. |
| `founder_nt_mutations` | string | Space-joined founder haplotype vs. reference (e.g. `C241T C3037T`); empty when the founder equals the reference. |

### `windows/fitness_trajectory.csv`

EPIC [#115](https://github.com/matsengrp/mat-pcp/issues/115) Phase 3
([#118](https://github.com/matsengrp/mat-pcp/issues/118)). The
`window_expected_counts` rule turns the per-window founders + actual counts into
a mutation × time-window fitness trajectory. For each window's subtree founder it
enumerates all possible coding mutations from the founder sequence and looks up
mat-pcp's GLM neutral rate for each mutation's founder-sequence context. Expected
counts use mat-pcp's own clade-path `evol_time` normalization (`rates.py`) applied
per window: `T = (observed synonymous count) / (rate summed over all possible
synonymous mutations)` and `expected(ID) = T × Σ_founders rate(context)`, so total
expected synonymous equals total observed synonymous by construction. Expected
counts come only from the GLM (no synonymous-average fallback). Coding only; ORF1a
is dropped in favor of ORF1ab (matching `aamut_fitness`). **Founder→reference
reversions** (a possible mutation whose destination is the reference base, arising
only at founder-mutated sites) are masked from both the expected enumeration and
the actual counts, mirroring the clade path's `to_nt == ref_nt` exclusion. A window
with **no observed synonymous mutations** cannot be calibrated (its `T` is
undefined) and is omitted, so this file may cover fewer windows than
`subtree_counts.csv`.

One row per `(window_start, ID)`, where `ID` is the amino-acid mutation identity
`<gene>-<wt_aa><aa_site><mut_aa>`.

| Column | Type | Description |
|--------|------|-------------|
| `window_start` | date | Window start (`YYYY-MM-DD`). |
| `ID` | string | Amino-acid mutation identity, `<gene>-<wt_aa><aa_site><mut_aa>` (e.g. `S-D614G`). |
| `gene` | string | Gene name (ORF1a folded into ORF1ab). |
| `aa_site` | int | Codon (amino-acid) site within the gene. |
| `aa_mutation` | string | Amino-acid change `<wt_aa><aa_site><mut_aa>`. |
| `wt_aa` | string | Founder (wild-type) amino acid. |
| `mut_aa` | string | Mutant amino acid (`*` = stop). |
| `synonymous` | bool | `wt_aa == mut_aa`. |
| `actual_count` | float | Observed count summed over the window's subtrees. |
| `expected_count` | float | GLM-predicted count, `rate × subtree_mut_count` summed over subtrees. Strictly positive since [#166](https://github.com/matsengrp/mat-pcp/issues/166). |
| `delta_fitness_ratio` | float | `log((actual_count + p) / (expected_count + p))`, natural log, pseudocount `p = fitness_pseudocount`. Synonymous mutations center near 0. |
