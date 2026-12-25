# NCD substates of tumor cells and their link to stress, gene and cell baseline: plan

Status (2026-12-16): plan only; not started, on hold. The gene-baseline task (`ncd_module_gene_baseline.md`) is
concluded (its section 14). The advisor does not want this task for now: he first wants to understand why the
patterns of the raw-ratio analysis are not recovered later (`ncd_diagnosis.md`; other frameworks are
recorded in `subcellular_framework_brainstorm.md`). This task starts only after
the user's go-ahead. The first version of the analysis is the technical
record in `ncd_module_exploration_archive.md`.

Maintenance rule: the sections hold the latest status and decisions only; the history is in the Log.

Principle (user, 2026-12-04): steps and results are described in full technical detail; the analysis itself is
kept lean, without sophisticated checks or side analyses beyond what a result needs. The procedures of the steps
are those of `ncd_module_gene_baseline.md` (its section 5), with the changes named here; they are written out in
this document when the task starts.

## 1. Question

The same as in the gene-baseline task, for each sample on its own: do tumor cells fall into substates by their
NCD, do the substates form patterns on the tissue, and do they differ with tumor stress? Here the cell-wide
lean is removed from the score first.

## 2. Why this is a separate task

- With the gene baseline alone, a score that sums many genes is mostly the cell-wide lean: whether the
  transcripts of a cell as a whole lie more in the cytoplasm or more in the nucleus. The lean follows the
  nucleus share of the cell area (Spearman about -0.8 in single cells).
- A baseline per cell removes the lean. The score then says whether a gene group is more cytoplasmic than the
  other genes of the same cell.
- The risk is overcorrection: if part of the lean is biology of interest (for example a cell-wide change of
  export under stress), this correction removes it together with the geometry. How much of the lean is biology
  is unknown.
- So neither baseline is preferred. The two tasks run in parallel form, and a comparison follows when both are
  complete (section 7).

## 3. Samples, cells, unit

As in the gene-baseline task: BC, OC and CC, each on its own; all tumor cells with at least one nuclear
transcript (97,480 / 155,852 / 212,479); no active cells; the single cell as unit, never pooled with its
neighbours, also not in a check; the 4972 protein-coding genes.

## 4. The NCD score

- Baseline of a gene: its usual cytoplasmic share in the tumor cells of the sample.
- Baseline of a cell: one shift per cell, fitted so that the residuals of the cell sum to zero over all genes.
- Residual of a gene in a cell: the cytoplasmic transcripts observed minus the number expected from both
  baselines. Score of a gene group: the residuals summed over its genes, in the same two forms as in the
  gene-baseline task (z for the clustering, delta as the reported score).

Consequences:

- The score over all genes is zero in every cell by construction. The lean is kept as a separate column (the
  cell shift) and reported beside every result.
- The correction assumes the lean shifts every gene by the same amount. If genes respond differently to cell
  geometry, a part of the geometry stays in the scores. The nucleus share is therefore reported per substate
  and per program here as well.

## 5. Gene groups

The same features as in the gene-baseline task (user, 2026-12-04): the 46 primary curated programs of the
pathway analysis, all genes of a program with sign +1. Data-driven modules are not used; their identification
is a later exploratory step, described in `ncd_module_gene_baseline.md` (its section 9). It may be worth
repeating in this task, because modules can differ once the lean is removed, but only on the user's decision
and after the steps below.

## 6. Steps

The same steps as in the gene-baseline task, with new scripts, each after the user's go-ahead:

| Step | What it does | State |
|---|---|---|
| 0 Baseline | gene baselines and cell shifts per sample | to do |
| 1 Scores | score of every program in every tumor cell; agreement between transcript halves; relation to the cell shift and the nucleus share | to do |
| 2 Substates | 2a embedding and clustering per sample on three feature sets (pooled program score, program score with equal weight per gene, single genes; HGCC), 2b selection of the clustering and annotation (UMAP, tissue maps, heat map substates x programs, cell characteristics) | to do |
| 3 Stress | substates and scores against the 26 stress axes and 10 composites | to do |
| 4 Summary | one figure per sample; what the samples share | to do |

Checks: the same few as in the gene-baseline task (agreement between transcript halves, intervals from
resampling tissue blocks), including the standing single-gene check (single genes as features, in single
cells). Substates are annotated by NCD: the programs with the largest shift, with direction; the cell shift
and the nucleus share are shown beside each substate.

## 7. Comparison of the two tasks (after both)

A step of its own, planned when both are complete: the same cells labelled under both baselines (agreement of
the substates), the stress links under both, and which signals survive the removal of the lean.

## 8. Shared with the gene-baseline task

Cells, genes, program list, stress table, the helper module in `code/3_ncd/module/shared/`, and
the figure styles. Code of this task: `code/3_ncd/module/cell_baseline/`; output:
`output/3_ncd/module/cell_baseline/`.

## 9. Decisions

| Date | Decision | By |
|---|---|---|
| 2026-12-04 | The cell baseline is a separate task, after the gene baseline; it may overcorrect; neither is preferred | user and advisor |
| 2026-12-04 | Same framing as the gene-baseline task: clustering, the 46 primary curated programs scored in single cells, no pooling of cells, single-gene check, all tumor cells, new scripts; no module search in the sequence | user |
| 2026-12-04 | Full technical detail in steps and results; no unnecessary sophisticated checks | user |

## 10. Results

None yet.

## Log

- 2026-12-04: document created at the split of `ncd_module_exploration.md` (now the archive) into two tasks.
- 2026-12-04: revised with the gene-baseline document after the user's questions (no pooling of cells, modules
  not filtered, annotation by NCD, corrected principle on technical detail).
- 2026-12-04: the module search is removed from the sequence (user); features are the 46 curated programs; steps
  renumbered 0 to 4.
- 2026-12-04: step 2 follows the gene-baseline task: three feature sets, split into 2a (HGCC) and 2b (local).
- 2026-12-05: gene-baseline step 2b (selection run): the substates are bands of the lean and, beyond the lean, a
  program score of one cell repeats with a correlation of 0.02 to 0.14 between transcript halves (median
  program 0.04 to 0.07; `ncd_module_gene_baseline.md`, 13.4). This is what this task will work with once the lean is removed.
- 2026-12-05: the gene-baseline task is concluded (`ncd_module_gene_baseline.md`, section 14): its substates are
  levels of the cell-wide lean, no program is confirmed beyond the lean, and the links to stress are cell
  geometry. This task inherits its steps (0 to 4), the three feature sets, `shared/residual_utils.py` and the
  stress comparison of its step 3. The substates from cytoplasmic expression are not used here either (user).
- 2026-12-06: on hold (user). The user checks with the advisor before this task proceeds or any candidate of
  `subcellular_framework_brainstorm.md` is implemented. If the task runs, the gene classes of candidate F3 of
  that document could be one more feature set.
- 2026-12-16: the advisor does not want this task for now. He first asks why the patterns of the raw-ratio
  analysis are not recovered later (diagnosis and diagnostic check now in `ncd_diagnosis.md`). The task stays on hold.
- 2026-12-25: project folder reorganised around NCD (user). `code/1_exploration/` is now `code/3_ncd/` and `output/1_exploration/` is now `output/3_ncd/`, one subfolder per analysis; the paths in this document are updated, the earlier Log entries keep the paths of their time. Old-to-new path map: `plans/README.md`.
