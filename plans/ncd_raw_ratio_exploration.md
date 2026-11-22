# Nucleocytoplasmic discordance (NCD) as the raw ratio: plan

Status 2026-11-22: plan only. No code is written and nothing is run. This document covers one score only: the
raw cytoplasm-to-nucleus ratio q = c / n with rule-based values for the special cases (§2). The parallel
analysis on the pseudo-count log ratio r = log2((c + 1) / (n + 1)) is run through step 6 and has its own
document, `plans/ncd_pseudo_ratio_exploration.md`, called the pseudo-count document below. Decided by the user
on 2026-11-22: the rules of the score (§2) and the scope (own gene list, steps 2R to 6R; §5). The points of §8
are open and are settled before the first code step. This document follows the maintenance rule of `CLAUDE.md`:
sections describe the latest state, the Log is append-only.

## 1. Purpose

The advisor named the plain cytoplasm-to-nucleus ratio as the NCD indicator on 2026-11-18 (pseudo-count
document, §1). The analysis so far used the pseudo-count log ratio, because one formula covers the pairs in
which one or both counts are zero. The raw ratio with rule-based values was a sensitivity version at first and
was dropped on 2026-11-18 without a run. The advisor wants to see it, so the user asked on 2026-11-22 for a
parallel set of analyses on the raw ratio.

Question of this analysis, the same as for the pseudo-count score: does the raw ratio, on genes selected from
the raw ratio itself, organise tumor cells into substates that have a spatial pattern and a biological meaning,
and are these substates linked to tumor stress?

What the comparison of the two scores should show (§6):

- Whether the two scores select the same genes.
- Whether the substates found with the pseudo-count score (EMT / matrix, Interferon, G2/M, their nuclear
  mirrors, the large labels that follow expression level) appear again, and whether the raw ratio adds one.
- Whether the link to stress is stronger, weaker or the same.

Scope: as in the pseudo-count document. Tumor cells with at least one nuclear transcript of the five carcinoma
samples (BC, OC, CC, LC, Prostate), compartment matrices of `processed_data/`, sample-corrected pooled analysis.
The substates need not match the substates of cytoplasmic expression cell by cell.

## 2. Score: raw ratio with rules

For gene g in cell i, c = cytoplasmic count and n = nuclear count (definitions and audit of the counts:
pseudo-count document, §2 and §10.8).

**Score (decided by the user, 2026-11-22):**

| Case | Condition | q |
|---|---|---|
| Both compartments | c > 0, n > 0 | min(c / n, 10) |
| No transcript | c = 0, n = 0 | 1 (rule: balanced, neutral) |
| Nucleus only | c = 0, n > 0 | 0 (this is c / n itself) |
| Cytoplasm only | c > 0, n = 0 | 10 (rule: the cap; c / n is not defined) |

- The cap is 10 (`CAP`). It is the value of a cytoplasm-only pair, and it also limits the pairs with both
  counts (12 against 1 scores 10), so that a cytoplasm-only pair has the largest value a pair can take.
- Sensitivity version: cap 5, same rules. It is run where the main version is run only if the user asks for it
  at that step; the minimum is the gene selection (step 2R), where it costs seconds.
- q above 1: the gene is more cytoplasmic in this cell. q below 1: more nuclear. Unit: a count ratio, not a
  logarithm.

The two scores on the same pairs:

| Case | c | n | q (this document) | r (pseudo-count document) |
|---|---|---|---|---|
| No transcript | 0 | 0 | 1 | 0 |
| Cytoplasm only | 1, 2, 3 | 0 | 10, 10, 10 | 1, 1.58, 2 |
| Nucleus only | 0 | 1, 2, 3 | 0, 0, 0 | -1, -1.58, -2 |
| Both | 2 | 2 | 1 | 0 |
| Both | 4 | 1 | 4 | 1.32 |
| Both | 1 | 4 | 0.25 | -1.32 |
| Both | 12 | 1 | 10 (capped) | 2.70 |

**Cells and genes of the analysis:** the same as for the pseudo-count score (decisions of 2026-11-18, pseudo-count
document §2 and §8). Cells: the 596,389 tumor cells with at least one nuclear transcript (BC 97,480, OC 155,852,
CC 212,479, LC 43,054, Prostate 87,524). Genes: the 4972 protein-coding panel genes. No Q20 filter. Leakage is
not considered.

## 3. Properties of the score to face

The numbers are from step 0 of the pseudo-count document (its §2 and §10.3; the 2967 filtered genes). They are
counts of pair types and do not depend on the score. The statements about q follow from the rules; they are
expectations, not results, and the steps below have to check them.

| Quantity | BC | OC | CC | LC | Prostate |
|---|---|---|---|---|---|
| Non-empty (gene, cell) pairs | 8.2 % | 11.4 % | 5.0 % | 25.4 % | 7.7 % |
| Of the non-empty pairs: cytoplasm only (q = 10) | 40 % | 40 % | 51 % | 43 % | 47 % |
| Of the non-empty pairs: nucleus only (q = 0) | 51 % | 49 % | 42 % | 35 % | 44 % |
| Of the non-empty pairs: both compartments (q = c / n) | 9 % | 11 % | 7 % | 22 % | 9 % |

- **Most values are set by a rule.** 75 to 95 % of all pairs are empty and score 1. Of the non-empty pairs,
  78 to 93 % score exactly 0 or 10. A true ratio c / n is computed for 7 to 22 % of the non-empty pairs only.
- **The score is not symmetric.** The nuclear side lies between 0 and 1, the cytoplasmic side between 1 and 10.
  A nucleus-only pair is 1 below the neutral value, a cytoplasm-only pair 9 above it. Variance, z-scores and
  principal components will therefore be driven by the cytoplasm-only pairs. A score matrix that is 1 nearly
  everywhere and 10 where a gene is detected in the cytoplasm alone is close to cytoplasmic detection of the
  gene. The checks against expression level (null, expression correlation of the enrichment) matter more here
  than for r.
- **The value does not grow with the evidence.** One cytoplasmic transcript against none scores 10, the same
  as ten against none and more than nine against one (9). 78 to 82 % of the non-empty pairs hold a single
  transcript (59 % in LC), and each of them scores 0 or 10.
- **Variance of q on detected cells.** On single-transcript cells the variance is 100 p (1 - p), with p the
  share of cytoplasm-only cells. It is largest for genes whose single transcripts fall half in each compartment
  and says nothing about differences between cells. The same holds for r (4 p (1 - p)), but there the cells
  with several transcripts add more. The ranking by variance may therefore favour genes with a cytoplasmic
  fraction near one half. Step 3R reports this.
- **Depth.** The share of pairs with both counts grows with depth (LC 22 %). As for r, the score is not free of
  depth, and both per-sample corrections (`zscore`, `depth`) are run.

## 4. Shared steps (0 and 1)

Steps 0 and 1 of the pseudo-count document do not depend on the score and are reused without a rerun.

| Step | What is reused | Where |
|---|---|---|
| 0, counts check | Pair types, detection rates, measurable genes (at least 200 cells with two or more transcripts in at least 3 of 5 samples) | `output/1_exploration/ncd/shared/0_counts/` |
| 1, gene filter | The 2967 genes in the top 3000 by mean count per cell in at least 3 of 5 samples | `output/1_exploration/ncd/shared/1_filter/` |

The distribution of q (in place of the distribution of r of step 0) is reported in step 2R.

## 5. Steps of this analysis

Each step mirrors a step of the pseudo-count document with q in place of r. Only the differences are stated
here; the procedure is in the sections named in the table. "R" marks the raw-ratio version of a step in the
text. The scripts carry the names of the pseudo-count scripts in the parallel folder: step 2R is
`code/1_exploration/2_ncd/raw_ratio/2_selection.py` and writes to `output/1_exploration/ncd/raw_ratio/2_selection/`,
and so on to `6_stress.py`. The helper modules and steps 0 and 1 are in `2_ncd/shared/`. Neither `raw_ratio/`
folder exists yet.

| Step | Content | Procedure mirrored (pseudo-count document) | Differences |
|---|---|---|---|
| 2R | Selection statistics on q and the gene ranking | §4.1, §4.2, §4.3 | Statistic: variance of q over the cells in which the gene is detected, within sample, aggregated 3 of 5 (the V-abs rule). Count-preserving null with 20 draws for the audit columns. Distribution of q by pair type. Cap 5 as a second ranking |
| 3R | Audit of the list | §4.5 | Adds: overlap with the pseudo-count V-abs 500, relation of the rank to the cytoplasmic fraction and to the detection rate, gene classes of the genes only in one list |
| 4R | Pooled embedding and clustering, corrections `zscore` and `depth`, each on the data, the null and two transcript halves | §5.1 to §5.4 | Score matrix: q, an empty pair is 1. Depth regression and z-score per gene within sample as for r. Clip at -10 and +10 after the z-score, unchanged |
| 5R | Resolution, annotation and figures under both corrections | §5.6 | Same annotation rule: every cluster is named by the gene class of its enriched genes; the flag "expression-level" where the enrichment follows the detection rate |
| 6R | Link of the labels to tumor stress under both corrections | §5.7 | Same rules (within-sample bootstrap, "reproducible within sample"); the reference labellings are reused, not recomputed |

Target list: the first 500 genes of the variance ranking on q, the same size as the primary list of the
pseudo-count analysis (reason there: the genes are the later prediction target, and weak genes make the
prediction harder).

Inherited decisions (user, dates in the pseudo-count document §8): both corrections run in parallel and the
choice between them stays open; the cell-wide lean to one compartment is not removed (advisor); the annotation
is independent of the cytoplasmic substates; every stage ships figures of the same kind as the earlier
analyses (UMAPs, tissue maps, heat maps), saved at 300 dpi.

## 6. Comparison of the two scores

Planned outputs, written after the steps they need:

| After step | Comparison |
|---|---|
| 3R | Overlap of the two 500-gene lists; rank against rank over the 2967 genes; gene classes of the genes in one list only |
| 4R | Sample effect, depth along the PCs, null structure and agreement of the transcript halves, next to the values of the pseudo-count score (its §10.9) |
| 5R | Agreement of the labels of the two scores cell by cell (contingency, adjusted Rand index), per correction; which programs appear under both scores |
| 6R | The stress-link table of step 6 with the raw-ratio labellings added to the four existing ones (pseudo-count `zscore` and `depth`, cytoplasmic expression, nuclear expression) |

The comparison is reported in this document. The pseudo-count document receives a pointer only.

## 7. Decisions and their rationale

| Decision | Value | Why | Alternatives considered |
|---|---|---|---|
| Raw ratio as a parallel analysis (user, 2026-11-22) | Analysed next to the pseudo-count score, in its own document | The advisor wants to see the plain ratio. The pseudo-count results stay as they are | Replacing the pseudo-count analysis; a sensitivity check inside the pseudo-count document |
| Rules of the score (user, 2026-11-22) | Empty pair 1, nucleus only 0, cytoplasm only 10, pairs with both counts capped at 10 | The values discussed on 2026-11-18. An empty pair is neutral. A cytoplasm-only pair has no defined ratio and takes the largest value. The cap on all pairs keeps that order | Cap 5 (kept as sensitivity version); cap set from the distribution of the finite ratios; cap on the cytoplasm-only pairs alone |
| Scope (user, 2026-11-22) | Own gene list from q, then steps 2R to 6R; steps 0 and 1 shared | The target genes are selected from the score itself in this project, and the overlap of the two lists is a result | The raw ratio on the existing V-abs 500 only (steps 4 to 6); both gene lists |
| Cells, genes, quality filter, leakage | As for the pseudo-count score | The two analyses differ in the score only, so every difference in the results is due to the score | |
| Corrections | `zscore` and `depth`, both, in parallel | The user keeps the correction open (2026-11-21) and runs later steps under both | |
| Order of work | One step at a time, each after review with the user | As for every NCD step | |
| Folders (user, 2026-11-22) | Code `code/1_exploration/2_ncd/raw_ratio/`, outputs `output/1_exploration/ncd/raw_ratio/`, next to `pseudo_ratio/` and `shared/` on both sides; same script and step-folder names as the pseudo-count analysis (`2_selection.py` to `6_stress.py`) | The two analyses are parallel and explicit, and what does not depend on the score exists once | Separate top-level folders per score |

## 8. Open points

To be settled with the user before the step named. A default is proposed for each; none is decided.

| Point | Default proposed | Before step |
|---|---|---|
| Which rankings are built | The variance ranking (V-abs rule) only; the null statistics are computed as audit columns, no separate V-null or M list | 2R |
| Where the cap 5 version runs | Step 2R and the overlap of the lists in 3R only | 2R |
| Lists in step 4R | The 500 list only (the pseudo-count analysis also ran the first 1000 and a union; neither added a solid substate) | 4R |
| Scale that enters the correction and the embedding | q as defined. A logarithm is not defined at q = 0 and would need a further rule | 4R |
| Where step 4R runs | HGCC, as step 4 (the user submits and pulls) | 4R |
| How the shared helpers take the score | The functions of `2_ncd/shared/` that compute or read a score get the score as an argument (`pseudo_ratio` or `raw_ratio`), with the present behaviour as default, so the pseudo-count scripts and outputs are not changed | 2R |

## 9. Rules of work

- One step at a time. A step is not implemented before the results of the previous step are reviewed with the
  user and the user agrees to go on.
- Where a heavy step runs (local or HGCC) is asked before the run.
- Every script has a `--quick` mode; a quick run is a development check, and its folder is deleted afterwards.
- Every figure is saved at 300 dpi.
- The scripts, outputs and results of the pseudo-count analysis are not changed by this analysis.

## 10. Results

None yet. One subsection per step (2R to 6R) and one for the comparison of §6 are added as the steps are run.

## Log

- 2026-11-22: document created. The advisor wants to see the raw ratio c / n, which was dropped on 2026-11-18
  without a run. Decided by the user: rules of the score (empty pair 1, nucleus only 0, cytoplasm only 10, cap 10
  on all pairs, cap 5 as sensitivity version); scope (own gene list from the raw ratio, steps 2R to 6R in
  parallel to the pseudo-count analysis, steps 0 and 1 shared). The plan document of the pseudo-count analysis
  was renamed to `plans/ncd_pseudo_ratio_exploration.md`. No code, no results.
- 2026-11-22 (folders, user's request): code and outputs of the two analyses are organised in parallel.
  `code/1_exploration/2_ncd/` and `output/1_exploration/ncd/` each have `shared/` (steps 0 and 1, the matrix audit,
  the helper modules), `pseudo_ratio/` and `raw_ratio/`. The folder point of §8 is decided (§7); §8 keeps the
  point how the shared helpers take the score. The raw-ratio scripts use the file names of the pseudo-count
  scripts. No raw-ratio code or folder exists yet.
