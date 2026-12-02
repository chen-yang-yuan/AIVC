# Nucleocytoplasmic discordance (NCD) as the raw ratio: plan

Status 2026-11-23: all steps of the analysis are run and audited by Claude: 2R (gene selection: statistics and
the three candidate lists), 3R (audit of the three lists), 4R (pooled embedding and clustering under both
corrections, with its review), 5R (resolution, annotation and figures under both corrections) and 6R (link of
the labels to tumor stress under both corrections). Chosen by the user on 2026-11-22: the V-null list, first
500 genes (`ncd_ratio_utils.TARGET_LISTS["raw_ratio"]`). The two per-sample corrections (`zscore`, `depth`) are
parallel approaches: both are carried through every step and neither is preferred.

This document covers one score only: the raw cytoplasm-to-nucleus ratio q = c / n with rule-based values for
the special cases, analysed on its log2 scale L (§2). The analysis on the pseudo-count log ratio
r = log2((c + 1) / (n + 1)) is run through step 6 and has its own document,
`plans/ncd_pseudo_ratio_exploration.md`, called the pseudo-count document below. The two analyses are parallel:
same cells, same gene filter, same steps and code; they differ in the score and in the chosen gene list. The
substates of the two scores are not compared with each other (user, 2026-11-22; §9).

Where to find what: the score in §2, its properties in §3, the gene filter in §4, the exact procedure of the
gene selection in §5 (how steps 2R and 3R were run and what they wrote: §5.7), of the embedding in §6.1 to §6.4,
of the annotation in §6.5 and of the stress link in §6.6, the code in §7, the steps, their state and their
outputs in §8, the decisions and their reasons in §9, the open points in §10, the results in §11. This document
is written to be read alone; where it names the pseudo-count document, that is the source of a shared rule and
not needed to follow the text. It follows the maintenance rule of `CLAUDE.md`: sections describe the latest
state, the Log is append-only.

## 1. Purpose

The advisor named the plain cytoplasm-to-nucleus ratio as the NCD indicator on 2026-11-18: it is the most direct
indicator of the balance between the two compartments, it drops the abundance of the gene, and it is easier to
judge whether NCD is feasible on a ratio than on a model residual (the first NCD analysis, a binomial residual
with cell-level terms, was judged wrong because those terms may be biology). The analysis first used the
pseudo-count log ratio, because one formula covers the pairs in which one or both counts are zero. The raw ratio
with rule-based values was a sensitivity version at first and was dropped on 2026-11-18 without a run. The
advisor wants to see it, so the user asked on 2026-11-22 for a parallel set of analyses on the raw ratio.

Question of this analysis, the same as for the pseudo-count score: does the raw ratio, on genes selected from
the raw ratio itself, organise tumor cells into substates that have a spatial pattern and a biological meaning,
and are these substates linked to tumor stress? The answer of the analysis is summarised at the top of §11.

Relation to the pseudo-count analysis: the two are kept parallel and each is read on its own. Their gene lists
differ (V-null here, V-abs there; 368 of 500 genes in common), so a difference between their substates could not
be assigned to the score. The agreement of the substates of the two scores is therefore not examined (user,
2026-11-22). What is reported about the relation is descriptive and belongs to the gene selection: how the
score behaves against r (§3) and how the gene lists overlap (§11.1, §11.2).

Scope: the same as for the pseudo-count analysis. Tumor cells with at least one nuclear transcript of the five carcinoma
samples (BC, OC, CC, LC, Prostate), compartment matrices of `processed_data/`, sample-corrected pooled analysis.
The substates need not match the substates of cytoplasmic expression cell by cell.

## 2. Score: raw ratio with rules

For gene g in cell i, c = cytoplasmic count and n = nuclear count. Both come from the compartment matrices of
`data/<sample>/processed_data/` (tumor cells x panel genes): a transcript assigned to the cell is nuclear if the
10x flag `overlaps_nucleus` is 1 and cytoplasmic if it is 0. All decoded transcripts are counted (no Q20
filter). The matrices were audited on 2026-11-18 (`shared/check_upstream.py`, output
`output/1_exploration/ncd/shared/upstream_check/`): rebuilt independently from `raw_data/transcripts.parquet`,
no entry differs in any of the five samples.

**Raw ratio (decided by the user, 2026-11-22):**

| Case | Condition | q |
|---|---|---|
| Both compartments | c > 0, n > 0 | min(c / n, 10) |
| No transcript | c = 0, n = 0 | 1 (rule: balanced, neutral) |
| Nucleus only | c = 0, n > 0 | 0 (this is c / n itself) |
| Cytoplasm only | c > 0, n = 0 | 10 (rule: the cap; c / n is not defined) |

- The cap is 10 (`CAP`). It is the value of a cytoplasm-only pair, and it also limits the pairs with both
  counts (12 against 1 scores 10), so that a cytoplasm-only pair has the largest value a pair can take.
- q above 1: the gene is more cytoplasmic in this cell. q below 1: more nuclear. Unit: a count ratio.
- q is the quantity that is reported and shown to the advisor.

**Score of the analysis: the log2 of the raw ratio (decided by the user, 2026-11-22):**

    L = log2 q, with q = 0 replaced by 1 / cap

| Case | Condition | L (cap 10) |
|---|---|---|
| Both compartments | c > 0, n > 0 | log2(c / n), limited to -3.32 and +3.32 |
| No transcript | c = 0, n = 0 | 0 |
| Nucleus only | c = 0, n > 0 | -3.32 (rule: the floor 1 / cap, the mirror of the cap) |
| Cytoplasm only | c > 0, n = 0 | +3.32 |

- L is what the selection statistics, the per-sample correction and the embedding use. Reason: q is not
  symmetric around its neutral value (the nuclear side lies in 0 to 1, the cytoplasmic side in 1 to 10), and the
  linear per-sample correction does not repair that; on the log scale swapping c and n flips the sign (§3.3).
- Positive L: more cytoplasmic. Negative L: more nuclear. Unit: log2 of a count ratio, as for r, so the two
  scores are on the same scale and differ in the pseudocount only (r) against the rules (L).
- Sensitivity version: cap 5 (L between -2.32 and +2.32), same rules. It is run for the rankings of step 2R and
  their overlap with the main version, and not beyond (user, 2026-11-22; §9).

The two scores on the same pairs:

| Case | c | n | q | L (this document) | r (pseudo-count document) |
|---|---|---|---|---|---|
| No transcript | 0 | 0 | 1 | 0 | 0 |
| Cytoplasm only | 1, 2, 3 | 0 | 10, 10, 10 | 3.32, 3.32, 3.32 | 1, 1.58, 2 |
| Nucleus only | 0 | 1, 2, 3 | 0, 0, 0 | -3.32, -3.32, -3.32 | -1, -1.58, -2 |
| Both | 2 | 2 | 1 | 0 | 0 |
| Both | 4 | 1 | 4 | 2 | 1.32 |
| Both | 1 | 4 | 0.25 | -2 | -1.32 |
| Both | 12 | 1 | 10 (capped) | 3.32 | 2.70 |

**Cells and genes of the analysis:** the same as for the pseudo-count score (decided by the user on 2026-11-18;
`ncd_ratio_utils.load_counts` applies both rules).

| Rule | Value | Reason |
|---|---|---|
| Cells | Tumor cells (`cell_type_merged == "Malignant cell"`) with at least one nuclear transcript over all panel genes: 596,389 (BC 97,480, OC 155,852, CC 212,479, LC 43,054, Prostate 87,524) | A cell with zero nuclear transcripts has n = 0 for every gene, so every detected gene would take the cytoplasm-only value: a segmentation artefact. 2.7 to 8.3 % of the tumor cells per sample are removed |
| Genes | The 4972 protein-coding genes of the 5001 panel genes (Ensembl biotype, `data/_utils/gene_biotype.csv`) | For a coding RNA the cytoplasmic share is what is available for translation. Long non-coding RNAs are mostly held in the nucleus as a fixed property of the gene |
| Quality filter | None | The low-quality share is the same in both compartments, so it does not shift the balance; a filter would remove 10 to 17 % of the transcripts of already sparse scores |
| Leakage | Not considered | All transcripts of a tumor cell are treated as its own |

## 3. Properties of the score, next to the pseudo-count score

Discussed with the user on 2026-11-22, before any code. The pair shares are from the shared step 0
(`shared/0_counts/`; the 2967 filtered genes) and were reproduced by step 2R (§11.1); they are counts of pair
types and do not depend on the score. The statements about q follow from the rules of §2. They were written as
expectations before any run; what the data showed is in §11.

| Quantity | BC | OC | CC | LC | Prostate |
|---|---|---|---|---|---|
| Non-empty (gene, cell) pairs | 8.2 % | 11.4 % | 5.0 % | 25.4 % | 7.7 % |
| Of the non-empty pairs: cytoplasm only (q = 10) | 40 % | 40 % | 51 % | 43 % | 47 % |
| Of the non-empty pairs: nucleus only (q = 0) | 51 % | 49 % | 42 % | 35 % | 44 % |
| Of the non-empty pairs: both compartments (q = c / n) | 9 % | 11 % | 7 % | 22 % | 9 % |

The same pairs under the two scores, with the pairs that show the differences (L as defined in §2).

| c | n | q | L | r (pseudo-count) | Remark |
|---|---|---|---|---|---|
| 0 | 0 | 1 | 0 | 0 | Empty pair, neutral in every version |
| 1 | 0 | 10 | +3.32 | +1 | One transcript: the largest value of q and L |
| 3 | 0 | 10 | +3.32 | +2 | r grows with the count, q does not |
| 0 | 1 | 0 | -3.32 | -1 | |
| 1 | 1 | 1 | 0 | 0 | One more nuclear transcript moves q from 10 to 1 |
| 2 | 1 | 2 | +1 | +0.58 | Same ratio as the next row |
| 20 | 10 | 2 | +1 | +0.93 | q and L do not depend on the level; r approaches log2(c / n) |
| 9 | 1 | 9 | +3.17 | +2.32 | Scores below a single cytoplasmic transcript under q and L |
| 1 | 9 | 0.11 | -3.17 | -2.32 | q: 0.89 below neutral, against 8 above for the row before |
| 12 | 1 | 10 (capped) | +3.32 | +2.70 | |

### 3.1 Does the raw ratio remove the expression level?

Only in part.

- **Pairs with both counts: yes.** 2 against 1 and 20 against 10 both give q = 2. The pseudo-count score gives
  0.58 and 0.93: the pseudocount shrinks low-count pairs towards 0, and r approaches log2(c / n) as the counts
  grow. For these pairs q is free of abundance and of depth.
- **These pairs are 7 to 22 % of the non-empty pairs.** For the others the level enters in two ways.
  (1) Detection: an empty pair is 1 (as it is 0 for r), so the score differs from the neutral value only where
  the gene is detected. (2) Which rule applies: the chance that one compartment is empty falls with the number of
  transcripts of the pair, so the values 0 and 10 are mostly low-count pairs. 78 to 82 % of the non-empty pairs
  hold a single transcript (59 % in LC), and each of them scores 0 or 10.
- **The direction is opposite to r.** r is small at low counts and grows with the evidence. q is most extreme at
  the lowest counts and moderate at high counts. Neither score is free of the expression level; they carry it
  differently.
- **Consequence for the gene ranking (step 2R).** On the cells that detect a gene with one transcript, the
  variance of L is 44 p (1 - p) (two values, +3.32 and -3.32), with p the share of cytoplasm-only cells; for q
  it is 100 p (1 - p). It is largest for genes whose single transcripts fall half in each compartment and says
  nothing about differences between cells. The same holds for r (4 p (1 - p)), but there the cells with several
  transcripts lie further out and add more; under L they lie further in. The variance ranking on L may therefore
  prefer sparsely detected genes with a cytoplasmic fraction near one half, the opposite of the pseudo-count
  list, whose first 500 genes are the better detected ones. Step 3R reports the relation of the rank to the
  detection rate and to the cytoplasmic fraction. For this reason the ranking rule is not fixed in advance:
  three lists are built (plain variance, variance above the count-preserving null, mean score) and the audit of
  step 3R chooses one (user, 2026-11-22; §5). Outcome: the expectation held, and V-null was chosen (§11).

### 3.2 Advantages and costs of the raw ratio

Advantages:

- It is the quantity the advisor named and is read without a formula: 2 means twice as many transcripts in the
  cytoplasm as in the nucleus.
- No pseudocount. For pairs with both counts the value does not depend on abundance or on depth, so genes of
  different expression and samples of different depth (LC has about three times the depth) are comparable there.
- No shrinkage: a strong imbalance is not pulled towards the neutral value.

Costs:

- Most values are set by a rule. 75 to 95 % of all pairs are empty and score 1; of the non-empty pairs, 78 to
  93 % score exactly 0 or 10. A true ratio is computed for 7 to 22 % of the non-empty pairs.
- No weighting by evidence. One cytoplasmic transcript against none scores 10, the same as ten against none
  and more than nine against one.
- A jump: (1, 0) scores 10 and (1, 1) scores 1.
- The neutral value 1 and the cap are as much a choice as the pseudocount of r.

Where the advantages hold: at large counts. Per cell and gene these are rare (1 to 2 % of the non-empty pairs
have five or more transcripts, 7 % in LC). After summing the counts over groups of cells (clusters, tissue
neighbourhoods) they are the rule, and the ratio of summed counts needs no rule-based value. This is noted as
an option and is not planned.

### 3.3 Asymmetry, and the transformation before selection and embedding

- **q is not symmetric.** The nuclear side lies between 0 and 1, the cytoplasmic side between 1 and 10. A
  nucleus-only pair is 1 below the neutral value, a cytoplasm-only pair 9 above it.
- **The per-sample correction does not repair this.** The z-score per gene (with or without the depth
  regression) is linear. In the variance and in the principal components a cytoplasm-only pair weighs 81 times
  as much as a nucleus-only pair. On untransformed q the embedding would mostly follow which genes are detected
  in the cytoplasm alone, close to cytoplasmic detection, and nucleus-shifted states (the "nuclear" mirror
  clusters of the pseudo-count analysis) could hardly appear.
- **A transformation is needed, and it is the plain logarithm.** For expression the usual transformation is
  log(1 + x), because expression has its baseline at 0. A ratio has its neutral point at 1 and is symmetric
  around it on the multiplicative scale (2 and 1/2 are equally far), so the transformation is log2 q.
  log2(q + 1) does not help: 0, 1 and 10 become 0, 1 and 3.46, still 1 against 2.46 from the neutral value.
- **log2 q needs one more rule,** because q = 0 for a nucleus-only pair: the floor 1 / cap, the mirror
  of the cap. The log-scale score is then

      L = log2 q, with q = 0 replaced by 1 / cap

  With cap 10: empty pair 0, cytoplasm only +3.32, nucleus only -3.32, both counts log2(c / n) limited to
  -3.32 and +3.32. L is symmetric: swapping c and n flips the sign. q stays as defined in §2 and is what is
  reported; L is used for the selection statistics, the per-sample correction and the embedding.
- **The pseudo-count score has no such step,** because the logarithm is part of its definition
  (r = log2((c + 1) / (n + 1))) and swapping c and n flips the sign. Before the embedding r is only corrected
  within each sample (z-score per gene, with or without the depth regression) and clipped.
- **What remains different between L and r.** L has no shrinkage and no weighting by evidence: a single
  transcript scores 3.32, more than nine against one (3.17). r gives a single transcript 1 and nine against one
  2.32. The two scores therefore differ in the weight of the single-transcript pairs relative to the pairs with
  several transcripts. Since 78 to 82 % of the non-empty pairs are single transcripts, for which both scores are
  a signed detection up to a factor, the two embeddings may be close. The difference should show in the gene
  list (§3.1) and in how much the well-measured pairs contribute. The embeddings of the two scores are not
  compared (§1).

Status: decided by the user on 2026-11-22. The analysis runs on L (definition in §2); the form with the floor
1 / cap was Claude's proposal.

### 3.4 Depth and the two per-sample corrections

Question of the user (2026-11-22): are the two corrections of the pseudo-count analysis, `zscore` and `depth`,
still relevant for this score? Both are.

- **`zscore`** (per gene, within sample) is needed for any score. It removes the differences between samples in
  the balance and the spread of a gene (tissue, section, segmentation) before pooling.
- **`depth`** (per gene, the residual of a regression on log10 depth before the z-score) stays relevant for one of
  the two reasons that held for r. Depth entered r through (a) detection: a deeper cell has more non-empty
  pairs, so more of its scores differ from 0; and (b) the pseudocount: the size of r grows with the counts. For
  L, (a) is unchanged, since an empty pair is 0 and a detected pair is not. (b) is reversed: single transcripts
  score +3.32 or -3.32 and pairs with both counts lie further in, so the size of L falls with the counts. Since
  78 to 82 % of the non-empty pairs are single transcripts, (a) is the larger part, and a depth trend per gene is
  expected for L as well. LC, with about three times the depth of the other samples, is where it matters most.
- **Whether the regression changes the result is decided by the data,** as for r. There, under `zscore`, a
  principal component followed depth (0.33 against 0.05) and the null embedding separated the samples (1.75
  against 1.10 times chance); under `depth` neither. The review of step 4R reports the same measures for L.
  Outcome (§11.3): under `zscore` a principal component follows depth (0.41) and the null embedding keeps a
  sample effect (1.50 times chance); under `depth` 0.04 and 1.07.
- Running both keeps the two analyses comparable correction by correction and follows the user's standing
  decision that the correction is open and later steps run under both.

Decided by the user (2026-11-22): both corrections, in parallel, through steps 4R to 6R, as in the pseudo-count
analysis (§6).

## 4. Gene filter (shared steps 0 and 1)

Steps 0 and 1 do not depend on the score. They were run once (2026-11-18) and are shared by the two analyses.
Scripts `code/1_exploration/2_ncd/shared/0_counts.py` and `1_filter.py`.

| Step | What is reused | Where |
|---|---|---|
| 0, counts check | Pair types, detection rates, measurable genes (at least 200 cells with two or more transcripts in at least 3 of 5 samples) | `output/1_exploration/ncd/shared/0_counts/` |
| 1, gene filter | The 2967 genes in the top 3000 by mean count per cell in at least 3 of 5 samples | `output/1_exploration/ncd/shared/1_filter/` |

The gene universe is the 4972 protein-coding panel genes. A gene is kept if it is among the 3000 genes with the
largest mean count per cell (cytoplasmic + nuclear) in at least 3 of 5 samples: 2967 genes
(`shared/1_filter/filtered_genes.npy`, panel order, read with `ncd_ratio_utils.load_filtered_genes`). Leakage is
not considered. A gene is called measurable if it has at least 200 cells with two or more transcripts in at
least 3 of 5 samples (2436 of the 4972 genes, all of them among the 2967).

Reasons for the rules (user, 2026-11-18):

- **Measure.** The filter asks whether tumor cells express the gene at all, so it ranks by the mean count per
  cell within the sample.
- **N = 3000.** The filter only has to remove genes with too little data; the ranking of step 2R does the
  selecting. 3000 keeps every measurable gene; a stricter N only deletes genes from the lists.
- **3 of 5 samples,** in the filter and in every list. The analysis looks for substates shared by the samples;
  a gene expressed or variable in one or two tumors cannot support one.
- **200 cells with two or more transcripts.** Single-transcript cells carry no information on variation
  (§5.2). 200 is a round minimum fixed before step 0 and not tuned.

The distribution of q and L is reported in step 2R (§11.1).

## 5. Target gene list (steps 2R and 3R)

Three candidate lists were built from L on the 2967 filtered genes (step 2R, `raw_ratio/2_selection.py`): V-null
and V-abs by variation of L across cells, M by the mean of L. An audit compared them (step 3R,
`raw_ratio/3_audit.py`). **The target list is V-null; its first 500 genes are the primary list** (user,
2026-11-22). The rules are those of the pseudo-count analysis, applied to L; they are written out here so that
this document can be read alone.

### 5.1 Rules common to the three lists

- **Within sample.** Every statistic is computed within one sample. Nothing is computed on the pooled cells.
- **Detected cells only.** Every statistic of a gene uses only the tumor cells in which the gene is detected
  (c + n of at least 1). An empty pair scores 0 whatever the gene does; over all cells every statistic would
  mostly measure the detection rate.
- **Aggregation over samples.** In each sample the eligible genes are ranked by the statistic of the list
  (rank 1 = largest). The rank of a gene over the samples is its third-best within-sample rank (`entry_K`). The
  list of size n is the n genes with the smallest `entry_K`. This is the same as: a gene qualifies in a sample
  if it is in that sample's top K, it is selected if it qualifies in at least 3 of 5 samples, and K is set so
  that the list has n genes. Genes with the same `entry_K` are ordered by the median of the statistic over the
  samples (larger first).
- **Direction.** No list is restricted to one direction. The direction of a gene is an annotation:
  cytoplasmic if the median over samples of its centred mean score (§5.2) is above 0, nuclear otherwise.

### 5.2 Statistics per sample and gene

Computed by `ncd_ratio_utils.pair_stats` with the raw score selected (`ncd_ratio_utils.use_score("raw_ratio")`),
written to `2_selection/gene_stats.csv`. For one gene in one sample, over the D cells in which it is detected,
with L the score of the gene in each of these cells. The columns keep the names of the pseudo-count table, in
which "r" stands for the score; here the score is L.

| Column | Definition |
|---|---|
| `cells_detected`, `detection_rate` | D, and D / number of tumor cells |
| `cells_ge2` | Cells with two or more transcripts of the gene (c + n of at least 2) |
| `cytoplasmic_fraction` | p = sum of c / sum of (c + n) over the cells |
| `mean_r` | Mean of L |
| `mean_r_centred` | `mean_r` minus the median of `mean_r` over the 2967 genes in the sample |
| `var_r` | Variance of L (mean of L squared minus squared mean) |
| `null_var_mean`, `null_var_sd` | Mean and SD of the variance of L over 20 draws of the null (below) |
| `excess` | `var_r` / `null_var_mean` |
| `z` | (`var_r` - `null_var_mean`) / `null_var_sd` |
| `excess_t2` | Variance of L on the cells with exactly two transcripts of the gene, divided by the exact binomial variance for two transcripts with the gene's cytoplasmic fraction on these cells. Reported only with at least 200 such cells. A check, not used for any ranking. It does not depend on the score: both scores give three values to these pairs (two in the cytoplasm, one each, two in the nucleus), symmetric around 0, so the ratio is the same number as in the pseudo-count table |

**The count-preserving null** (`ncd_ratio_utils.null_counts`). Every (cell, gene) pair keeps its total
t = c + n. The t transcripts are reassigned to the compartments at random: c* is drawn from Binomial(t, p) with
p the cytoplasmic fraction of the gene in the sample, and n* = t - c*. The null has the same sparsity and the
same abundance as the data and lets cells differ in nothing. 20 draws per sample (`N_NULL`), random seed 0
(`SEED`).

Properties that follow:

- Cells with one transcript of the gene carry no information on variation. Their score is +3.32 or -3.32, the
  variance of a two-valued score is fixed by its mean, and it is the same in the data and in the null.
  Differences between cells show only where a gene has two or more transcripts in a cell (18 to 22 % of the
  non-empty pairs, 41 % in LC). This is why `cells_ge2` is required for V-null.
- Under L the single-transcript cells set most of the variance (44 p (1 - p), §3.1), and the pairs with several
  transcripts lie inside the range. The plain variance therefore says little about differences between cells,
  and the excess over the null is small in size (§11.1).
- A gene also exceeds the null when the whole cell leans to one compartment. The cell-wide lean is not removed
  (advisor: the cell-level terms may be biology and not a confounder).

### 5.3 Definition of the three lists

| | V-null (the target list) | V-abs | M |
|---|---|---|---|
| Idea | Variation above what counting alone gives | Plain variation: the most variable genes | Constant lean to one compartment |
| Statistic in a sample | `excess` | `var_r` | Absolute value of `mean_r_centred` |
| Genes ranked in a sample | Only genes with `cells_ge2` of at least 200 and `z` of at least 3 in that sample | All 2967 | All 2967 |
| Extra condition | None | None | The 3 or more samples in which the gene qualifies must agree on the sign of `mean_r_centred` |
| Aggregation | §5.1 | §5.1 | §5.1 |
| Genes that can be ranked | 2104 | 2967 | 2965 |

Constants: `Z_MIN` = 3, `MIN_CELLS_GE2` = 200, `N_NULL` = 20. The rankings are computed by
`ncd_ratio_utils.entry_ranks` and written to `2_selection/gene_summary.csv` (`entry_K_*`, `rank_*`); the first
1000 genes of each are `list_v_null.csv`, `list_v_abs.csv` and `list_m.csv`.

Notes on each list:

- **V-null.** Qualification is on evidence (z), the rank is on the size of the excess. Genes that are not
  measurable cannot enter. Every one of its first 500 genes is measurable.
- **V-abs.** A cell with one transcript scores +3.32 or -3.32, so the variance of a gene is highest when its
  single transcripts split half and half, whether or not cells differ. Under L nothing outweighs this, and the
  list is filled with sparsely detected genes of balanced fraction (§11.1).
- **M.** The mean is centred within the sample because the overall balance differs by sample (median mean of
  L: BC -0.56, OC -0.39, CC +0.18, LC +0.32, Prostate -0.04).

**Sensitivity to the cap** (step 2R only; user, 2026-11-22). The statistics and the three rankings are computed
a second time with cap 5 (`CAP_CHECK`; L between -2.32 and +2.32), with a separate random stream so that the
main results do not depend on it. Reported: the genes shared by the lists with cap 5 and cap 10 at sizes 250 to
1000, and the rank correlation (`cap_check.csv`).

**Relation to the pseudo-count lists** (descriptive). For every pair of a list of this analysis and a list of
the pseudo-count analysis: the genes shared at sizes 250 to 1000 and the Spearman correlation of the ranks over
the genes ranked under both scores (`overlap_pseudo.csv`).

### 5.4 Size of the list

| List | Size | Constant | Use |
|---|---|---|---|
| Primary | First 500 genes of the ranking | `LIST_SIZE` | The target genes of the analysis and of the later prediction |
| Ranked pool | First 1000 | `LIST_SIZE_POOL` | Written to the list files; the audit reports the first 1000 next to the first 500 |

The size is that of the pseudo-count analysis (user, 2026-11-18): the selected genes are the later prediction
target, and more genes, above all weakly informative ones, make the prediction harder; the gene statistics give
no natural cut. Step 4R runs on the primary list only; no nested larger list and no union of lists (user,
2026-11-22).

### 5.5 Audit of the lists (step 3R)

Run after step 2R and before any embedding (`raw_ratio/3_audit.py`, output `3_audit/`), at the size of the
primary list. Question: which list is the most plausible biologically? All three lists are candidates and none
is preferred in advance (user, 2026-11-22); the judgement is on gene content first, not on a single number.

Gene sets:

- The three lists (first 500 each), their first 1000, and the genes shared by each pair of lists.
- Reference: the target list of the pseudo-count analysis (its V-abs first 500, the genes of its substates);
  the 634 target genes of the cytoplasmic analysis; all filtered genes.
- V-null is the list closest to that reference, so three more sets split the two: in both, only in V-null,
  only in the pseudo-count list.

| Aspect | Exact procedure |
|---|---|
| Overlap | Genes shared by the lists at sizes 500 and 1000; genes of each list in the pseudo-count V-abs list of the same size; median rank of the genes of each list in the pseudo-count V-abs ranking |
| Gene content | Number of genes of each curated program (`subtype_utils.CURATED_PROGRAMS`), hallmark set (`hallmark_pathways_filtered.gmt`) and of the surface and secreted annotation in each gene set; one-sided hypergeometric test against the 2967 filtered genes, not corrected for the number of groups; the gene names per list |
| Direction and expression | Direction, detection rate, cytoplasmic fraction per gene set |
| Reproducibility across samples | Spearman over genes of the within-sample statistic between each pair of samples (10 pairs); number of samples in which a listed gene is in the top K |
| Stability across cells | The cells of every sample are split in two random halves. The statistics of §5.2 are recomputed in each half (with 100 instead of 200 cells with two or more transcripts), the lists rebuilt per half over the five samples, and compared with each other and with the full list |
| Reliability of the per-cell score | For every pair with two or more transcripts, each transcript is assigned to half A or half B with probability 0.5 and L is computed in each half. Per gene and sample: Pearson correlation of the two half-scores over these pairs (at least 200 pairs); median over samples. Reference: the same on 5 draws of the null. The reference is slightly below 0, not exactly 0, because the two halves share the total of the pair |
| Dependence on expression | Within each sample the genes are put in 10 bins of the detection rate and the statistic is replaced by its percentile within the bin; the lists are rebuilt from these percentiles by the rule of §5.1. Reported: how many genes of the list remain |

Surface and secreted genes are annotated by gene-name patterns written in the script (`SURFACE`, `SECRETED`,
the patterns of the pseudo-count audit; 133 and 63 of the filtered genes; the annotation of every gene is in
`3_audit/gene_audit.csv`). This is a proxy: no atlas annotation is in the repo, and a few matches are not
surface or secreted proteins in the strict sense (for example CD68).

Claude wrote the audit with a recommendation; the user decided (§5.6). The script writes the target list of
the entry `ncd_ratio_utils.TARGET_LISTS["raw_ratio"]`; with an empty entry it writes none.

### 5.6 The chosen list

V-null, first 500 genes (decided by the user on 2026-11-22 on the audit; reasons in §9, evidence in §11.2).
Recorded in `ncd_ratio_utils.TARGET_LISTS["raw_ratio"]`. Files: `3_audit/target_genes.csv` (the first 1000 genes
of the V-null ranking with their statistics; the flag `in_primary_list` marks the first 500) and
`3_audit/target_genes.npy` (the 1000 gene names in the order of the ranking). After
`ncd_ratio_utils.use_score("raw_ratio")`, `ncd_ratio_utils.load_target_genes("primary")` returns the 500 genes.
There is no union list for this score.

The pseudo-count analysis chose V-abs. The rule differs because the scores differ: under r the plain variance
grows with the counts and V-abs held the more plausible genes; under L it ranks counting noise (§3.1, §11.1).
The two target lists share 368 of 500 genes.

### 5.7 Execution and output of steps 2R and 3R

Both steps run locally in `AIVC-env`, each from `code/1_exploration/2_ncd/raw_ratio/`, after the shared steps 0
and 1. Random seed 0. Each run empties its output folder first and writes a log to `raw_ratio/logs/`.

| Step | Command | Time | Reads | Writes |
|---|---|---|---|---|
| 2R | `python 2_selection.py` | 8 min | The count matrices; `shared/1_filter/filtered_genes.npy`; for the overlap, the pseudo-count rankings (`pseudo_ratio/2_selection/gene_summary.csv`) | `output/1_exploration/ncd/raw_ratio/2_selection/` |
| 3R | `python 3_audit.py` | 5 min | The count matrices; `2_selection/` of this analysis; as references the pseudo-count ranking and the 634 genes of the cytoplasmic analysis | `output/1_exploration/ncd/raw_ratio/3_audit/` |

`--quick` runs either script on 20,000 random cells per sample and writes to `<step>_quick/` (a development
check; the folder is deleted afterwards). In the tables, the columns named `*_r` hold the statistics of L.

Files of `2_selection/`:

| File | Content |
|---|---|
| `summary.txt` | All tables of the step as text. Read first |
| `gene_stats.csv` | Per sample and gene: the statistics of §5.2 |
| `gene_summary.csv` | Per gene: medians over the samples, number of samples in which it qualifies, `entry_K_*` and `rank_*` under the three rules, direction |
| `list_v_null.csv`, `list_v_abs.csv`, `list_m.csv` | The first 1000 genes of each ranking |
| `list_overlap.csv` | Genes shared by the three lists at sizes 250 to 1000, and with the 634 genes of the cytoplasmic analysis |
| `groups_in_lists.csv` | Number of genes of each gene group (curated programs, hallmark sets) in each list at sizes 500 and 1000 |
| `score_distribution.csv` | Non-empty pairs by type and by value of L; q and L on the pairs with both counts |
| `cap_check.csv` | The rankings with cap 5 against cap 10: shared genes and rank correlation |
| `overlap_pseudo.csv` | Genes shared with the pseudo-count lists, rank correlations |
| `selection_overview.png`, `score_overview.png` | The statistics and lists; the distribution of the score |

Files of `3_audit/`:

| File | Content |
|---|---|
| `summary.txt` | All tables of the audit as text. Read first |
| `set_profile.csv` | One row per gene set (the three lists, their first 1000, the pairwise shared genes, the split of V-null against the pseudo-count list, the references): direction, detection, cytoplasmic fraction, variance and excess, overlap with the references, surface and secreted genes, reliability, stability |
| `overlap.csv` | Shared genes of the lists and with the references |
| `groups.csv` | Programs, hallmark sets, surface and secreted genes per list, with the hypergeometric p value and the gene names |
| `reproducibility.csv` | Agreement of the within-sample statistics between samples |
| `stability.csv`, `half_stats.csv` | The lists rebuilt on two random halves of the cells; the statistics of the halves |
| `expression_dependence.csv` | Genes of each list that remain after ranking within bins of the detection rate |
| `gene_audit.csv` | Per gene: statistics, ranks under the three rules, list membership, surface and secreted annotation, reliability of the per-cell score |
| `genes_v_null.csv`, `genes_v_abs.csv`, `genes_m.csv` | The three lists, ranked, with their statistics |
| `target_genes.csv`, `target_genes.npy` | The chosen list (§5.6): the first 1000 genes of the V-null ranking; the first 500 are the primary list |
| `audit_overview.png` | The comparison of the three lists in one figure |

Results: §11.1 (step 2R) and §11.2 (step 3R).

## 6. Substates: embedding, clustering, annotation and the stress link (steps 4R to 6R)

Step 4R embeds and clusters the cells on L, pooled over the five samples after a correction within each sample.
It was run on HGCC by the user and reviewed locally on 2026-11-22 (results in §11.3). Step 5R annotates the
clusters under both corrections (run locally on 2026-11-23, results in §11.4). Step 6R links the labels to tumor
stress under both corrections (run locally on 2026-11-23, results in §11.5). Each step mirrors the step of the
pseudo-count analysis with the same number.

### 6.1 Procedure of step 4R

Script `raw_ratio/4_embedding.py`; the correction is `ncd_ratio_utils.correct_within_sample`.

**Input.** The cells of the analysis (§2, 596,389 cells; all of them, no further cell filter) and the 500 genes
of the primary list (§5.6). The score matrix of a sample is cells x genes with L of every pair; an empty pair
is 0.

**Correction within each sample, per gene.** Two versions. They are parallel approaches: both are run with the
same outputs, neither is preferred, and both go on to steps 5R and 6R (user, 2026-11-22; why both are relevant for L:
§3.4).

| Step | `zscore` | `depth` |
|---|---|---|
| 1. Regress out depth: residual of the least-squares fit of L on an intercept and log10(depth + 1), over the cells of the sample | no | yes |
| 2. z-score: subtract the mean over the cells of the sample, divide by the SD (n - 1 in the denominator) | yes | yes |
| 3. Clip at -10 and +10 | yes | yes |

- Depth of a cell = all its transcripts (c + n) over the 4972 protein-coding genes, not only the genes of the
  list.
- After step 2 every gene has mean 0 and SD 1 in every sample. This removes the differences between samples
  in the balance of a gene and in its spread, before pooling.
- Step 3 touches rarely detected genes: their few non-zero scores lie far from the mean.
- Nothing else is removed at cell level. The cell-wide lean to one compartment stays in the data (advisor) and
  is reported.

**Pooled.** The five corrected matrices are stacked. Then, with the parameters of the cytoplasmic and of the
pseudo-count analysis:

| Step | Setting | Constant |
|---|---|---|
| PCA | 50 components, arpack solver | `N_COMPS_PCA` |
| Neighbours | 30 nearest neighbours on the first 30 PCs | `N_NEIGHBORS`, `N_PCS` |
| UMAP | scanpy defaults, on the neighbour graph (data and null runs) | |
| Clusters | Louvain on the neighbour graph at resolutions 0.5, 0.8, 1.0, 1.2, 1.5 (Leiden if the `louvain` package is missing on HGCC; `summary.txt` says which) | `RES_GRID` |

Random seed 0 everywhere. No resolution is chosen in this step; the choice belongs to the annotation of step 5R.

**Checks written by every task** (`checks.csv`, `summary.txt`): Spearman of PC1 to PC10 with the cell covariates
(log depth, nuclear share of the cell's transcripts, nucleus share of the cell area, cell area, detected genes
of the list), pooled and per sample; share of the variance of each PC between samples; share of a cell's
neighbours from its own sample against the sample's share of the cells; the correction itself (share of clipped
scores; mean, SD and slope on depth after clipping).

### 6.2 List, corrections and runs: 8 tasks

| Factor | Values |
|---|---|
| Gene list | `primary` (V-null first 500) |
| Correction | `zscore`, `depth` |
| Run | `data`, `null`, `half_a`, `half_b` |

1 x 2 x 4 = 8 tasks. Task ids: 0 to 3 `zscore`, 4 to 7 `depth`, each in the order data, null, half_a, half_b
(`python 4_embedding.py --status` prints the table). The pseudo-count step had 24 tasks because it ran three
gene lists: the primary list and two checks (the first 1000 genes, and the union of its V-abs and V-null
lists). Those checks added no solid substate there, and this analysis runs the chosen list only (user,
2026-11-22; `ncd_ratio_utils.LISTS_BY_SCORE`). Corrections and runs are the same.

| Run | Counts | Question |
|---|---|---|
| `data` | Observed | The result |
| `null` | One draw of the count-preserving null of §5.2: every pair keeps its total, the transcripts are reassigned with the gene's cytoplasmic fraction in the sample | Is the structure more than abundance and counting? |
| `half_a`, `half_b` | Every transcript of a pair goes to half A with probability 0.5, otherwise to half B; the two halves sum to the data | Do the clusters repeat on independent transcripts of the same cells? No UMAP |

Every run goes through the whole procedure of §6.1 by itself (own correction, own PCA, own clusters). The cell
covariates (depth, nuclear share) are always those of the observed cell.

### 6.3 Execution and output

Heavy part on HGCC: SLURM array `raw_ratio/4_embedding.sh`, 8 tasks, 16 CPUs and 64 GB each, time limit 12 h. Run
on 2026-11-22: 24 to 52 min per task. The user submits and pulls; the commands, as used and for a rerun, are
also in the header of `4_embedding.sh` and in `code/1_exploration/README.md`:

| # | Where | Command |
|---|---|---|
| 1 | Local, repo root | `make push` |
| 2 | HGCC | `cd ~/hulab/projects/AIVC && git pull` |
| 3 | Local, repo root | `make ncd-raw-push-dry`, then `make ncd-raw-push` (sends `shared/1_filter/filtered_genes.npy` and `raw_ratio/3_audit/target_genes.npy`) |
| 4 | HGCC | `cd ~/hulab/projects/AIVC/code/1_exploration/2_ncd/raw_ratio && sbatch 4_embedding.sh` |
| 5 | HGCC | `squeue -u $USER`; `tail logs/ncd_raw_4_embedding_<job>_<task>.out` |
| 6 | HGCC | `conda activate preprocessing-env && python3 4_embedding.py --status` |
| 7 | HGCC, if a task failed | `sbatch --array=<ids> 4_embedding.sh` (complete tasks are skipped) |
| 8 | Local, repo root | `make ncd-raw-pull-dry`, then `make ncd-raw-pull` (1.6 GB into `output/1_exploration/ncd/raw_ratio/4_embedding/`) |
| 9 | Local, `code/1_exploration/2_ncd/raw_ratio/` | `python 4_review.py` (AIVC-env, 40 s) |

A complete task is skipped by a second submission (`--force` recomputes it). The pull keeps local files that
are newer than the HGCC copy.

Output per task, `4_embedding/primary/<correction>/<run>/`:

| File | Content |
|---|---|
| `cells.csv.gz` | Per cell: sample, id, coordinates, areas, depth, nuclear share of counts, detected genes of the list, UMAP, cluster at each resolution |
| `pca.npy`, `pca_variance.csv` | The PCs (order of `cells.csv.gz`), variance explained |
| `gene_scaling.csv` | Per sample and gene: mean and SD of L (columns `mean_r`, `sd_r`), slope on depth, detection rate |
| `cluster_gene_means.csv.gz` | Per resolution, cluster and gene: mean corrected score, mean L (column `mean_r`), detection rate |
| `cluster_sizes.csv` | Clusters by sample, with the median covariates |
| `checks.csv`, `summary.txt` | The checks of §6.1; `summary.txt` is written last and marks the task as complete |
| `connectivities.npz` | The neighbour graph (data runs) |

Review, local: `raw_ratio/4_review.py` with `shared/review_utils.py` reads these files and writes
`4_embedding/review/`:

| Folder | Content |
|---|---|
| `review/summary.txt` | All tables as text |
| `review/comparison/` | `comparison.csv` (one row per correction), `by_resolution.csv`, `list_agreement.csv` (agreement of the clusters of the two corrections), `overview.png`, `umap_primary_<correction>.png` (data and null by sample, cluster, depth, nuclear share) |
| `review/sample_effect/` | `sample_effect.csv` (per correction and sample), `sample_umap_data.png`, `sample_umap_null.png`, `sample_clusters.png` |
| `review/biology/` | `biology.csv` (one row per correction), `biology_by_resolution.csv`, `substates.csv` (one row per cluster), `cluster_markers_specific.csv`, `biology_substates.png`, `biology_markers_primary_<correction>.png` |

The figures of the review are diagnostic. The annotated figures (tissue maps, marker plots) are made in step 5R
under both corrections.

### 6.4 Review of step 4R: what is reported

Everything is read at resolution 1.0 (`REF_RES`), with the other resolutions in `by_resolution.csv` and
`biology_by_resolution.csv`. The review describes the embedding under each correction with the same measures.
It does not choose between the corrections, and it does not choose a list (there is one).

**Part 1, the two corrections side by side.**

| Aspect | Measure |
|---|---|
| Sample effect | Share of a cell's neighbours from its own sample, divided by the sample's share of the cells (1 = perfect mixing), data and null; Cramér's V of cluster and sample |
| Depth and geometry | Largest Spearman of PC1 to PC10 with depth and with the nuclear share of counts; share of the variance of depth and of the nuclear share that lies between clusters |
| More than counting | Variance explained by the first 30 PCs and by PC1, data against null; number of leading PCs more than 10 % above the null; clusters of the null and their agreement with the data |
| Repeatable | Adjusted Rand index (ARI) of the clusters of half A and half B |
| Agreement of the corrections | ARI of the clusters of the data between `zscore` and `depth` |
| Spatial pattern | Share of a cell's 10 nearest tumor cells in the tissue that are in its cluster, divided by the share expected from the cluster sizes; data against null |

**Part 2, sample effect per sample.** UMAPs with one sample in colour over the others, the same number of cells
per sample, for the data and for the null; the over-representation of each sample in each cluster; per sample
the neighbour ratio of part 1, the number of distinct samples among a cell's graph neighbours, and the share of
its cells in clusters where the sample is over-represented more than 3 times.

**Part 3, biology of the clusters.** All from the cluster means of the score:

1. Specific markers. The median over the genes of a cluster's mean corrected score is its general lean; the
   remainder per gene is the specific shift. Markers are the 30 genes with the largest positive remainder
   (shifted to the cytoplasm in this cluster) and the 30 with the largest negative one (shifted to the nucleus).
2. Expression or localisation. Per marker the detection rate in the cluster against all cells, and the mean
   score among the cells that detect the gene, cluster against all cells (minus the cluster's median of this
   difference). An empty pair scores 0, so expression alone moves a mean score. A description on the
   uncorrected score, not a test.
3. Gene classes. Hallmark sets, curated programs, GO BP and Reactome sets (`data/_utils/`), surface and
   secreted genes (name-based, `3_audit/gene_audit.csv`); a class is tested if at least 5 of its genes are in
   the list (110 classes). Hypergeometric test of the 30 markers against the 500 genes of the list, both
   directions, at least 4 markers in the class. Benjamini-Hochberg within one clustering, over clusters x 2
   directions x classes; q below 0.01. The class of a cluster in a direction is the one with the smallest p.
4. Type. Uniform shift share U = (general lean)² / (mean over the genes of the squared mean corrected score):
   near 1 if all genes shift together, near 0 if few genes shift. Lean band: U of 0.4 or more. Class-marked
   substate: U below 0.4 and a class. Unmarked: neither. These types belong to this review; step 5R names the
   clusters by the gene class of their enriched genes.
5. Quality per cluster: best Jaccard overlap with a cluster of half A, half B and the null; samples that
   contribute at least half their expected share; same-cluster tissue neighbours over chance. Solid substate:
   class-marked, Jaccard 0.3 or more with both halves, below 0.1 with the null, 3 or more samples.
6. Control: the clusters of the null go through 1 to 4. Sensitivity: the types at every resolution.

The thresholds (30 markers, 4 hits, q 0.01, Jaccard 0.3 and 0.1, 3 samples, U 0.4) are those of the pseudo-count
review and are not tuned here. Limits: markers come from cluster means, not from a test per cell; the halves
carry half the transcripts, so their overlap understates repeatability.

### 6.5 Step 5R: resolution, annotation and figures under both corrections

Requested by the user on 2026-11-23: the annotation runs for V-null 500 under `zscore` and under `depth` in
parallel, with a resolution selection, an initial run, an audit and a fine-tuned run, and with labels based on
the functional category of the genes enriched in a cluster. No correction is chosen. The annotation is
self-contained: it does not have to reproduce the cytoplasmic substates, and the labels of the pseudo-count
analysis are not read.

Script `raw_ratio/5_annotation.py` with `shared/annotation_utils.py`, local, about 3 min (`python
5_annotation.py` from `raw_ratio/`, AIVC-env; `--correction zscore` or `depth` runs one correction only). It
reads the task folders of step 4R and recomputes the corrected score of every cell from the local counts. This
recomputation is checked against the cluster means of step 4R (the script stops at a difference above 0.001;
found: 5e-5). Nothing is re-clustered: the clusters at the five stored resolutions are used.

| Step | Content | Rule |
|---|---|---|
| 1. Resolution sweep | Per resolution: clusters by type, distinct gene classes, clusters repeated on both transcript halves, clusters the null also shows, solid clusters, ARI of the halves, Cramér's V with sample, spatial ratio | Markers, classes, Jaccard overlaps and thresholds of §6.4; the types are those of row 3. Solid: class-marked, Jaccard 0.3 or more with both halves, below 0.1 with the null, 3 or more samples. Suggested resolution: the smallest one with the most distinct classes among solid clusters. The value used is set in `CONFIG` after the audit |
| 2. Cluster table | Size, samples, covariates, specific markers in both directions, classes, type, quality | Markers: the 30 genes with the largest specific shift per direction (§6.4, part 3). Classes: the 110 classes and the test of §6.4 (hypergeometric against the 500 genes, at least 4 hits, Benjamini-Hochberg over the clusters of the resolution, both directions and all classes, q below 0.01) |
| 3. Annotation | Automatic label per cluster, then the reviewed labels of `CONFIG`; clusters with the same label merge | One rule for every cluster: the best gene class of its specific markers and the direction of the markers that carry it (shifted to the cytoplasm or to the nucleus); without a class "Unmarked". The uniform shift share U of §6.4 is reported and decides no label. Flag: `expression_rho`, the Spearman correlation over the 500 genes of the specific shift with the detection rate of the gene in all cells; at 0.6 or more in absolute value the cluster "follows expression level". Types: follows expression level; else class-marked; else unmarked. Confidence of an automatic label: high = solid; review = also in the null (Jaccard 0.1 or more), or fewer than 2 samples, or Jaccard with a half below 0.1; medium = other class-marked. A label set in `CONFIG` has the confidence "reviewed" |
| 4. Labels | The measures of step 2 for the merged labels | Markers and classes are computed anew on the mean score of the label's cells, with the Benjamini-Hochberg correction over the labels, so a q value of a label can differ from that of its cluster. Jaccard with the halves and the null: best over all five resolutions, because a merged label may match a coarser cluster. Also: share of a cell's graph neighbours with its own label over chance; silhouette on the 30 PCs (30,000 cells) |
| 5. Class scores | Per cell the mean corrected score over the genes of a class, z-scored over the cells; mean per label | Classes: the curated programs, surface and secreted genes, and every class found for a cluster or label |
| 6. Characteristics | Depth, nuclear share of the transcripts, cell area, nucleus share of the area, detected genes; distance to the nearest non-tumor cell (tumor boundary; "Unknown" cells do not count), immune cell and fibroblast | Medians per label |
| 7. Cytoplasmic substates | Cross-table, ARI and AMI with the pooled sample-corrected cytoplasmic expression labels of the same cells | Reported only; not a criterion and not used for the labels |
| Side by side | One table of measures for the two corrections, the two label tables, the correspondence of the two label sets | Described; no recommendation |

Workflow. Initial run with `CONFIG = {"res": None, "manual_labels": {}}` for both corrections (resolution from
the sweep rule, automatic labels). Audit by Claude of the tables at every resolution and of the figures; the
resolution and the label of every cluster are written into `CONFIG` with dated reasons. Refined run with the
same script. The user labels nothing by hand.

Why the flag. The cell-wide lean stays in the data, and the correction centres every gene over the cells, not
every cell over its genes. An empty pair has L = 0, so the mean of L of a frequently detected gene moves most
with the lean of the cell and a rarely detected gene stays near 0. In a cluster made by the lean, the genes
that are "enriched" after the cluster's median is removed are therefore the frequently detected ones (or, in a
nucleus-leaning cluster, the rarely detected ones). Such a cluster gets a gene class like any other, and the
flag shows that the class reflects the expression level of its genes. The flag adds a note to a label and
never decides its class. The cut of 0.6 was reviewed on the values of this score (§11.4).

Naming. A cluster whose markers shifted to the cytoplasm carry a class is named after the program. A cluster in
which the same genes are the markers shifted to the nucleus is its mirror and takes the name with ", nuclear".

Output, `output/1_exploration/ncd/raw_ratio/5_annotation/<correction>/` (the same files for both corrections)
and `5_annotation/comparison/`; logs of the initial and the refined run in `raw_ratio/logs/`
(`5_annotation_initial.log`, `5_annotation.log`):

| Folder | Content |
|---|---|
| `clustering/` | `resolution_sweep.csv/.png`, `clusters_by_resolution.csv`, UMAP by cluster, label, sample and cell covariates, composition of labels (overall, by sample) and of clusters by sample |
| `annotation/` | `cluster_annotation.csv`, `label_table.csv`, `class_scores_by_label.csv` with heat map, UMAP of the class scores, `expression_follow.png` (per cluster: specific shift of every gene against its detection rate), `cell_substates.csv.gz` (label of every cell) |
| `markers/` | `label_markers.csv`, one file per label, `cluster_markers.csv`, dot plot of the markers in both directions |
| `spatial/` | Tissue map of all labels on the five-sample canvas, one map per label |
| `characteristics/` | `label_characteristics.csv`, box plots |
| `cytoplasmic/` | Cross-table with the cytoplasmic substates and its heat map |
| `comparison/` | `comparison.csv`, `labels_both.csv`, `label_correspondence.csv`, `comparison.png` |
| `summary.txt` | All tables as text |

### 6.6 Step 6R: link of the labels to tumor stress under both corrections

Requested by the user on 2026-11-23: the stress link runs for both corrections in parallel, with the same
results for each in its own folder, and mirrors step 6 of the pseudo-count analysis. It follows the stress
analysis of the cytoplasmic substates (`plans/stress_substate_exploration.md`, which defines the axes, the
groups, the stress subtypes and the statistics). Question: are the NCD substates linked to tumor stress,
primarily environmental stress?

Script `raw_ratio/6_stress.py` with `shared/stress_link_utils.py`, local, 19 min (`python 6_stress.py` from
`raw_ratio/`, AIVC-env; `--correction zscore` or `depth` runs one correction only; `--quick` runs on 20,000
cells per sample with 10 resamples into `6_stress_quick/`, a development check). The statistics and the figure
helpers are imported from `1_cytoplasmic/stress_utils.py` and `stress_figures.py`, which are not changed.
Random seed 0.

**Input.**

| Input | Source |
|---|---|
| Per-cell stress table: 28 axes, their pooled z values and groups (High / Mid / Low, or Close / Away), two stress labellings (environmental and expression stress subtypes), 200 um spatial blocks | `output/1_exploration/stress/stress_axes/`, read and not recomputed |
| Labels and clusters of the cells, label types, class scores | Step 5R (`5_annotation/<correction>/annotation/`) |
| PCs and neighbour graph of the NCD embedding | Step 4R (`4_embedding/primary/<correction>/data/`) |
| PCs, graphs and labels of the pooled cytoplasmic and nuclear expression analyses | `output/1_exploration/pooled_sample_corrected/` and `pooled_sample_corrected_nuclear/` |

Cells: the 596,389 cells of the NCD analysis, all found in the stress table (623,838 tumor cells). The pooled z
values and the groups of the table are kept, so the thresholds are those of the cytoplasmic analysis. The 28
axes: 20 environmental (distances to and counts of vessels, T cells, immune and myeloid cells, fibroblasts,
tumor fraction, crowding, marker kernels, and the two cell-shape axes `cell_area` and `nucleus_ratio`), 5
expression signatures (hypoxia, heat shock, TNFA / NFKB, IFNG, SG markers) and 3 others (a hypoxia
transcription-factor rule and two granule axes).

| Part | Content |
|---|---|
| A. Profile | Per label and axis the median pooled z and the share in the High group. Per axis the R2 of the labels beyond sample, R2(axis ~ sample + label) minus R2(axis ~ sample), with block-bootstrap interval; the same beyond sample, depth and nuclear share of the transcripts (slopes per sample); Kruskal-Wallis epsilon2 |
| B. Groups against labels | Per axis Cramér's V and the adjusted mutual information (AMI) of the High / Low (Close / Away) group with the labels and with the clusters. Per label and axis the log2 odds ratio of the High group inside against outside the label: pooled, Mantel-Haenszel (stratified by sample) and per sample |
| Stress subtypes | Labels against the environmental and the expression stress subtypes: contingency, log2 enrichment (pooled, per sample, and against the expectation within sample), Cramér's V and AMI with interval |
| D. Class scores | Spearman correlation of the per-cell class scores of step 5R with every axis, pooled and partial on sample |
| C. Information | Ridge regression on the 50 PCs, out-of-fold over 5 spatial-block folds and over the samples: R2 and AUROC per axis; the same with the axes standardised within sample; R2 by decile of depth; Moran's I of every axis on the neighbour graph. Feature sets: NCD score (one per correction), nuclear expression, cytoplasmic expression, nuclear + NCD, and nuclear + cytoplasmic as the benchmark of what is added to nuclear expression |
| Reference | Parts A, B and the stress subtypes for the cytoplasmic and the nuclear expression substates of the same cells, through the same code |
| Side by side | The two corrections and the two references in one table; no recommendation |

Rules:

- **Reproducible:** absolute log2 odds ratio (or log2 enrichment) above 0.5, bootstrap interval excludes 0,
  same sign in at least 3 of the 5 samples. A sample counts for the sign only with at least 20 cells of the
  label.
- **Reproducible within sample:** reproducible, and the sample-stratified value has the same sign and is above
  0.5 in absolute value. For the odds ratios this is the Mantel-Haenszel log2 odds ratio; for the stress
  subtypes the log2 enrichment against the expected count summed over the samples. The pooled odds ratio of a
  label that sits mostly in one sample is a difference between samples. The figures and the counts of §11.5
  use this flag.
- **Bootstrap:** 100 resamples of the 200 um blocks, drawn within each sample
  (`stress_link_utils.block_resamples`).
- **All labels are analysed** (user, 2026-11-23). The label "RNA splicing genes cytoplasmic (low depth)" stays
  in, so both corrections are analysed on all 596,389 cells. Every table carries the type of the label (step
  5R). The reference labels keep the two rules of the cytoplasmic analysis: its "Low depth" substate is left
  out, and a substate that is defined by an axis is left out of the measures of that axis
  (`stress_utils.LABEL_AXIS_EXCLUSIONS`, for example "Stroma border" on the fibroblast axes). No NCD label is
  affected by either rule.
- **Cell-shape axes.** `cell_area` and `nucleus_ratio` belong to the 20 environmental axes. For an NCD score
  they are close to its own covariates (within-sample Spearman correlation of `nucleus_ratio` with the nuclear
  share of the transcripts 0.82, of `cell_area` with depth 0.71). Every summary is therefore also given for
  the 18 environmental axes without them, and the headline figures leave them out. The two granule axes
  follow depth as well (0.41).

Output, `output/1_exploration/ncd/raw_ratio/6_stress/`; log `raw_ratio/logs/6_stress.log`:

| Folder | Tables | Figures |
|---|---|---|
| `<correction>/` | `profile.csv`, `correspondence_axes.csv`, `correspondence_labels.csv`, `contingency_stress_env.csv`, `contingency_stress_expr.csv`, `stress_subtype_correspondence.csv`, `stress_subtype_summary.csv`, `signal_strength.csv`, `class_correlation.csv`, `information.csv`, `information_within_sample.csv`, `information_by_depth.csv`, `information_summary.csv`, `morans_i.csv`, `summary.txt` | `profile_heatmap.png`, `odds_ratio_heatmap.png`, `dotplot_label_axes.png`, `boxplot_axes_by_label.png`, `stacked_groups_by_label.png`, `stress_subtype_enrichment.png`, `stress_subtype_composition.png`, `sankey_labels_vs_stress.png`, `forest_reproducible.png`, `class_axis_heatmap.png`, `information.png`, `information_gain_and_morans_i.png`, `information_by_depth.png`, `spatial_<label>_vs_<axis>.png` (the three strongest pairs reproducible within sample, one per label), `spatial_labels_vs_stress_<sample>.png` |
| `reference/` | `cytoplasmic_*.csv`, `nuclear_*.csv`: the tables of parts A, B and the stress subtypes | |
| `comparison/` | `comparison.csv` (one column per labelling), `axes_both.csv` and `information_both.csv` (one row per axis), `reproducible_pairs_both.csv` (pairs reproducible within sample under either correction) | `comparison.png` |
| `summary.txt` | All summaries as text | |

Standing decisions that hold for this step (user): both corrections run in parallel and the choice between
them stays open (2026-11-21); the cell-wide lean is not removed (advisor); the labels of the pseudo-count score
are not a reference (§1).

## 7. How the code mirrors the pseudo-count analysis

The code of this analysis largely mirrors the pseudo-count code and differs only where the score requires it
(user, 2026-11-22).

- One script per step with the name of its pseudo-count counterpart, in the parallel folder: step 2R is
  `code/1_exploration/2_ncd/raw_ratio/2_selection.py` and writes to `output/1_exploration/ncd/raw_ratio/2_selection/`,
  and so on to `6_stress.py`. Same tables, figures, file names and column names, so the outputs of the two
  analyses have the same form.
- The helper modules are in `code/1_exploration/2_ncd/shared/` and are used by both analyses.
  `ncd_ratio_utils.py` has the score switch `use_score`: it sets the score function (`ratio_score` returns r or
  L), the output subfolder (`step_dir`), the chosen list (`TARGET_LISTS`) and the gene lists of step 4
  (`LISTS_BY_SCORE`: one list here, three in the pseudo-count analysis). The default is the pseudo-count
  score, so the pseudo-count scripts and outputs do not change. A raw-ratio script calls
  `use_score("raw_ratio")` right after importing `ncd_ratio_utils` and before importing `review_utils` or
  `annotation_utils`, which read the lists and their display names when they are imported. The raw score itself
  is `raw_ratio` (q) and `raw_log_ratio` (L), with the constants `CAP` = 10 and `CAP_CHECK` = 5.
- A raw-ratio script starts as a copy of the pseudo-count script. Differences are limited to what the score or
  a decision requires and are named in the docstring of the script. Step 2R adds the check of the rules, the
  distribution of the score, the cap check and the overlap with the pseudo-count lists. Step 3R treats three
  lists as candidates and uses the pseudo-count target list as a reference. Step 4R has one gene list, and
  its review makes no comparison between lists and no choice of a correction. Step 5R has its own reviewed
  configuration (resolution and labels) and makes no recommendation between the corrections. Step 6R leaves no
  label out of the association measures and makes no recommendation either. The fixed colours of the labels of
  both analyses are in `annotation_utils.LABEL_COLORS`.
- After every change to a shared module the pseudo-count script that uses it is run in quick mode and must
  give the numbers it gave before (done for steps 2R, 3R and 4R: identical tables, PCA and clusters). A change
  that touches only the layout of a figure is checked on the raw-ratio output (same tables before and after;
  so for the two layout changes of step 5R in `annotation_utils.py`). The pseudo-count figures take a new
  layout only if that analysis is rerun.

## 8. Steps, their state and their outputs

All scripts are in `code/1_exploration/2_ncd/raw_ratio/` and run from that folder; all outputs are in
`output/1_exploration/ncd/raw_ratio/`, one numbered folder per step.

| Step | Script, where, time | State | Content | Procedure, results | Output folder; open first |
|---|---|---|---|---|---|
| 0, 1 | `shared/0_counts.py`, `shared/1_filter.py`, local | Done 2026-11-18, shared by the two analyses | Counts check and gene filter | §4 | `../shared/0_counts/`, `../shared/1_filter/` |
| 2R | `2_selection.py`, local, 8 min | Run and audited 2026-11-22 | L, the null, and the three candidate lists V-null, V-abs and M; cap check; overlap with the pseudo-count lists | §5.1 to §5.4, §5.7; §11.1 | `2_selection/`; `summary.txt`, `selection_overview.png`, `score_overview.png` |
| 3R | `3_audit.py`, local, 5 min | Run and audited 2026-11-22 | Audit of the three lists; V-null chosen by the user | §5.5 to §5.7; §11.2 | `3_audit/`; `summary.txt`, `audit_overview.png`, `target_genes.csv` |
| 4R | `4_embedding.py` + `4_embedding.sh`, HGCC, 8 tasks of 24 to 52 min; `4_review.py`, local, 40 s | Run and audited 2026-11-22 | Pooled embedding and clustering of the primary list under two corrections, each on the data, the null and two transcript halves; review of the two corrections side by side | §6.1 to §6.4; §11.3 | `4_embedding/primary/<correction>/<run>/` and `4_embedding/review/`; `review/summary.txt`, `review/comparison/overview.png`, `review/biology/biology_substates.png` |
| 5R | `5_annotation.py`, local, about 3 min | Run and audited 2026-11-23 | Resolution, annotation and figures under both corrections | §6.5; §11.4 | `5_annotation/<correction>/` and `5_annotation/comparison/`; `summary.txt`, `<correction>/annotation/label_table.csv`, `<correction>/clustering/umap_labels.png`, `<correction>/spatial/tissue_labels.png` |
| 6R | `6_stress.py`, local, 19 min | Run and audited 2026-11-23 | Link of the labels to tumor stress under both corrections, with the expression substates of the same cells as reference | §6.6; §11.5 | `6_stress/<correction>/`, `6_stress/reference/`, `6_stress/comparison/`; `summary.txt`, `comparison/comparison.png`, `<correction>/odds_ratio_heatmap.png`, `<correction>/forest_reproducible.png` |

Logs of the local runs: `raw_ratio/logs/<script>.log` (`5_annotation_initial.log` is the initial run of step
5R). The file lists of every output folder are in §5.7 (steps 2R, 3R), §6.3 (step 4R), §6.5 (step 5R) and §6.6
(step 6R), and in
the `README.md` of `output/1_exploration/ncd/`.

Rules:

- One step at a time. A step is not implemented before the results of the previous step are reviewed with the
  user and the user agrees to go on.
- Where a heavy step runs (local or HGCC) is asked before the run.
- The scripts of steps 2R to 4R and 6R have a `--quick` mode (20,000 random cells per sample, output in
  `<step>_quick/`). A quick run is a development check, not a result, and its folder is deleted afterwards.
  `5_annotation.py` has none: it reads the results of step 4R.
- Every figure is saved at 300 dpi (`ncd_ratio_utils.FIG_DPI`).
- The scripts, outputs and results of the pseudo-count analysis are not changed by this analysis.

## 9. Decisions and their rationale

| Decision | Value | Why | Alternatives considered |
|---|---|---|---|
| Raw ratio as a parallel analysis (user, 2026-11-22) | Analysed next to the pseudo-count score, in its own document | The advisor wants to see the plain ratio. The pseudo-count results stay as they are | Replacing the pseudo-count analysis; a sensitivity check inside the pseudo-count document |
| Rules of the score (user, 2026-11-22) | Empty pair 1, nucleus only 0, cytoplasm only 10, pairs with both counts capped at 10 | The values discussed on 2026-11-18. An empty pair is neutral. A cytoplasm-only pair has no defined ratio and takes the largest value. The cap on all pairs keeps that order | Cap 5 (kept as sensitivity version); cap set from the distribution of the finite ratios; cap on the cytoplasm-only pairs alone |
| Scope (user, 2026-11-22) | Own gene list from q, then steps 2R to 6R; steps 0 and 1 shared | The target genes are selected from the score itself in this project, and the overlap of the two lists is a result | The raw ratio on the existing V-abs 500 only (steps 4 to 6); both gene lists |
| Cells, genes, quality filter, leakage | As for the pseudo-count score | The two analyses differ in the score only, so every difference in the results is due to the score | |
| Corrections (user, 2026-11-22) | `zscore` and `depth`, both, in parallel through steps 4R to 6R | Both stay relevant for L: the z-score removes the sample differences of a gene; depth still enters through detection, the larger part, while the dependence of the size on the counts is reversed (§3.4). The user keeps the correction open (2026-11-21) and runs later steps under both, and the two analyses stay comparable correction by correction | One correction only |
| Cap 5 (user, 2026-11-22) | Run for the rankings of step 2R and their overlap with the main version only | A check of how much the lists depend on the cap; it costs seconds there | Carrying cap 5 through the embedding |
| List of step 4R (user, 2026-11-22) | The chosen list of 500 only | In the pseudo-count analysis the first 1000 and the union added no solid substate | A nested larger list, a union of lists |
| Where step 4R runs (user, 2026-11-22) | HGCC; the user submits the jobs and pulls the results | As step 4 | Local |
| Order of work | One step at a time, each after review with the user | As for every NCD step | |
| Scale of the analysis (user, 2026-11-22) | L = log2 q with q = 0 replaced by 1 / cap, for selection, correction and embedding; q is reported | q is not symmetric: a cytoplasm-only pair would weigh 81 times a nucleus-only pair in the variance, and the embedding would follow cytoplasmic detection. A ratio is symmetric around 1 on the multiplicative scale, so the plain logarithm fits. The floor mirrors the cap | Untransformed q; log2(q + 1), which keeps the asymmetry; another floor |
| Candidate lists and their audit (user, 2026-11-22) | V-abs, V-null and M on L, then an audit step that chooses one on biological plausibility | The procedure of the pseudo-count analysis. The plain variance may prefer sparsely detected genes for this score (§3.1), so the rule is not fixed in advance | The variance ranking only |
| Code (user, 2026-11-22) | Mirrors the pseudo-count code except for the key differences: same script names and outputs in the parallel folder, shared helpers with a score switch | The two analyses differ in the score only and can be compared output by output; one implementation of every statistic | One script per step with a score argument (less explicit in the folders); independent code (two implementations to keep equal) |
| Chosen list (user, 2026-11-22) | V-null, first 500 | The only list of the three with a biologically plausible gene content: the tumor programs (EMT, interferon, G2/M and E2F, hypoxia, stress response), surface and secreted genes are enriched, and its profile matches the list that gave the pseudo-count substates (368 of 500 genes shared). Every gene is measurable; 78 % are above the null in all five samples. V-abs ranks counting noise of sparsely detected genes and is enriched only for macrophage genes; M holds nuclear-retained genes | V-abs (the rule of the pseudo-count analysis; not usable under L, agreed by the user before the audit); M. Known costs of V-null: 132 of its genes are mostly nuclear-leaning RNA-processing genes, the kind for which V-abs was preferred in the pseudo-count audit; it prefers well-detected genes; the two analyses now differ in the selection rule as well as in the score |
| No comparison of substates between the two scores (user, 2026-11-22) | The two analyses are kept parallel; the agreement of their substates is not examined | The target gene lists differ, so a difference between the substates could not be assigned to the score | Label agreement cell by cell and a joint stress table (planned until 2026-11-22, removed) |
| Resolution of step 5R (Claude's audit, 2026-11-23) | 1.2 for both corrections | No cluster is solid at any resolution, so the sweep rule returns the smallest resolution (0.5), where only EMT is a cluster of its own. By content, 1.2 is the smallest resolution at which every program seen at any resolution is a cluster under both corrections (§11.4). One value for both keeps the two annotations comparable | 0.5 (the rule); 1.0 (no E2F / G2M cluster under `zscore`); 1.5 (no further program, more clusters without a class); a different resolution per correction |
| Labels of step 5R (Claude's audit, 2026-11-23) | By the gene class of the specific markers and their direction; programs and their ", nuclear" mirrors; reasons per cluster in `CONFIG` of `raw_ratio/5_annotation.py` | The user's rule: annotation by the functional category of the enriched genes. The same label is given to clusters with the same markers under the two corrections, also where the class passes q 0.01 under one only | Automatic labels only (the same cluster would carry different names under the two corrections) |
| Flag "follows expression level" for L (Claude's audit, 2026-11-23) | Cut 0.6 kept | Programs at most 0.49 and lean clusters 0.88 to 0.98 over all resolutions; the large clusters between them form a continuous band (0.54 to 0.77), so no other value separates better. The flag never decides a class | A cut set anew for this score |
| Labels in the stress link (user, 2026-11-23) | No label is left out; "RNA splicing genes cytoplasmic (low depth)" stays in | Both corrections are then analysed on all 596,389 cells and are comparable; the label has a gene class and exists under both corrections; depth is handled by the measure "R2 beyond sample, depth and nuclear share" and by the label type | Leaving it out as the pseudo-count step left out its "Low depth" label (34 % of the cells under `zscore`, 18 % under `depth`); running both versions |
| Folders (user, 2026-11-22) | Code `code/1_exploration/2_ncd/raw_ratio/`, outputs `output/1_exploration/ncd/raw_ratio/`, next to `pseudo_ratio/` and `shared/` on both sides; same script and step-folder names as the pseudo-count analysis (`2_selection.py` to `6_stress.py`) | The two analyses are parallel and explicit, and what does not depend on the score exists once | Separate top-level folders per score |

## 10. Open points

All planned steps of this analysis are run. Open:

- **The correction** (`zscore` or `depth`): kept open by the user (2026-11-21). Both were carried through every
  step with the same outputs; no step chooses, and step 6R does not rank them on the link to environmental
  stress (§11.5).
- **The form of the output of a later prediction model** (the score, the cytoplasmic fraction, a substate
  label): not decided.
- **Questions that the analysis describes but does not settle** (§11.4, §11.5): whether the cell-wide lean to
  one compartment is biology or segmentation geometry (the lean labels differ in the nucleus share of the cell
  area as much as in the nuclear share of the transcripts, and on the stress axes they are labels of cell
  shape); whether the ", nuclear" mirrors of the programs are states or cells in which sparse transcripts of
  the program were counted in the nucleus (they show the stress associations of their program, weaker); how
  far the small program labels can be trusted, given that none repeats on half the transcripts at the
  threshold; whether "EMT / matrix" at the tumor boundary reflects transcripts of neighbouring fibroblasts
  (leakage is not considered).
- **An option that is not planned:** the raw ratio on summed counts of groups of cells (§3.2), if the per-cell
  score proves too sparse.

## 11. Results

One subsection per step. Summary of the whole analysis, with the section that holds the evidence:

| Step | Finding |
|---|---|
| 2R, the score and the lists (§11.1) | 89 to 93 % of the non-empty pairs take one of the two limit values of L (79 % in LC). The plain variance of L ranks counting noise of sparsely detected genes; the variance above the count-preserving null ranks measurable genes |
| 3R, the audit (§11.2) | Of the three candidate lists only V-null has a plausible gene content (tumor programs, surface and secreted genes). The user chose its first 500 genes |
| 4R, embedding and clustering (§11.3) | The first axis is the cell-wide lean to one compartment (Spearman 0.86 with the nuclear share of the transcripts) under both corrections. The samples mix, except LC. No cluster is a solid substate |
| 5R, annotation (§11.4) | Resolution 1.2; 17 labels (`zscore`) and 16 (`depth`). Program labels (EMT / matrix, interferon, E2F / G2M, TNFa, mitosis, inflammatory genes) with mirrors shifted to the nucleus hold 10 to 12 % of the cells. 84 % are in four large labels of the lean and of RNA splicing, which the null also shows. No label repeats on half the transcripts at the threshold |
| 6R, stress link (§11.5) | EMT / matrix sits at the tumor boundary next to fibroblasts and interferon goes with the IFNG signature and immune cells, in all five samples; the mirrors show the same, weaker. The large labels follow cell shape and depth. Over all cells the link is weaker than that of cytoplasmic expression and close to or below that of nuclear expression |

Answer to the question of §1. The raw ratio, on its own gene list, does organise a minority of the tumor cells
into groups with a biological meaning and a spatial pattern, and two of these programs are linked to
environmental stress. Most cells are organised by the cell-wide lean and by depth, not by a program, and no
group meets the repeatability rule of the analysis. The two corrections give the same picture at every step;
the choice between them is open (§10).

### 11.1 Step 2R: selection statistics and candidate lists (run 2026-11-22)

What was run:

- Script `code/1_exploration/2_ncd/raw_ratio/2_selection.py` (a mirror of `pseudo_ratio/2_selection.py`; score
  switch `ncd_ratio_utils.use_score("raw_ratio")`), local, 8 min. Log:
  `code/1_exploration/2_ncd/raw_ratio/logs/2_selection.log`.
- Input: the counts of the five samples (596,389 cells), the 2967 filtered genes.
- Output: `output/1_exploration/ncd/raw_ratio/2_selection/`. Start with `summary.txt`, `selection_overview.png` (the
  figure of the pseudo-count step) and `score_overview.png` (the figure specific to this score).

| File | Content |
|---|---|
| `gene_stats.csv` | Per sample and gene: detection, cytoplasmic fraction, mean, centred mean and variance of L, null variance, excess, z. The columns keep the names of the pseudo-count table (`mean_r`, `var_r`, ...) and hold the statistics of L |
| `gene_summary.csv` | Per gene: medians over samples, entry K and rank under the three rules, direction |
| `list_v_null.csv`, `list_v_abs.csv`, `list_m.csv` | The first 1000 genes of each ranking |
| `list_overlap.csv`, `groups_in_lists.csv` | Genes shared by the lists; known gene groups in the lists |
| `score_distribution.csv` | Per sample: non-empty pairs by type and by value of L; q and L on the pairs with both counts |
| `cap_check.csv` | The rankings with cap 5 against the main rankings |
| `overlap_pseudo.csv` | Genes shared with the pseudo-count lists, by size; rank correlations |

Checks: the rule table of §2 is asserted on test pairs in the script; detected cells, cells with two or more
transcripts and cytoplasmic fraction equal step 0; the pseudo-count step gives identical tables in a quick run
before and after the change of the shared helper. Audit by independent code (Claude, same day): mean, centred
mean and variance of L of all 2967 genes in all five samples recomputed from the matrices (largest difference
1e-11), the three rankings rebuilt (identical ranks), the cap check of V-abs and M and the nine overlaps with the
pseudo-count lists recounted (identical). The list is chosen in step 3R.

#### The score on the data

| Share of the non-empty pairs | BC | OC | CC | LC | Prostate |
|---|---|---|---|---|---|
| L = -3.32 (nucleus only) | 50.7 % | 49.2 % | 41.7 % | 35.2 % | 44.0 % |
| L between -3.32 and 0 | 1.7 % | 2.2 % | 1.2 % | 4.9 % | 1.7 % |
| L = 0 (c = n) | 5.1 % | 6.4 % | 4.5 % | 9.0 % | 5.4 % |
| L between 0 and +3.32 | 2.0 % | 2.2 % | 1.5 % | 7.6 % | 2.2 % |
| L = +3.32 (cytoplasm only, or at the cap) | 40.4 % | 40.0 % | 51.1 % | 43.4 % | 46.7 % |

- 89 to 93 % of the non-empty pairs sit at one of the two limits (79 % in LC), as expected in §3.
- Of the pairs with both counts, 58 to 63 % have c = n (42 % in LC), so L is exactly 0. A value strictly inside
  the range other than 0 is taken by 3 to 4 % of the non-empty pairs (12 % in LC).
- The cap acts on almost nothing: 0.0 to 0.4 % of the pairs with both counts have c / n above 10.

#### Statistics per sample, next to the pseudo-count score

| | BC | OC | CC | LC | Prostate |
|---|---|---|---|---|---|
| Genes with enough cells (same for both scores) | 2220 | 2551 | 2255 | 2612 | 1988 |
| Of them above the null (z of at least 3), L | 1725 | 2138 | 2153 | 2443 | 1809 |
| The same, r | 2110 | 2431 | 2243 | 2591 | 1951 |
| Median excess over the null, L | 1.032 | 1.021 | 1.029 | 1.049 | 1.028 |
| The same, r | 1.085 | 1.049 | 1.073 | 1.111 | 1.069 |
| Spearman of the variance with the detection rate, L | -0.06 | -0.19 | -0.35 | -0.76 | -0.31 |
| The same, r | +0.51 | +0.65 | +0.42 | +0.77 | +0.58 |

- Genes above the null in at least 3 of 5 samples: 2104 (r: 2350).
- The excess over the null is smaller for L. The variance of L is dominated by the one-sided pairs, whose
  variance the null reproduces by construction; the pairs with several transcripts, where cells can differ, lie
  inside the range and add little.
- The variance of L falls with the expression of the gene, the variance of r rises with it: the opposite
  direction, as expected in §3.1.

#### The three lists (first 500)

| List | Cytoplasmic / nuclear | Median detection rate | Median cytoplasmic fraction | Median excess | Measurable genes | Spearman of entry K with detection |
|---|---|---|---|---|---|---|
| V-null, L | 336 / 164 | 13.8 % | 0.53 | 1.046 | 100 % | -0.69 |
| V-abs, L | 297 / 203 | 3.4 % | 0.49 | 1.023 | 71 % | +0.28 |
| M, L | 56 / 444 | 3.6 % | 0.30 | 1.027 | 62 % | +0.02 |
| V-null, r | 338 / 162 | 12.7 % | 0.52 | 1.115 | 100 % | -0.64 |
| V-abs, r | 413 / 87 | 14.8 % | 0.53 | 1.110 | 99 % | -0.56 |
| M, r | 88 / 412 | 4.3 % | 0.31 | 1.067 | 66 % | -0.03 |

All filtered genes: median detection rate 5.8 %, median cytoplasmic fraction 0.48.

Genes shared at size 500 (rows: this analysis; columns: pseudo-count analysis):

| | V-null, r | V-abs, r | M, r |
|---|---|---|---|
| V-null, L | 445 | 368 | 118 |
| V-abs, L | 23 | 26 | 1 |
| M, L | 72 | 30 | 450 |

Same rule under the two scores, by size (shared genes; rank correlation over the genes ranked under both):

| List | 250 | 500 | 750 | 1000 | Rank correlation |
|---|---|---|---|---|---|
| V-null | 220 | 445 | 678 | 923 | 0.96 |
| V-abs | 2 | 26 | 86 | 227 | 0.08 |
| M | 235 | 450 | 707 | 956 | 0.99 |

Among the three lists of this analysis at size 500: V-null and V-abs share 17 genes, V-null and M 78, V-abs and
M 1. Shared with the 634 target genes of the earlier stage: 198, 75 and 33.

Known gene groups in the first 500 (`groups_in_lists.csv`):

| Group (filtered genes) | V-null | V-abs | M |
|---|---|---|---|
| Interferon, curated (25) | 9 | 1 | 1 |
| Epithelial mesenchymal transition (56) | 19 | 5 | 6 |
| G2/M checkpoint (114) | 32 | 12 | 11 |
| E2F targets (111) | 31 | 9 | 11 |
| Hypoxia (75) | 21 | 9 | 6 |
| TNFa signalling via NFkB (79) | 23 | 12 | 9 |
| Myc targets v1 (79) | 30 | 1 | 15 |

What the lists are:

- **V-abs is the list of §3.1.** Its first genes have a variance of about 10.8, against the largest possible value
  for single transcripts of 11.0 (44 p (1 - p) at p = 0.5): sparsely detected genes (median 3.4 %) whose
  transcripts fall half in each compartment. Their excess over the null is the lowest of the three lists. It
  shares 26 genes with the pseudo-count V-abs list and 17 with the V-null list of this analysis. First genes:
  JAZF1, SMAD1, CCDC51, APLF, LIFR.
- **V-null is nearly the same list under both scores** (445 of 500 shared, rank correlation 0.96), and it shares
  368 genes with the pseudo-count V-abs 500, the list of the pseudo-count substates. It holds the most program
  genes. First genes: EEF1G, NOTCH2NLA, PABPC1L, POSTN, SOST, NR4A1, LENG8, YWHAZ, H3F3B, HNRNPH1; further down
  LDHA, PKM, CDH1, CXCL10, NDRG1.
- **M is the same list under both scores** (450 of 500 shared, rank correlation 0.99): genes that sit in the
  nucleus, 444 of 500 nuclear-leaning, 38 % not measurable. First genes: U2AF1, TOMM40, LENG8, RSPH9, KCNIP2.

#### Cap check

| List | 250 | 500 | 750 | 1000 | Rank correlation |
|---|---|---|---|---|---|
| V-null | 239 | 476 | 717 | 959 | 0.98 |
| V-abs | 246 | 496 | 747 | 991 | 1.00 |
| M | 249 | 491 | 742 | 996 | 1.00 |

Genes shared by the lists with cap 5 and with cap 10. The cap hardly matters for the selection.

#### Reading of the step

- The expectation of §3.1 holds in full: under L the plain variance ranks counting noise first. V-abs, the
  list chosen for the pseudo-count score, is not the same kind of list here. The user agreed on 2026-11-22,
  before the audit, that it is not usable.
- The variance above the null (V-null) is hardly affected by the choice of score.
- The audit of step 3R (§11.2) judged the three lists on the biological plausibility of their gene content.

### 11.2 Step 3R: audit of the three candidate lists (run 2026-11-22)

What was run:

- Script `code/1_exploration/2_ncd/raw_ratio/3_audit.py` (a mirror of `pseudo_ratio/3_audit.py`: the same six
  aspects and code, on L; all three lists are candidates, and the target list of the pseudo-count analysis, its
  V-abs first 500, is a reference), local, 5 min. Log: `code/1_exploration/2_ncd/raw_ratio/logs/3_audit.log`.
- Output: `output/1_exploration/ncd/raw_ratio/3_audit/`. Start with `summary.txt` and `audit_overview.png`.

| File | Content |
|---|---|
| `set_profile.csv` | One row per gene set: direction, expression, statistics, surface and secreted genes, reliability, stability |
| `overlap.csv` | Genes shared by the lists and with the pseudo-count target list, sizes 500 and 1000 |
| `groups.csv` | Curated programs, hallmark sets, surface and secreted genes in each set, with the hypergeometric p value and the gene names per list |
| `reproducibility.csv`, `stability.csv`, `expression_dependence.csv` | The three supporting aspects per list |
| `gene_audit.csv` | Per gene: membership in the three lists and in the pseudo-count list, annotation, reliability, flags |
| `genes_v_null.csv`, `genes_v_abs.csv`, `genes_m.csv` | The three lists, ranked, with their statistics |
| `half_stats.csv` | Statistics of the cell split |

The run of the audit wrote no target list; after the user's choice the entry
`ncd_ratio_utils.TARGET_LISTS["raw_ratio"]` was set to V-null and the script rerun, which added `target_genes.csv` and
`target_genes.npy` and left every other table unchanged (§5.6). The script was run once more on 2026-11-22
after a wording change in its summary; the tables are identical. Audit by
independent code (Claude, same day): set sizes and overlaps recounted, group counts and p values of three groups
recomputed, the between-sample correlations of two statistics recomputed, the expression-matched V-abs list
rebuilt (identical), the reliability of one sample recomputed with other code and another random seed (same
level, same order of the lists). The pseudo-count audit gives identical tables in a quick run before and after
the change of the shared helper.

#### The lists at size 500

| | V-null | V-abs | M | Pseudo-count V-abs (reference) |
|---|---|---|---|---|
| Cytoplasmic / nuclear direction | 336 / 164 | 297 / 203 | 56 / 444 | 413 / 87 |
| Median detection rate | 13.8 % | 3.4 % | 3.6 % | 14.8 % |
| Median cytoplasmic fraction | 0.53 | 0.49 | 0.30 | 0.53 |
| Above the null in all 5 samples | 78 % | 21 % | 12 % | 80 % |
| In the pseudo-count V-abs list | 368 | 26 | 30 | 500 |
| In the 634 target genes | 198 | 75 | 33 | 217 |
| Surface genes (133 among the filtered genes) | 35 | 18 | 11 | 37 |
| Secreted genes (63) | 18 | 3 | 14 | 23 |

Shared between the lists: V-null and V-abs 17, V-null and M 78, V-abs and M 1.

#### Gene content (the criterion of the choice)

Genes of each group in the list, with the hypergeometric p value against the 2967 filtered genes (not corrected
for the number of groups):

| Group (filtered genes) | V-null | V-abs | M | Pseudo-count V-abs |
|---|---|---|---|---|
| Surface, name-based (133) | 35 (0.003) | 18 (0.88) | 11 (1.0) | 37 (0.001) |
| Secreted, name-based (63) | 18 (0.013) | 3 (1.0) | 14 (0.16) | 23 (0.0001) |
| Interferon, curated (25) | 9 (0.016) | 1 (0.99) | 1 (0.99) | 9 (0.016) |
| Stress response, curated (16) | 8 (0.002) | 1 (0.95) | 2 (0.78) | 7 (0.010) |
| Lysosome, curated (22) | 8 (0.022) | 1 (0.98) | 3 (0.74) | 7 (0.063) |
| Myeloid border, curated (9) | 2 (0.46) | 5 (0.009) | 4 (0.050) | 1 (0.81) |
| Epithelial mesenchymal transition (56) | 19 (0.001) | 5 (0.97) | 6 (0.93) | 20 (0.0005) |
| G2/M checkpoint (114) | 32 (0.002) | 12 (0.98) | 11 (0.99) | 30 (0.006) |
| E2F targets (111) | 31 (0.002) | 9 (1.0) | 11 (0.99) | 31 (0.002) |
| Hypoxia (75) | 21 (0.010) | 9 (0.91) | 6 (0.99) | 23 (0.002) |
| TNFa signalling via NFkB (79) | 23 (0.004) | 12 (0.70) | 9 (0.93) | 23 (0.004) |
| Myc targets v1 (79) | 30 (0.000004) | 1 (1.0) | 15 (0.35) | 31 (0.000001) |
| PI3K AKT mTOR signalling (59) | 21 (0.0004) | 8 (0.80) | 11 (0.41) | 17 (0.015) |

- **V-null** is enriched for the programs that formed the substates of the pseudo-count analysis: EMT (CCN1,
  CD44, COL4A1, COL5A1, LAMA3, MMP14, POSTN, SERPINE1, THBS1, VEGFA, WNT5A), interferon (CXCL9, CXCL10, GBP1,
  IFIT1, IFIT2, IRF1, MX1, STAT1), G2/M and E2F (BIRC5, CDK1, CENPF, MCM3, NEK2, EZH2), hypoxia (LDHA, NDRG1,
  SLC2A1, VEGFA, P4HA1) and stress response (ATF4, BAG3, CDKN1A, GADD45A, HSPA8). Its surface genes are
  epithelial adhesion and receptor genes (CDH1, EPCAM, CLDN1, DSG2, CD44, CD47, ERBB3, ITGB6, ICAM1, SDC4).
  Its profile of groups is nearly that of the pseudo-count target list.
- **V-abs** is enriched for one group only, the myeloid border genes (CD14, CD68, MSR1, SIRPA, ITGB2). These are
  macrophage genes; in tumor cells they are sparse transcripts of neighbouring cells. Its surface genes point the
  same way (AXL, CD14, CD68, CD83, THY1, DDR2, FGFR1). No tumor program is enriched. Its first genes (JAZF1,
  SMAD1, CCDC51, APLF, LIFR) have no common function.
- **M** is not enriched for a program. Its genes are held in the nucleus (U2AF1, TOMM40, LENG8, PABPC1L, SRSF2):
  a fixed property of the gene, not a difference between cells, as for the pseudo-count score.

V-null against the pseudo-count target list:

| Set | Genes | Cytoplasmic / nuclear | Median detection rate | Median cytoplasmic fraction |
|---|---|---|---|---|
| In both | 368 | 302 / 66 | 16.1 % | 0.54 |
| Only V-null | 132 | 34 / 98 | 9.3 % | 0.40 |
| Only the pseudo-count list | 132 | 111 / 21 | 11.9 % | 0.52 |

- The 132 genes only in V-null are mostly nuclear-leaning and hold RNA-processing and nuclear-retained
  transcripts (PABPC1L, SOST, LENG8, KAT2A, OGT, DDX3X, PRPF3, SFPQ, SRSF2, TARDBP) next to program genes (E2F1,
  CCND1, EZH2, ORC6, CHAF1A, WNT5A, NOTCH2, SDC2, LGMN, TNFRSF10B). This is the kind of gene for which V-abs was
  preferred over V-null in the pseudo-count audit.
- The 132 genes only in the pseudo-count list hold some program genes that V-null loses: HMMR, TPX2, CDC6,
  PLK4, IFIT3, SOX9, ESR1, LAMC1, ITGA2, TGFB2, PDGFA, ADM, MAFF.

#### Supporting evidence

| | V-null | V-abs | M | Pseudo-count: V-null / V-abs / M |
|---|---|---|---|---|
| Spearman of the statistic between samples (mean of 10 pairs) | 0.57 | 0.38 | 0.49 | 0.60 / 0.56 / 0.49 |
| Listed genes in the top K of all 5 samples | 21 % | 4 % | 44 % | 22 % / 25 % / 40 % |
| List found in both cell-half lists (of 500) | 413 | 393 | 451 | 421 / 437 / 460 |
| Kept when expression is held fixed (of 500) | 357 | 234 | 389 | 363 / 275 / 399 |
| Spearman of entry K with the detection rate | -0.69 | +0.28 | +0.02 | -0.64 / -0.56 / -0.03 |
| Median reliability of the per-cell score (null) | 0.27 (0.00) | 0.33 (0.00) | 0.26 (-0.02) | 0.22 / 0.21 / 0.15 |

- V-abs is the least reproducible list between samples and the one that depends most on the expression level
  (fewer than half of its genes remain when expression is held fixed).
- V-null favours well-detected genes (correlation -0.69, as for the pseudo-count score); 357 of its genes remain
  when expression is held fixed, and 287 of those are in the pseudo-count target list.
- The reliability of the per-cell score does not separate the lists: it is 0.26 to 0.33 for every list and for
  all filtered genes (0.28), far above its null. It measures that the two halves of a cell's transcripts agree,
  which the cell-wide lean to one compartment produces for any gene.

#### Recommendation and decision

Claude recommended V-null, first 500; the user chose it on 2026-11-22.

- It is the only list of the three with a biologically plausible gene content: the tumor programs, surface and
  secreted genes are enriched, and the profile matches the list that gave the pseudo-count substates.
- V-abs is counting noise of sparsely detected genes with an admixture of neighbouring-cell transcripts; M is
  the list of nuclear-retained genes. Neither can carry substates.
- Its supporting numbers are close to those of the same list under the pseudo-count score.

What the choice implies:

- The two analyses differ in the selection rule as well as in the score (V-null here, V-abs there), with 368
  of 500 genes in common. For this reason the substates of the two scores are not compared (user,
  2026-11-22; §1).
- A quarter of the list (the 132 genes only in V-null) are mostly nuclear-leaning RNA-processing genes. In
  step 4R these genes mark the large clusters (RNA splicing and RNA metabolism classes, §11.3).
- The rule keeps a preference for well-detected genes.

### 11.3 Step 4R: pooled embedding and clustering, and its review (run 2026-11-22)

What was run:

- `raw_ratio/4_embedding.py` through `raw_ratio/4_embedding.sh` on HGCC, submitted by the user: 8 tasks (§6.2),
  24 to 52 min each (16 CPUs, 64 GB), clustering by Louvain. Pulled with `make ncd-raw-pull`: 1.6 GB in
  `output/1_exploration/ncd/raw_ratio/4_embedding/primary/<correction>/<run>/`.
- `raw_ratio/4_review.py`, local, 40 s. Output `4_embedding/review/`. Start with `review/summary.txt`,
  `review/comparison/overview.png` and `review/biology/biology_substates.png`.
- Every task: 596,389 cells (BC 97,480, OC 155,852, CC 212,479, LC 43,054, Prostate 87,524) and the 500 genes
  of the primary list.

Both corrections are reported with the same measures, side by side. No correction is chosen (§9, §10).
Everything below is at resolution 1.0 unless a table says otherwise.

#### Checks of the pulled results and audit of the review

Checks of the files (Claude, 2026-11-22; own code, reading the outputs only):

| Check | Result |
|---|---|
| Tasks complete (`4_embedding.py --status`) | 8 of 8 |
| Files per task | All present; `connectivities.npz` in the two data tasks, UMAP columns in the data and null tasks, as designed |
| Every file loads completely | Yes. `pca.npy` 596,389 x 50 without missing values; `cells.csv.gz` 596,389 rows without missing values; `gene_scaling.csv` 5 samples x 500 genes |
| Same cells in the same order in the 8 tasks | Yes; they are also the cells of step 4 of the pseudo-count analysis (same cell rule) |
| Genes of every task | The 500 genes of `3_audit/target_genes.npy`, same order |
| Cluster sizes of `cluster_sizes.csv` | Equal to counts recomputed from `cells.csv.gz`, at every resolution and by sample |
| Neighbour graph | 596,389 x 596,389, symmetric, 55 entries per cell |
| Transcript halves | Same split under both corrections; every detected pair of the data is in at least one half; a cell has 55 detected genes of the list in a half and 89 in the data (means) |
| Null | Keeps the detection rate of every gene in every sample |
| One sample recomputed from the count matrices (LC) | Cells, depth and detected genes identical; mean and SD of L, slope on depth and detection rate of the 500 genes equal to `gene_scaling.csv` (largest difference 8e-8) |

Not checked: the file sizes against the copy on HGCC (no access from here). `make ncd-raw-pull-dry` lists the
files that differ and should list none.

Audit of the review by independent code (Claude, same day), for both corrections: the agreement of the two
halves and of the null with the data, Cramér's V, the share of the variance of depth and of the nuclear share
between clusters, the largest Spearman of a PC with depth and with the nuclear share, the variance of the
first 30 PCs, the number of leading PCs above the null, the spatial ratio and the three Jaccard overlaps of one
cluster, its markers and the hypergeometric p value of its class, the uniform shift share of one cluster, the
rule of a solid substate, the share of LC in its over-represented clusters. All equal to the review.

#### The correction

| Data task | `zscore` | `depth` |
|---|---|---|
| Genes without variance in a sample | 0 | 0 |
| Share of the scores clipped at -10 or +10 | 0.015 % | 0.015 % |
| Largest absolute mean of a gene in a sample after clipping | 0.015 | 0.015 |
| Median absolute slope of L on log10 depth before the correction (per gene and sample) | not removed | 0.12 |
| Largest absolute slope of the corrected score on log10 depth | 1.26 | 0.04 |

The SD of a gene in a sample is 1 before clipping. After clipping it is below 0.9 for 37 of the 2500
combinations of gene and sample (smallest 0.45, ASPM in Prostate, detected in 0.2 % of the cells): for a gene
detected in a few cells per thousand, the scores of the detecting cells lie more than 10 SD from the mean and
are clipped. The same holds under both corrections.

#### The embedding under the two corrections

| Measure | `zscore` | `depth` |
|---|---|---|
| Variance explained by the first 30 PCs, data / null | 9.0 % / 6.6 % | 8.7 % / 6.4 % |
| Variance explained by PC1, data / null | 2.2 % / 0.4 % | 2.2 % / 0.3 % |
| Leading PCs more than 10 % above the null | 5 | 5 |
| Largest absolute Spearman of PC1 to PC10 with the nuclear share of the cell's transcripts | 0.86 (PC1) | 0.86 (PC1) |
| The same with depth | 0.41 (PC2) | 0.04 (PC1) |
| The same with depth, null embedding | 0.48 (PC1) | 0.02 (PC1) |
| Share of the variance of the nuclear share between clusters | 0.61 | 0.63 |
| Share of the variance of depth between clusters | 0.21 | 0.15 |
| Neighbours from the own sample over chance, data / null | 2.85 / 1.50 | 2.49 / 1.07 |
| Cramér's V of cluster and sample | 0.25 | 0.21 |
| Clusters, data / null | 14 / 7 | 16 / 7 |
| Agreement of the clusters of half A and half B (ARI) | 0.10 | 0.18 |
| Agreement of a half with the data (ARI, mean of the two halves) | 0.23 | 0.30 |
| Agreement of the null with the data (ARI) | 0.04 | 0.02 |
| Same-cluster tissue neighbours over chance, data / null | 1.19 / 1.10 | 1.17 / 1.03 |

Agreement of the clusters of the data between the two corrections: ARI 0.50.

By resolution:

| Resolution | Clusters, data / null (`zscore`) | ARI of the halves (`zscore`) | Clusters, data / null (`depth`) | ARI of the halves (`depth`) |
|---|---|---|---|---|
| 0.5 | 6 / 3 | 0.25 | 6 / 2 | 0.25 |
| 0.8 | 11 / 5 | 0.18 | 8 / 4 | 0.22 |
| 1.0 | 14 / 7 | 0.10 | 16 / 7 | 0.18 |
| 1.2 | 20 / 19 | 0.11 | 19 / 11 | 0.13 |
| 1.5 | 25 / 15 | 0.13 | 23 / 16 | 0.13 |

#### Sample effect per sample

Neighbours from the own sample over chance (1 = perfect mixing), data / null:

| Sample | Cells | `zscore` | `depth` |
|---|---|---|---|
| BC | 97,480 | 1.98 / 1.34 | 1.68 / 1.04 |
| OC | 155,852 | 1.24 / 0.93 | 1.19 / 0.83 |
| CC | 212,479 | 1.56 / 1.41 | 1.34 / 1.16 |
| LC | 43,054 | 7.03 / 2.07 | 6.05 / 0.82 |
| Prostate | 87,524 | 2.47 / 1.77 | 2.20 / 1.49 |

- A cell has 4.3 to 4.7 distinct samples among its graph neighbours under both corrections.
- LC is the only sample with a cluster in which it is over-represented more than 3 times: cluster 6 under
  `zscore` (25 % of the LC cells), cluster 9 under `depth` (13 %). Both are bands of the lean (below).
- The share of the variance of every PC that lies between samples is 0 under both corrections, as the
  correction within sample requires.

#### The clusters and their gene classes

Types of the review (§6.4): a lean band shifts all genes together (uniform shift share of 0.4 or more); a
class-marked substate has a gene class among its 30 specific markers in one direction; a solid substate is
class-marked, repeats in both transcript halves (Jaccard of 0.3 or more), is absent from the null (below 0.1)
and comes from 3 or more samples.

| | `zscore` | `depth` |
|---|---|---|
| Clusters | 14 | 16 |
| Lean bands (share of the cells) | 3 (40 %) | 4 (57 %) |
| Class-marked substates (share of the cells) | 9 (59 %) | 9 (40 %) |
| Unmarked (share of the cells) | 2 (0.6 %) | 3 (2.4 %) |
| Solid substates | 0 | 0 |
| Largest value, among the class-marked substates, of the smaller Jaccard with the two halves | 0.26 | 0.29 |
| Clusters of the null / class-marked among them | 7 / 3 | 7 / 0 |
| Class-marked substates: median share of the markers that are localisation markers | 1.0 | 1.0 |
| The same for expression markers (detection rate differs 1.5-fold or more) | 0.43 | 0.33 |

Class-marked substates by resolution: 2, 7, 9, 12, 14 (`zscore`) and 2, 4, 9, 10, 13 (`depth`) at resolutions
0.5, 0.8, 1.0, 1.2, 1.5; no solid substate at any resolution under either correction.

Clusters under `zscore`. "Up": the class is among the markers shifted to the cytoplasm; "down": among the
markers shifted to the nucleus. Jaccard with the halves: the smaller of the two. Samples: those that contribute
at least half their expected share.

| Cluster | Cells | Type | Class of the specific markers | Jaccard, halves | Jaccard, null | Samples | Spatial ratio |
|---|---|---|---|---|---|---|---|
| 0 | 118,440 | Lean band (more nuclear) | Secreted genes, up | 0.20 | 0.22 | 5 | 1.26 |
| 1 | 109,150 | Lean band (more cytoplasmic) | Metabolism of RNA, up | 0.41 | 0.13 | 5 | 1.21 |
| 2 | 105,720 | Class-marked | RNA splicing, up | 0.18 | 0.19 | 5 | 1.14 |
| 3 | 101,925 | Class-marked | RNA splicing, up; vesicle-mediated transport, down | 0.21 | 0.16 | 4 | 1.15 |
| 4 | 98,162 | Class-marked | RNA splicing, down | 0.22 | 0.21 | 5 | 1.08 |
| 5 | 14,510 | Class-marked | Epithelial mesenchymal transition, up (COL5A1, COL4A1, POSTN, SERPINE1, CCN1, MMP14, THBS1); mTORC1 signalling, down | 0.26 | 0.03 | 5 | 1.95 |
| 6 | 13,023 | Lean band (more nuclear) | None | 0.18 | 0.15 | 1 (LC) | 1.19 |
| 7 | 11,796 | Class-marked | Myc targets, down (markers up: MXD1, EMP1, HSPB8, TMPRSS2) | 0.10 | 0.04 | 1 (CC) | 4.21 |
| 8 | 8,309 | Class-marked | Epithelial mesenchymal transition, down | 0.21 | 0.02 | 4 | 1.37 |
| 9 | 5,174 | Class-marked | TNFa signalling via NFkB, down | 0.02 | 0.01 | 4 | 1.60 |
| 10 | 5,058 | Class-marked | Interferon gamma response, up (IFIT1, CXCL10, IFIT2, MX1, STAT1, GBP1) | 0.02 | 0.01 | 4 | 5.23 |
| 11 | 2,892 | Unmarked | None (markers down: CCNB1, NEK2, BIRC5, CDK1, CENPF) | 0.01 | 0.01 | 4 | 1.41 |
| 12 | 1,634 | Class-marked | Interferon gamma response, down | 0.01 | 0.00 | 4 | 4.85 |
| 13 | 596 | Unmarked | None | 0.00 | 0.00 | 3 | 1.40 |

Clusters under `depth`:

| Cluster | Cells | Type | Class of the specific markers | Jaccard, halves | Jaccard, null | Samples | Spatial ratio |
|---|---|---|---|---|---|---|---|
| 0 | 137,305 | Lean band (more cytoplasmic) | RNA processing, up; interferon, down | 0.32 | 0.14 | 4 | 1.09 |
| 1 | 122,482 | Class-marked | Vesicle-mediated transport, down | 0.29 | 0.13 | 4 | 1.07 |
| 2 | 117,277 | Lean band (more nuclear) | Metabolism of RNA, down | 0.57 | 0.17 | 5 | 1.30 |
| 3 | 79,924 | Lean band (more cytoplasmic) | Metabolism of RNA, up | 0.60 | 0.11 | 5 | 1.24 |
| 4 | 69,504 | Class-marked | RNA splicing, down | 0.29 | 0.19 | 5 | 1.22 |
| 5 | 15,825 | Class-marked | Epithelial mesenchymal transition, up (COL5A1, COL4A1, POSTN, SERPINE1, CCN1, MMP14, THBS1) | 0.27 | 0.04 | 5 | 1.89 |
| 6 | 10,756 | Unmarked | None (markers up: MXD1, EMP1, HSPB8, TMPRSS2) | 0.13 | 0.03 | 1 (CC) | 4.44 |
| 7 | 9,918 | Class-marked | G2/M checkpoint, down (E2F1, BIRC5, ORC6, EZH2, NEK2, CDK1) | 0.03 | 0.02 | 4 | 1.33 |
| 8 | 9,839 | Class-marked | Extracellular structure organisation, down (COL5A1, COL4A1, POSTN, MMP14) | 0.18 | 0.02 | 4 | 1.30 |
| 9 | 6,483 | Lean band (more nuclear) | None | 0.66 | 0.03 | 1 (LC) | 1.35 |
| 10 | 5,424 | Class-marked | TNFa signalling via NFkB, down | 0.02 | 0.07 | 4 | 1.71 |
| 11 | 4,124 | Class-marked | Interferon gamma response, up (IFIT1, CXCL10, IFIT2, MX1, STAT1) | 0.02 | 0.01 | 4 | 8.25 |
| 12 | 2,585 | Unmarked | None (markers up: CCNB1, NEK2, BIRC5, CDK1, CENPF) | 0.01 | 0.00 | 5 | 1.71 |
| 13 | 2,155 | Class-marked | TNFa signalling via NFkB, up | 0.01 | 0.01 | 4 | 1.69 |
| 14 | 2,053 | Class-marked | Interferon gamma response, down | 0.02 | 0.00 | 4 | 3.78 |
| 15 | 735 | Unmarked | None | 0.00 | 0.00 | 4 | 1.81 |

The direction of a lean band is the sign of the mean nuclear share of its cells against all cells.

#### Reading of the step

- **The first axis is the cell-wide lean under both corrections.** PC1 follows the nuclear share of the cell's
  transcripts (0.86) and explains 2.2 % of the variance, against 0.3 to 0.4 % in the null. About 60 % of the
  variance of the nuclear share lies between clusters. The lean is not removed (advisor), so this axis is part
  of the result.
- **The large clusters follow the lean or the RNA-processing genes.** The five largest clusters (88 to 89 % of
  the cells under both corrections) are lean bands, or are marked by RNA splicing and RNA metabolism genes in
  one direction and by secreted or vesicle-transport genes in the other. These are the nuclear-leaning
  RNA-processing genes of the list (§11.2) against its cytoplasm-leaning genes.
- **Depth.** Under `zscore` PC2 follows depth (0.41), and so does PC1 of the null (0.48). Under `depth` no PC of
  the data or of the null follows depth (0.04, 0.02). The lean axis is the same under both.
- **No solid substate under either correction.** No class-marked cluster repeats in both transcript halves at
  the threshold of 0.3; the closest are the EMT cluster (0.26 and 0.27) and, under `depth`, two large clusters
  (0.29). Lean bands repeat up to 0.41 (`zscore`) and 0.66 (`depth`). The halves carry half the transcripts, so
  these overlaps understate repeatability.
- **Programs with a cytoplasm-shifted cluster under both corrections.** EMT (cluster 5 under both: 14,510 and
  15,825 cells, all five samples, absent from the null, about 1.9 times chance in the tissue) and interferon
  (5,058 and 4,124 cells, four samples, 5.2 and 8.3 times chance in the tissue, Jaccard with the halves 0.02).
  Under `depth` there are also a TNFa cluster (13) and a cluster with proliferation genes as markers (12,
  unmarked); both are small and do not repeat in the halves.
- **Clusters with a program shifted to the nucleus.** EMT, interferon, TNFa and the proliferation genes each
  have a cluster in which the genes of the program are the markers shifted to the nucleus: clusters 8, 12, 9
  and 11 under `zscore` (11 is unmarked, with CCNB1, NEK2, BIRC5 and CDK1 as markers); 8, 14, 10 and 7 under
  `depth` (8 carries the collagen and matrix genes of EMT under the class extracellular structure
  organisation). Whether these are states or cells in which sparse transcripts of the program happened to be
  counted in the nucleus is open (§10).
- **Sample effect.** The samples mix in the graph (4.3 to 4.7 samples among the neighbours of a cell). LC
  stands apart under both corrections (7.0 and 6.0 times chance, and one LC band); a cluster of 11,000 to
  12,000 cells is mostly CC under both (markers MXD1, EMP1, HSPB8, TMPRSS2).
- **The two corrections give related but not equal clusterings** (ARI 0.50).

Limits: the types and classes come from cluster means, not from a test per cell; the reference resolution 1.0
is not a choice; the annotation of the clusters, with resolution and labels reviewed for this score, is step 5R
(§11.4).

### 11.4 Step 5R: resolution, annotation and figures under both corrections (run 2026-11-23)

Run locally, about 3 min per run; output in `output/1_exploration/ncd/raw_ratio/5_annotation/`, all tables as
text in its `summary.txt`. Procedure in §6.5. 596,389 cells, 500 genes, 110 gene classes tested, both
corrections through the same steps. Neither correction is preferred here.

**Initial run** (`CONFIG` empty; log `raw_ratio/logs/5_annotation_initial.log`). The recomputed cluster means
equal those of step 4R (largest difference 5e-5). No cluster is solid at any resolution under either
correction, so the sweep rule returned the smallest resolution, 0.5, with six clusters under each correction:
the clusters of the cell-wide lean, EMT and its mirror (`zscore`) or one LC cluster (`depth`).

Resolution sweep, `zscore`:

| Resolution | Clusters | Follow expression level (cells) | Class-marked (cells) | Distinct classes | Repeated on both halves | Also in the null | Solid | ARI of the halves | Cramér's V with sample | Spatial ratio |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.5 | 6 | 3 (96%) | 2 (3%) | 2 | 4 | 4 | 0 | 0.25 | 0.17 | 1.10 |
| 0.8 | 11 | 4 (59%) | 6 (41%) | 5 | 3 | 6 | 0 | 0.18 | 0.25 | 1.18 |
| 1.0 | 14 | 4 (57%) | 8 (42%) | 6 | 1 | 6 | 0 | 0.10 | 0.25 | 1.19 |
| 1.2 (used) | 20 | 5 (53%) | 11 (45%) | 8 | 2 | 7 | 0 | 0.11 | 0.30 | 1.21 |
| 1.5 | 25 | 5 (41%) | 14 (50%) | 12 | 4 | 6 | 0 | 0.13 | 0.27 | 1.26 |

Resolution sweep, `depth`:

| Resolution | Clusters | Follow expression level (cells) | Class-marked (cells) | Distinct classes | Repeated on both halves | Also in the null | Solid | ARI of the halves | Cramér's V with sample | Spatial ratio |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.5 | 6 | 4 (97%) | 2 (3%) | 1 | 3 | 3 | 0 | 0.25 | 0.20 | 1.09 |
| 0.8 | 8 | 4 (87%) | 4 (13%) | 4 | 3 | 5 | 0 | 0.22 | 0.14 | 1.14 |
| 1.0 | 16 | 5 (78%) | 8 (20%) | 6 | 4 | 5 | 0 | 0.18 | 0.21 | 1.17 |
| 1.2 (used) | 19 | 4 (48%) | 11 (49%) | 7 | 2 | 5 | 0 | 0.13 | 0.22 | 1.21 |
| 1.5 | 23 | 4 (38%) | 15 (58%) | 11 | 2 | 2 | 0 | 0.13 | 0.23 | 1.27 |

Reading of the sweep: the number of class-marked clusters and of distinct classes grows with the resolution
under both corrections; the agreement of the two transcript halves falls from 0.25 to 0.10 to 0.13; the
clusters that the null also shows are the large ones at every resolution.

**Audit: resolution.** Chosen by content, with the rule of the cytoplasmic analysis (the smallest resolution
that separates the programs), because the sweep rule cannot separate the resolutions without a solid cluster.

| Resolution | `zscore` | `depth` |
|---|---|---|
| 0.5 | EMT and its mirror only | EMT only |
| 0.8 | Interferon is merged with the CC-dominated EMP1 / MXD1 cluster; no proliferation cluster | EMT with mirror, interferon; no TNFa and no proliferation cluster |
| 1.0 | EMT and interferon with mirrors, TNFa; no cluster of the E2F / G2M genes; mitotic genes without a class | The same programs and an E2F / G2M cluster (9,918 cells); mitotic genes without a class |
| 1.2 | Every program is a cluster: EMT, interferon and the inflammatory genes with their mirrors, E2F / G2M (12,107 cells), mitosis, TNFa | The same programs (E2F / G2M 15,836 cells) |
| 1.5 | No further program; 9 clusters of 30,000 cells or more instead of 6; more clusters without a class | No further program; 8 clusters of 30,000 cells or more instead of 6 |

Resolution 1.2 for both corrections. Its cost: small clusters without a class (two under each correction, 429
to 1,253 cells).

**Audit: the flag.** The cut of 0.6 is kept. Over all resolutions and both corrections, the program clusters
have |rho| of at most 0.49 and the clusters of the cell-wide lean 0.88 to 0.98. The remaining large clusters
form a continuous band between them (0.54 to 0.77), so no value separates better than 0.6. One pair of matched
clusters lies on the cut (`zscore` 2: -0.62; `depth` 1: -0.58; same markers, 69 % of the cells of the first in
the second) and got one label by hand.

**Audit: labels.** Every cluster is named by the gene class of its specific markers and their direction. The
reasons per cluster are in `CONFIG` of `raw_ratio/5_annotation.py`. Decisions beyond the automatic rule:

- The same label for clusters with the same markers under the two corrections, also where the class passes
  q 0.01 under one correction only (mitosis, the inflammatory pair, the EMP1 / MXD1 cluster, the
  nucleus-leaning cluster of the lean). The columns "Type" and "Class of the markers" below show what was
  tested for each label under each correction.
- "RNA splicing genes cytoplasmic (low depth)": three clusters under `zscore` and one under `depth` with the
  class RNA splicing shifted to the cytoplasm and a median depth of 169 to 217 transcripts (all cells: 287).
  With few transcripts most pairs are empty (L = 0); after centring, a gene that is nuclear on average then
  scores above its mean. A depth effect, present under both corrections.
- LC-specific labels: 64 to 82 % of their cells from LC, median depth 918 to 1,576 transcripts.

Labels, `zscore` (resolution 1.2):

| Label | Clusters | Cells | Type | Class of the markers (q) | rho | Jaccard halves / null | Samples | Spatial | Median depth | Nuclear share |
|---|---|---|---|---|---|---|---|---|---|---|
| RNA splicing genes cytoplasmic (low depth) | 2 4 5 | 204,028 (34.2%) | class-marked | Rna splicing to the cytoplasm (8.9e-5); Vesicle mediated transport to the nucleus (4.6e-3) | -0.38 | 0.39 / 0.40 | 4 | 1.11 | 181 | 0.49 |
| RNA splicing, nuclear | 3 | 92,475 (15.5%) | class-marked | Rna splicing to the nucleus (1.0e-3) | 0.39 | 0.25 / 0.22 | 5 | 1.09 | 392 | 0.53 |
| EMT / matrix | 6 | 15,891 (2.7%) | class-marked | Epithelial mesenchymal transition to the cytoplasm (5.7e-9) | 0.23 | 0.26 / 0.04 | 5 | 1.89 | 253 | 0.45 |
| Differentiation / stress (EMP1, MXD1) | 8 | 14,348 (2.4%) | class-marked | Myc targets v1 to the nucleus (2.8e-3) | 0.17 | 0.25 / 0.05 | 1 | 3.72 | 191 | 0.35 |
| E2F / G2M, nuclear | 9 | 12,107 (2.0%) | class-marked | G2m checkpoint to the nucleus (9.0e-6) | -0.36 | 0.05 / 0.03 | 4 | 1.31 | 307 | 0.57 |
| EMT / matrix, nuclear | 10 | 9,918 (1.7%) | class-marked | secreted genes (name-based) to the nucleus (2.1e-6) | -0.49 | 0.21 / 0.03 | 4 | 1.40 | 252 | 0.56 |
| TNFa / immediate early, nuclear | 12 | 5,906 (1.0%) | class-marked | Tnfa signaling via nfkb to the nucleus (3.3e-4) | -0.36 | 0.02 / 0.04 | 4 | 1.70 | 221 | 0.55 |
| Interferon | 13 | 4,364 (0.7%) | class-marked | Interferon gamma response to the cytoplasm (1.1e-13) | 0.10 | 0.10 / 0.01 | 4 | 7.31 | 243 | 0.45 |
| Inflammatory (ITGB2, FCGBP) | 15 | 2,809 (0.5%) | class-marked | Inflammatory response to the cytoplasm (9.7e-3) | -0.05 | 0.01 / 0.01 | 4 | 1.77 | 221 | 0.46 |
| Interferon, nuclear | 16 | 2,438 (0.4%) | class-marked | Interferon gamma response to the nucleus (3.0e-10) | -0.27 | 0.05 / 0.01 | 4 | 3.75 | 237 | 0.56 |
| Inflammatory (ITGB2, FCGBP), nuclear | 17 | 1,025 (0.2%) | class-marked | Inflammatory response to the nucleus (1.2e-3) | -0.17 | 0.00 / 0.00 | 4 | 1.78 | 209 | 0.54 |
| RNA metabolism genes relatively nuclear (expression-level) | 0 | 107,586 (18.0%) | follows expression level | secreted genes (name-based) to the cytoplasm (3.8e-3) | -0.94 | 0.39 / 0.22 | 5 | 1.27 | 355 | 0.67 |
| RNA metabolism genes relatively cytoplasmic (expression-level) | 1 | 97,980 (16.4%) | follows expression level | Metabolism of rna to the cytoplasm (2.3e-3) | 0.97 | 0.56 / 0.16 | 5 | 1.21 | 385 | 0.32 |
| LC-specific, nucleus-leaning (high depth) | 7 | 14,373 (2.4%) | follows expression level | none | -0.77 | 0.59 / 0.14 | 1 | 1.17 | 918 | 0.66 |
| LC-specific, cytoplasm-leaning (high depth) | 11 | 6,500 (1.1%) | follows expression level | secreted genes (name-based) to the nucleus (3.8e-3) | 0.85 | 0.08 / 0.02 | 2 | 1.47 | 1545 | 0.18 |
| Mitosis (CCNB1, CDK1) | 14 | 3,507 (0.6%) | unmarked | none | 0.08 | 0.05 / 0.01 | 4 | 1.59 | 247 | 0.46 |
| Unmarked | 18 19 | 1,134 (0.2%) | unmarked | none | -0.36 | 0.00 / 0.00 | 4 | 1.02 | 187 | 0.52 |

First markers of the labels, `zscore`:

| Label | Shifted to the cytoplasm | Shifted to the nucleus |
|---|---|---|
| RNA splicing genes cytoplasmic (low depth) | LENG8, PABPC1L, NOTCH2NLA, SOST, DDX3X, OGT, SRSF2, SDHA | YWHAZ, HSPA8, EEF1G, RHOA, LAMP1, SOD1, RAN, ADIPOR1 |
| RNA splicing, nuclear | EEF1G, YWHAZ, HSPA8, LAMP1, APP, SOD1, TUBB, RAN | LENG8, PABPC1L, NOTCH2NLA, SOST, OGT, DDX3X, KCNC3, SDHA |
| EMT / matrix | COL5A1, COL4A1, POSTN, SERPINE1, SULF1, CCN1, MMP14, THBS1 | CASP7, CDH1, SH3BGRL2, MAL2, ADIPOR1, LAD1, TFRC, PCNA |
| Differentiation / stress (EMP1, MXD1) | MXD1, EMP1, HSPB8, TMPRSS2, SH3BGRL2, BCL2L1, CDKN1A, TNIP1 | TUBB, FBL, DST, PCNA, NME1, PARK7, PRKDC, HSPD1 |
| E2F / G2M, nuclear | KCNC3, SF3B1, IDUA, APOL2, RGPD6, MLPH, GYS1, CFB | TYMS, TONSL, E2F1, ORC6, EZH2, BIRC5, CCNB1, CDK1 |
| EMT / matrix, nuclear | NUP62, TNFRSF12A, FHL2, METTL3, ORC6, E2F1, CASP7, VPS13B | COL5A1, COL4A1, SERPINE1, POSTN, MMP14, SULF1, THBS1, NREP |
| TNFa / immediate early, nuclear | IDUA, CEP170, MLPH, ABCA3, KAT2A, ZSCAN16, TARDBP, EMSY | EGR3, CCN1, FHL2, HSPB8, NR4A1, STAT5A, THBS1, SRF |
| Interferon | IFIT1, CXCL10, GBP1, IFIT2, MX1, STAT1, TNFSF10, TAP1 | PRKDC, CUL5, PINK1, MAL2, FMN1, USP7, SLC39A9, SLC35E1 |
| Inflammatory (ITGB2, FCGBP) | ITGB2, FCGBP, STAT5A, EGR3, SGK1, MMP14, CTSL, GRN | CENPB, COBLL1, BLVRA, RUBCN, RNF187, NDRG1, ATP5F1C, MED12 |
| Interferon, nuclear | NAA15, LENG8, OGT, SOST, PABPC1L, NOTCH2NLA, VPS13B, LRBA | IFIT1, CXCL10, GBP1, MX1, IFIT2, TNFSF10, STAT1, TAP1 |
| Inflammatory (ITGB2, FCGBP), nuclear | CENPB, BAIAP2, TPBG, ZNF326, PTCD3, DVL1, RUBCN, TIMM50 | ITGB2, FCGBP, GRN, SGK1, MMP14, HIF1A, CBFB, SLC40A1 |
| RNA metabolism genes relatively nuclear (expression-level) | ITGB2, UBD, CXCL9, IFIT2, POSTN, CXCL10, FCGBP, ORC6 | EEF1G, NOTCH2NLA, H3F3B, HNRNPH1, HNRNPD, YWHAZ, RAC1, SRSF1 |
| RNA metabolism genes relatively cytoplasmic (expression-level) | EEF1G, H3F3B, YWHAZ, RAC1, HNRNPD, PKM, EIF3C, TUBB | POSTN, COL5A1, COL4A1, ITGB2, FCGBP, CXCL10, CXCL9, IFIT2 |
| LC-specific, nucleus-leaning (high depth) | EGR3, VPS13A, E2F1, NEK2, ASPM, ORC6, CENPF, NES | EEF1G, CLPTM1L, RAC1, YWHAZ, EPCAM, PDIA4, ANXA2, PKM |
| LC-specific, cytoplasm-leaning (high depth) | EEF1G, RAC1, CLPTM1L, CTTN, HNRNPH1, YWHAZ, PDXDC1, PKM | NES, FHL2, FCGBP, VPS13A, COL5A1, EGR3, SERPINE1, SULF1 |
| Mitosis (CCNB1, CDK1) | CCNB1, NEK2, BIRC5, KNSTRN, KPNA2, CENPF, ASPM, CDK1 | EIF4A1, UNG, SOCS3, GADD45A, TOP2B, CCND1, MCM3, TSPAN3 |
| Unmarked | KCNC3, DVL1, LENG8, CHKA, ATXN2L, SOST, KDM4A, PABPC1L | EIPR1, TUBB, RANBP9, PKM, LDHA, HNRNPUL1, HECA, EIF4G1 |

Labels, `depth` (resolution 1.2):

| Label | Clusters | Cells | Type | Class of the markers (q) | rho | Jaccard halves / null | Samples | Spatial | Median depth | Nuclear share |
|---|---|---|---|---|---|---|---|---|---|---|
| RNA splicing, nuclear | 4 5 | 114,247 (19.2%) | class-marked | Rna splicing to the nucleus (6.8e-6) | 0.12 | 0.33 / 0.27 | 5 | 1.15 | 296 | 0.57 |
| RNA splicing genes cytoplasmic (low depth) | 1 | 105,975 (17.8%) | class-marked | Rna splicing to the cytoplasm (7.3e-5) | -0.58 | 0.30 / 0.19 | 4 | 1.07 | 217 | 0.54 |
| EMT / matrix | 6 | 19,790 (3.3%) | class-marked | Epithelial mesenchymal transition to the cytoplasm (2.0e-7) | 0.32 | 0.24 / 0.05 | 5 | 1.97 | 240 | 0.44 |
| E2F / G2M, nuclear | 7 | 15,836 (2.7%) | class-marked | G2m checkpoint to the nucleus (8.5e-6) | -0.21 | 0.10 / 0.03 | 4 | 1.32 | 309 | 0.56 |
| EMT / matrix, nuclear | 9 | 10,647 (1.8%) | class-marked | External encapsulating structure organization to the nucleus (1.0e-6) | -0.33 | 0.21 / 0.03 | 4 | 1.33 | 263 | 0.56 |
| TNFa / immediate early, nuclear | 11 | 6,826 (1.1%) | class-marked | Tnfa signaling via nfkb to the nucleus (2.5e-4) | -0.17 | 0.03 / 0.07 | 4 | 1.65 | 229 | 0.54 |
| Mitosis (CCNB1, CDK1) | 12 | 5,821 (1.0%) | class-marked | Myc targets v1 to the cytoplasm (2.5e-3) | 0.20 | 0.04 / 0.01 | 5 | 1.61 | 259 | 0.45 |
| Interferon | 13 | 5,596 (0.9%) | class-marked | Interferon gamma response to the cytoplasm (4.4e-12) | 0.26 | 0.04 / 0.01 | 4 | 6.13 | 247 | 0.43 |
| Interferon, nuclear | 14 | 3,131 (0.5%) | class-marked | Interferon gamma response to the nucleus (4.4e-12) | -0.13 | 0.06 / 0.01 | 4 | 2.87 | 260 | 0.55 |
| Inflammatory (ITGB2, FCGBP) | 15 | 2,789 (0.5%) | class-marked | Tnfa signaling via nfkb to the cytoplasm (2.5e-4) | 0.11 | 0.01 / 0.02 | 4 | 1.53 | 228 | 0.46 |
| RNA metabolism genes relatively cytoplasmic (expression-level) | 0 3 | 189,747 (31.8%) | follows expression level | Interferon to the nucleus (6.6e-3) | 0.93 | 0.55 / 0.35 | 5 | 1.09 | 300 | 0.36 |
| RNA metabolism genes relatively nuclear (expression-level) | 2 | 89,830 (15.1%) | follows expression level | none | -0.93 | 0.48 / 0.14 | 5 | 1.39 | 361 | 0.68 |
| LC-specific, nucleus-leaning (high depth) | 10 | 7,746 (1.3%) | follows expression level | none | -0.68 | 0.64 / 0.04 | 1 | 1.30 | 1576 | 0.70 |
| Differentiation / stress (EMP1, MXD1) | 8 | 15,223 (2.6%) | unmarked | none | 0.26 | 0.23 / 0.06 | 1 | 3.63 | 189 | 0.34 |
| Unmarked | 16 17 | 2,296 (0.4%) | unmarked | none | -0.07 | 0.01 / 0.02 | 4 | 1.07 | 204 | 0.50 |
| Inflammatory (ITGB2, FCGBP), nuclear | 18 | 889 (0.1%) | unmarked | none | 0.05 | 0.00 / 0.00 | 4 | 2.27 | 219 | 0.52 |

First markers of the labels, `depth`:

| Label | Shifted to the cytoplasm | Shifted to the nucleus |
|---|---|---|
| RNA splicing, nuclear | EEF1G, LAMP1, EPCAM, DSG2, APP, YWHAZ, PDIA4, HSPA8 | LENG8, PABPC1L, NOTCH2NLA, SOST, KCNC3, OGT, SF3B1, HNRNPH1 |
| RNA splicing genes cytoplasmic (low depth) | LENG8, PABPC1L, SOST, KCNC3, SRSF2, KAT2A, NOTCH2NLA, SUGP2 | EEF1G, YWHAZ, LDHA, H3F3B, RAC1, ANXA2, NDRG1, CDKN1A |
| EMT / matrix | COL5A1, COL4A1, POSTN, SERPINE1, CCN1, SULF1, MMP14, ITGB6 | SH3BGRL2, MAL2, CASP7, GSR, GOT1, PCNA, DHFR, EPCAM |
| E2F / G2M, nuclear | KCNC3, CEP170, APOL2, SF3B1, RGPD6, GYS1, IDUA, TOP2B | TYMS, TONSL, E2F1, EZH2, ORC6, BIRC5, CCNB1, CHAF1A |
| EMT / matrix, nuclear | NUP62, TNFRSF12A, FHL2, ORC6, CASP7, IARS2, SREBF2, NTN4 | COL5A1, COL4A1, SERPINE1, POSTN, MMP14, SULF1, THBS1, NREP |
| TNFa / immediate early, nuclear | CEP170, APOL1, IDUA, BLVRA, MLPH, MEF2A, TRIM25, ABCA3 | CCN1, EGR3, FHL2, HSPB8, NR4A1, STAT5A, NTN4, THBS1 |
| Mitosis (CCNB1, CDK1) | CCNB1, BIRC5, NEK2, KNSTRN, KPNA2, CENPF, CDK1, ASPM | UNG, SOCS3, EPAS1, E2F1, CCND1, IMPDH2, SMARCC1, TOP2B |
| Interferon | IFIT1, CXCL10, GBP1, IFIT2, MX1, TNFSF10, STAT1, TAP1 | CUL5, PRKDC, PINK1, MAL2, ZNF592, COBLL1, SLC35E1, ADAM9 |
| Interferon, nuclear | PINK1, NAA15, CUL5, NCOR2, TNFRSF12A, HYOU1, SLC35E1, DSG2 | IFIT1, CXCL10, GBP1, MX1, IFIT2, TAP1, TNFSF10, STAT1 |
| Inflammatory (ITGB2, FCGBP) | ITGB2, FCGBP, STAT5A, EGR3, SGK1, MMP14, GRN, CTSL | TRIM25, DVL1, CENPB, RUBCN, COBLL1, PAIP2, BAIAP2, ATP5F1C |
| RNA metabolism genes relatively cytoplasmic (expression-level) | EEF1G, H3F3B, HNRNPH1, NOTCH2NLA, HNRNPD, RAC1, YWHAZ, PKM | POSTN, COL4A1, COL5A1, MXD1, ITGB2, CXCL10, IFIT1, IFIT2 |
| RNA metabolism genes relatively nuclear (expression-level) | KCNC3, ABCD1, IDUA, TONSL, KAT2A, FCGBP, VPS13A, CXCL9 | EEF1G, H3F3B, YWHAZ, RAC1, TUBB, LDHA, EIF3C, HNRNPA1L2 |
| LC-specific, nucleus-leaning (high depth) | EGR3, NEK2, ASPM, CENPF, NES, CDK1, VPS13A, SULF1 | EEF1G, CLPTM1L, CTTN, RAC1, PDXDC1, CD46, HNRNPH1, SDHA |
| Differentiation / stress (EMP1, MXD1) | MXD1, EMP1, HSPB8, TMPRSS2, SH3BGRL2, CDKN1A, BCL2L1, TNIP1 | TUBB, DST, FBL, NME1, PARK7, PCNA, IMPDH2, FLOT2 |
| Unmarked | KCNC3, MACC1, PDCD6, KLF5, PDXDC1, PRPSAP1, POLR2H, KAT2A | EIPR1, STXBP5, SEMA4C, TRIM25, ELMOD2, HECA, RANBP9, MX1 |
| Inflammatory (ITGB2, FCGBP), nuclear | CENPB, BAIAP2, ERRFI1, DVL1, RUBCN, NDRG1, SMC3, RBMS2 | ITGB2, FCGBP, GRN, SGK1, MMP14, HIF1A, LGMN, TYK2 |

Columns: rho = `expression_rho` of the label; Jaccard = the smaller of the best overlaps with the two transcript
halves, and the best overlap with a cluster of the null; Samples = samples that contribute at least half their
expected share; Spatial = same-label tissue neighbours over chance.

**What the labels show.**

- **Programs.** EMT / matrix, interferon, E2F / G2M (shifted to the nucleus), TNFa / immediate early (shifted
  to the nucleus), mitosis and the inflammatory genes are labels under both corrections, together 9.7 %
  (`zscore`) and 12.0 % (`depth`) of the cells including the mirrors. Their markers are localisation markers
  (93 to 100 % of the markers shifted to the cytoplasm differ in the score among the detecting cells).
- **Mirrors.** EMT, interferon and the inflammatory genes each have a label with the same genes shifted to the
  nucleus. The mirror cells have a higher nuclear share of all transcripts (0.52 to 0.56) than the program cells
  (0.43 to 0.46; all cells 0.51) at a similar depth.
- **The large labels** (`zscore` 84 %, `depth` 84 % of the cells) are the two labels of the cell-wide lean and
  the two RNA-splicing labels. All of them are also found in the null (Jaccard 0.14 to 0.40); no program label
  is (at most 0.07).
- **The lean.** The cytoplasm-leaning and the nucleus-leaning label differ in the nuclear share of the
  transcripts (0.32 and 0.67 under `zscore`, 0.36 and 0.68 under `depth`) and equally in the nucleus share of
  the cell area (0.35 and 0.68; 0.38 and 0.68). The score cannot separate a biological lean from the geometry
  of the segmentation.
- **Repeatability.** No label is solid. The best Jaccard with a transcript half among the program labels:
  EMT / matrix 0.26 and 0.24, its mirror 0.21 and 0.21, the EMP1 / MXD1 label 0.25 and 0.23; all other program
  labels 0.10 or less.
- **Space and neighbours.** Interferon is the most spatially clustered label (7.3 and 6.1 times chance), then
  its mirror (3.8 and 2.9) and the EMP1 / MXD1 label (3.7 and 3.6, 74 to 75 % of its cells from CC).
  EMT / matrix cells lie closer to the tumor boundary and to fibroblasts (15 and 20 um under `zscore`, 16 and
  21 um under `depth`; all cells 24 and 37 um); the EMP1 / MXD1 cells lie farther from both (48 and 74 um).
- **Cytoplasmic substates** (reported only). The overall agreement is near zero (ARI 0.012 and 0.014), because
  most cells are in the large labels. The program labels match: EMT / matrix is 67 % and 60 % "Stroma border",
  interferon 65 % and 62 % "Interferon", mitosis 67 % and 62 % "G2/M", the EMP1 / MXD1 label 55 % "Stress
  response", the inflammatory label 35 % and 32 % "Myeloid border", E2F / G2M nuclear 28 % "S-phase". The
  mirrors do not match a cytoplasmic substate.

**The two annotations side by side** (no ranking):

| Measure | `zscore` | `depth` |
|---|---|---|
| Clusters | 20 | 19 |
| Labels | 17 | 16 |
| Class-marked labels | 11 | 10 |
| Cells in class-marked labels | 61.3% | 48.7% |
| Labels that follow expression level | 4 | 3 |
| Cells in them | 38.0% | 48.2% |
| Cells in unmarked labels | 0.8% | 3.1% |
| Solid labels | 0 | 0 |
| Labels also in the null (Jaccard 0.1 or more) | 5 | 4 |
| Median Jaccard with the halves, class-marked labels | 0.10 | 0.08 |
| Median spatial ratio, class-marked labels | 1.77 | 1.57 |
| Median graph neighbours with the same label over chance, class-marked | 36.1 | 39.5 |
| The same, all cells | 3.56 | 3.62 |
| Silhouette, all cells | 0.016 | -0.002 |
| Median marker strength, class-marked | 0.117 | 0.076 |
| Cramér's V of label and sample | 0.28 | 0.20 |
| Variance of log depth between labels | 23.3% | 8.6% |
| Variance of the nuclear share between labels | 53.7% | 56.0% |
| ARI with the cytoplasmic substates | 0.012 | 0.014 |
| AMI with the cytoplasmic substates | 0.039 | 0.041 |

**Correspondence of the two label sets.** ARI 0.33; 62.9 % of the cells have the same label under both
corrections. The program labels and their mirrors keep 64 to 90 % of their cells; the large labels are divided
differently.

| Label under `zscore` | Share of its cells with the same label under `depth` | Largest other label under `depth` |
|---|---|---|
| RNA splicing genes cytoplasmic (low depth) | 40% | RNA metabolism genes relatively cytoplasmic (expression-level) (39%) |
| RNA splicing, nuclear | 65% | RNA splicing genes cytoplasmic (low depth) (17%) |
| EMT / matrix | 90% | RNA metabolism genes relatively cytoplasmic (expression-level) (4%) |
| Differentiation / stress (EMP1, MXD1) | 81% | RNA metabolism genes relatively cytoplasmic (expression-level) (9%) |
| E2F / G2M, nuclear | 80% | RNA metabolism genes relatively nuclear (expression-level) (7%) |
| EMT / matrix, nuclear | 87% | RNA splicing genes cytoplasmic (low depth) (5%) |
| TNFa / immediate early, nuclear | 81% | RNA splicing genes cytoplasmic (low depth) (6%) |
| Interferon | 84% | RNA splicing genes cytoplasmic (low depth) (8%) |
| Inflammatory (ITGB2, FCGBP) | 74% | RNA splicing genes cytoplasmic (low depth) (10%) |
| Interferon, nuclear | 78% | RNA splicing genes cytoplasmic (low depth) (9%) |
| Inflammatory (ITGB2, FCGBP), nuclear | 64% | RNA splicing genes cytoplasmic (low depth) (17%) |
| RNA metabolism genes relatively nuclear (expression-level) | 67% | RNA splicing, nuclear (28%) |
| RNA metabolism genes relatively cytoplasmic (expression-level) | 94% | Differentiation / stress (EMP1, MXD1) (1%) |
| LC-specific, nucleus-leaning (high depth) | 49% | RNA metabolism genes relatively nuclear (expression-level) (28%) |
| LC-specific, cytoplasm-leaning (high depth) | no such label | RNA metabolism genes relatively cytoplasmic (expression-level) (100%) |
| Mitosis (CCNB1, CDK1) | 86% | RNA splicing genes cytoplasmic (low depth) (7%) |
| Unmarked | 68% | RNA splicing genes cytoplasmic (low depth) (13%) |

**Audit of the refined run.** Independent code recomputed, for both corrections: the cells per label, the
markers and the class of three labels with their enrichment p value, `expression_rho`, the Jaccard overlaps with
the halves and the null, the median depth, Cramér's V of label and sample, the solid rule and the ARI of the two
label sets. No difference (33 comparisons). In the audit of steps 2R to 5R of the same day the check was
extended to every label and to the resolution sweep (452 further comparisons, no difference), the step was rerun
(tables identical) and the tables of this section were compared with the output (423 numbers). Every kind of
figure was opened. Two layouts were fixed in `shared/annotation_utils.py` (the legend of the tissue map lay over
the tissue; the title of the marker dot plot lay over a panel title) and the step was rerun: all tables
identical. Known and left: in `comparison/comparison.png` the names of labels that lie close together overlap.

Limits: markers and classes come from cluster means, not from a test per cell; the resolution and the labels
are a reviewed choice, not the result of a rule; the halves carry half the transcripts, so their overlap
understates repeatability.

### 11.5 Step 6R: link of the labels to tumor stress under both corrections (run 2026-11-23)

`raw_ratio/6_stress.py`, local, 19 min; procedure §6.6; files in `6_stress/`. All 596,389 cells have a row in
the stress table. 5,666 spatial blocks, 100 resamples. Analysed cells: 596,389 under both corrections (no label
left out); 579,310 and 570,986 for the cytoplasmic and nuclear reference labels. Neither correction is
preferred here.

Audit by Claude (2026-11-23): for seven axes and both corrections Cramér's V, the pooled and the
Mantel-Haenszel log2 odds ratio of three labels, the R2 beyond sample and the median z of one label were
recomputed from the stress table and the labels with separate code, and both contingency tables rebuilt: no
difference (152 comparisons; in the final audit of the same day extended to every label, 530 comparisons, no
difference). The 16 reference tables equal those written by step 6 of the pseudo-count
analysis (same cells, reference labels, code and seed). A quick run passed before the full run. The inputs
(stress tables, the two imported modules, steps 2R to 5R) are unchanged; the tables of steps 2R to 5R were
compared by checksum after the run. In the final audit the step was rerun in full (all tables identical), the
two reproducibility flags and the counts of the comparison table were rebuilt from the label tables, and every
number of this section was compared with the tables (306 comparisons; seven odds ratios and one gain were off
by 0.1 or 0.001 from rounding twice and are corrected).

#### Strength of the link (labels)

Median over the axes of a set, largest value in brackets. "Env" here is the 18 environmental axes without
cell shape.

| Measure | NCD labels, `zscore` | NCD labels, `depth` | Cytoplasmic substates | Nuclear substates |
|---|---|---|---|---|
| Cells analysed | 596,389 | 596,389 | 579,310 | 570,986 |
| Labels | 17 | 16 | 10 | 11 |
| Env: R2 beyond sample | 0.008 (0.038) | 0.009 (0.032) | 0.038 (0.084) | 0.020 (0.048) |
| Env: R2 beyond sample, depth, nuclear share | 0.007 (0.020) | 0.008 (0.021) | 0.037 (0.082) | 0.019 (0.048) |
| Env: Cramér's V | 0.19 (0.26) | 0.16 (0.22) | 0.24 (0.34) | 0.18 (0.26) |
| Env: AMI | 0.015 (0.027) | 0.011 (0.020) | 0.021 (0.042) | 0.012 (0.025) |
| Env: pairs reproducible within sample | 54 | 50 | 70 | 54 |
| Env: of them with absolute log2 OR above 1 | 25 | 23 | 44 | 28 |
| Env: labels with such a pair | 13 | 9 | 8 | 7 |
| Signature: R2 beyond sample | 0.015 (0.024) | 0.014 (0.026) | 0.072 (0.115) | 0.069 (0.089) |
| Signature: R2 beyond sample, depth, nuclear share | 0.005 (0.023) | 0.006 (0.026) | 0.068 (0.114) | 0.065 (0.095) |
| Signature: Cramér's V | 0.17 (0.23) | 0.17 (0.18) | 0.30 (0.40) | 0.27 (0.33) |
| Signature: AMI | 0.012 (0.020) | 0.011 (0.012) | 0.033 (0.058) | 0.027 (0.042) |
| Signature: pairs reproducible within sample | 25 | 21 | 22 | 22 |
| Signature: of them with absolute log2 OR above 1 | 14 | 12 | 13 | 11 |
| Signature: labels with such a pair | 12 | 10 | 9 | 9 |
| Environmental stress subtypes: V / AMI | 0.129 / 0.022 | 0.106 / 0.015 | 0.152 / 0.032 | 0.106 / 0.017 |
| Environmental stress subtypes: pairs reproducible, of them within sample | 22, 12 | 14, 9 | 17, 10 | 13, 7 |
| Expression stress subtypes: V / AMI | 0.115 / 0.013 | 0.113 / 0.013 | 0.234 / 0.048 | 0.205 / 0.038 |
| Expression stress subtypes: pairs reproducible, of them within sample | 21, 13 | 17, 13 | 20, 18 | 15, 13 |

- The NCD labels are linked to environmental stress. On Cramér's V, AMI and the number of pairs reproducible
  within sample the link is close to that of the nuclear expression substates (V 0.19 and 0.16 against 0.18; 54
  and 50 pairs against 54). On R2 it is lower: 0.008 and 0.009 against 0.020 for the nuclear and 0.038 for the
  cytoplasmic substates.
- The link to the expression signatures is much weaker than for either expression labelling (R2 0.015 and
  0.014 against 0.07), and most of it goes with depth and nuclear share (0.005 and 0.006 beyond them).
- **Cell shape.** With `nucleus_ratio` the labels reach R2 0.36 (`zscore`) and 0.38 (`depth`), and V 0.63 and
  0.68. Beyond depth and nuclear share 0.001 is left. The labels of the cell-wide lean are, on the stress
  axes, labels of the nucleus share of the cell area: log2 odds ratio of the High group +4.3 / +4.2 ("RNA
  metabolism genes relatively nuclear") and -5.3 / -4.6 ("relatively cytoplasmic"). `cell_area` has R2 0.12
  and 0.03 (beyond depth and nuclear share 0.011 and 0.015); the two granule axes 0.15 to 0.17 and 0.08 to
  0.09 (beyond them 0.005 to 0.010).
- The intervals of R2 are narrow (for example `fibroblast_dist` 0.021, 0.020 to 0.023, under `zscore`). The
  axes with the largest R2 outside cell shape: crowding (0.038 and 0.032), IFNG (0.024 and 0.026), cells within
  30 um (0.022 and 0.025), `fibroblast_dist` (0.021 and 0.023).

#### Which labels carry the link

Pairs reproducible within sample, without the cell-shape axes, as environmental + signature axes. Odds ratios
are pooled log2 values, `zscore` / `depth`.

| Label | `zscore` | `depth` | Main associations |
|---|---|---|---|
| EMT / matrix | 16 + 2 | 16 + 2 | Near fibroblasts (`fibroblast_dist` -2.2 / -2.0; stratified -2.3 / -2.2), tumor boundary (`nontumor_dist` -2.0 / -1.8, `tumor_frac` -1.9 / -1.8), stromal kernel +1.6 / +1.5, near myeloid cells (-1.0 / -1.0); hypoxia and TNFA / NFKB signatures (+1.0 to +1.2). Same sign in all five samples |
| EMT / matrix, nuclear | 5 + 0 | 5 + 0 | The same directions, weaker (`fibroblast_dist` -1.1 / -1.1, `nontumor_dist` -0.9 / -0.9, stromal kernel +0.9 / +0.8) |
| Interferon | 5 + 2 | 6 + 3 | IFNG signature +3.3 / +3.3 (stratified +3.6 / +3.5), TNFA / NFKB +1.5 / +1.5; near myeloid and T cells (`myeloid_dist` -0.7 / -0.8, `tcell_dist` -0.6 / -0.7, immune cells within 50 um +0.6 / +0.7) |
| Interferon, nuclear | 2 + 3 | 0 + 2 | IFNG signature +2.3 / +2.1, TNFA / NFKB +0.8 / +0.7; crowding +0.8 / +0.5 (within sample under `zscore` only) |
| E2F / G2M, nuclear | 2 + 3 | 0 + 3 | Lower TNFA / NFKB, hypoxia and IFNG signatures (-0.7 to -0.9); crowding +0.8 / +0.6 (within sample under `zscore` only) |
| Mitosis (CCNB1, CDK1) | 2 + 0 | 2 + 0 | Crowded neighbourhoods (crowding +0.8 / +0.6, cells within 30 um +0.8 / +0.7) |
| TNFa / immediate early, nuclear | 0 + 2 | 0 + 2 | TNFA / NFKB signature +1.7 / +1.6, hypoxia +0.9 / +0.9; no environmental axis |
| Inflammatory (ITGB2, FCGBP) and its mirror | 0 + 1, 2 + 0 | 0 + 1, 0 + 0 | TNFA / NFKB +0.8 / +0.8; the mirror crowding +0.6 / +0.3 |
| Differentiation / stress (EMP1, MXD1) | 13 + 5 | 13 + 5 | Far from vessels (`vascular_dist` +2.3 / +2.3, vascular kernel -2.3 / -2.3), tumor core, low cytotoxic and stromal kernels (about 2), TNFA / NFKB +2.2 / +2.3. Read with care: 74 to 75 % of the label is CC, the stratified value is carried by CC, and for several of these axes the other samples are near 0 or of the other sign (same sign in 3 or 4 samples; `forest_reproducible.png`) |
| RNA splicing genes cytoplasmic (low depth) | 1 + 1 | 2 + 0 | Crowding +0.8 / +1.0; lower SG-marker score (-1.2 / -0.5). Small cells (`cell_area` -2.2 / -1.3) |
| RNA splicing, nuclear | 0 + 1 | 0 + 1 | No environmental axis outside cell shape |
| Labels of the cell-wide lean (two) | 3 + 2 | 3 + 1 | Crowding: -1.2 / -0.7 for "relatively cytoplasmic", +0.6 / +0.6 for "relatively nuclear" |
| LC-specific labels | 2 + 3 (cytoplasm-leaning; nucleus-leaning 0 + 0) | 3 + 1 (nucleus-leaning) | Cytoplasm-leaning (`zscore` only): less crowding (-4.7, stratified -3.3), heat-shock +3.3 and hypoxia +2.4 signatures. Nucleus-leaning: pooled values up to 4.4 (`k_myeloid`) are mostly differences between samples (stratified +0.4 / +0.5) |
| Unmarked | 1 + 0 | 0 + 0 | Crowding under `zscore` |

- By the type that step 5R gave the label, environmental pairs within sample and without cell shape:
  class-marked labels 46 (`zscore`) and 31 (`depth`), labels that follow expression level 5 and 6, unmarked
  labels 3 and 13. The difference between the corrections in the first and the last number is the EMP1 / MXD1
  label with its 13 pairs, which is class-marked under `zscore` and unmarked under `depth` (§11.4). The nine
  program labels and mirrors have 34 and 29.
- Stress subtypes, pairs enriched reproducibly within sample (share of the label's cells; pooled log2
  enrichment, `zscore` / `depth`): EMT / matrix in "Stromal contact" 36 % / 36 % (+1.1 / +1.1), its mirror
  29 % / 28 % (+0.7 / +0.7); Interferon in "Interferon (IFNG)" 53 % / 51 % (+1.9 / +1.8), its mirror 41 % / 38 %
  (+1.5 / +1.4); EMT / matrix in "Inflammatory (TNFA / NFKB)" 25 % / 27 % (+0.8 / +0.9); TNFa / immediate
  early, nuclear in the same subtype 29 % / 28 % (+1.0 / +1.0); the EMP1 / MXD1 label in "Vascular
  deprivation" 24 % / 24 % (+0.7 / +0.7). EMT / matrix is depleted in "Core isolation" (-1.2 / -1.1).
- Of the pairs reproducible within sample (all axes), 87 are so under both corrections, 33 only under
  `zscore`, 14 only under `depth`; without cell shape and the three other axes 61, 18 and 10. Among the pairs found
  under one correction only are those of the two LC-specific labels (5 and 4), which differ between the
  corrections, and pairs of the mirrors near the threshold.
- Class scores per cell (part D): outside cell shape and granules no partial correlation with an axis exceeds
  0.15 in absolute value (crowding with the vesicle-transport, surface-gene and Myc-target classes, -0.09 to
  -0.15). The link is carried by the small program labels, not by a gradient over all cells.

#### Stress information in the embedding (ridge on the PCs, spatial-block folds)

Median R2 over the axes of a set, largest value in brackets.

| Features | Env without cell shape | Signature |
|---|---|---|
| NCD score, `zscore` | 0.006 (0.049) | 0.012 (0.060) |
| NCD score, `depth` | 0.007 (0.035) | 0.008 (0.014) |
| Nuclear expression | 0.055 (0.132) | 0.186 (0.250) |
| Cytoplasmic expression | 0.080 (0.172) | 0.196 (0.266) |
| Gain over nuclear expression when the NCD score is added, `zscore` | +0.012 (+0.049) | +0.031 (+0.049) |
| Gain over nuclear expression when the NCD score is added, `depth` | +0.013 (+0.044) | +0.020 (+0.042) |
| Gain over nuclear expression when cytoplasmic expression is added | +0.036 (+0.077) | +0.075 (+0.107) |

- Alone, the PCs of the NCD score predict the environmental axes eight to nine times worse than nuclear
  expression (0.006 and 0.007 against 0.055). Exceptions are the axes tied to the score's covariates:
  `nucleus_ratio` 0.44 / 0.45, `cell_area` 0.27 / 0.07, granule count 0.24 / 0.15.
- Added to nuclear expression, the NCD score raises R2 by 0.012 and 0.013 in the median for the environment.
  That is about a third of what cytoplasmic expression adds (0.036). The gain is present in all five samples
  for 5 of the 18 environmental axes under each correction and for all 5 signatures. With the axes
  standardised within sample the gains are 0.016 and 0.017 (cytoplasmic expression 0.047).
- Reading note: L is not free of the expression level (§3.1: detection decides whether a pair differs from 0),
  so a part of this gain can be cytoplasmic or nuclear detection of the 500 genes and not the ratio. The
  analysis does not separate the two.
- Moran's I of the environmental axes on the neighbour graph: 0.11 (`zscore`) and 0.08 (`depth`), against 0.13
  on the nuclear and 0.16 on the cytoplasmic expression graph.
- Leave-one-sample-out R2 is negative for all 18 environmental axes with the NCD PCs alone, and for 15 or 16
  of 18 with every other feature set: the relations do not transfer between samples at this level.

#### The two corrections side by side

- On the environmental axes the corrections give the same picture: the same labels carry the link with odds
  ratios that differ by 0.2 or less for EMT / matrix and interferon, and R2, V and the information in the PCs differ by
  less than their spread over the axes.
- `zscore` has the higher V and AMI of the labels (0.19 against 0.16; 0.015 against 0.011), more pairs
  reproducible within sample (54 against 50 environmental, 25 against 21 signature) and more labels with such
  a pair (13 against 9). `depth` has the slightly higher R2 (0.009 against 0.008).
- Where `zscore` is clearly higher, the axis follows depth: `cell_area` (R2 of the labels 0.12 against 0.03,
  of the PCs 0.27 against 0.07), the granule axes (0.15 to 0.17 against 0.08 to 0.09; PCs 0.24 against 0.15)
  and the SG-marker score (PCs 0.060 against 0.007; gain over nuclear expression 0.044 against 0.011). The
  within-sample correlations of these axes with depth are 0.71, 0.41 and 0.41. The signature gain differs for
  the same reason (0.031 against 0.020 in the median).
- The measures do not rank the corrections on the link to environmental stress. The choice stays with the
  user and both sets of results are kept.

#### Answer to the question of the step

The NCD substates of the raw ratio are linked to environmental stress, through few and small labels. Cells
with matrix and EMT mRNAs shifted to the cytoplasm sit at the tumor boundary next to fibroblasts, in all five
samples. Cells with interferon mRNAs shifted to the cytoplasm have a high interferon signature and sit nearer
to immune cells. The mirrors with the same genes shifted to the nucleus show the same directions, weaker. The
labels marked by TNFa and proliferation genes are linked to expression signatures and to crowding, not to the
other environmental axes. The four large labels (84 % of the cells) have a stress profile of cell shape and
depth, with crowding as the only environmental association. Measured over all cells the link is weaker than
that of cytoplasmic expression and, depending on the measure, close to or below that of nuclear expression;
the score adds a modest amount of stress information to nuclear expression.

Limits: the stress axes, groups and subtypes are those of the earlier stress analysis, with its caveats; no
label of step 5R is solid (none repeats on half the transcripts at the threshold, §11.4), so the labels
themselves carry that uncertainty into this step; the EMP1 / MXD1 label is mostly one sample; "EMT / matrix" at
the boundary can also reflect transcripts of neighbouring fibroblasts assigned to boundary tumor cells
(leakage is not considered in this analysis, §2); the gain over nuclear expression is not separated from the
expression level; one label set per correction.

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
- 2026-11-22 (discussion with the user before implementation): three questions answered and written into §3.
  (1) The raw ratio removes the expression level only for pairs with both counts (7 to 22 % of the non-empty
  pairs); elsewhere the level enters through detection and through which rule applies, in the opposite direction
  to the pseudo-count score (most extreme at the lowest counts). (2) Advantages: readable, no pseudocount, no
  shrinkage; they hold at large counts, which are rare per cell and gene. (3) q is not symmetric (a
  cytoplasm-only pair weighs 81 times a nucleus-only pair in the variance), the per-sample z-score does not
  repair it, and the fitting transformation is log2 q with the floor 1 / cap, not log(1 + x). The pseudo-count
  score needs no such step. The scale is recorded as recommended and open (§8), together with the ranking rule.
- 2026-11-22 (decisions of the user after the discussion): (1) the analysis runs on the log2 of the raw ratio,
  L = log2 q with q = 0 replaced by 1 / cap (§2); q stays the reported quantity. (2) Gene selection as for the
  pseudo-count score: three candidate lists V-abs, V-null and M, then an audit step that chooses one on
  biological plausibility (§5). (3) The code mirrors the pseudo-count code except for the key differences
  (§5.1). Readiness of the first step checked in the code (§5.2): step 2R, the gene selection, can be
  implemented and waits for the go-ahead. §8 reduced to the points still open. No code, no results.
- 2026-11-22 (last decisions before the first step, user): the defaults of the three open points are accepted:
  cap 5 for the rankings of step 2R only, step 4R on the chosen list of 500 only, step 4R on HGCC. Both
  per-sample corrections (`zscore`, `depth`) are confirmed for this score and run in parallel through steps 4R
  to 6R; the reasoning is in the new §3.4 (depth still enters through detection; the dependence of the size of
  the score on the counts is reversed against r). §8 has no open decision left. Step 2R waits for the go-ahead.
- 2026-11-22 (step 2R implemented, run and audited): score switch added to `shared/ncd_ratio_utils.py` (the
  pseudo-count step gives identical tables before and after); `raw_ratio/2_selection.py` and its wrapper written
  as a mirror of the pseudo-count step; full run local, 8 min; audit by independent recomputation, no
  difference. Results in §10.1. V-null (445 of 500 genes shared, rank correlation 0.96) and M (450, 0.99) are
  nearly the lists of the pseudo-count score. V-abs is a different list (26 genes shared, 0.08): sparsely
  detected genes with a cytoplasmic fraction near one half, as expected in §3.1. Cap 5 changes the lists by
  4 to 24 genes of 500. No list chosen; step 3R waits for the user's review and go-ahead.
- 2026-11-22 (step 3R implemented, run and audited): `raw_ratio/3_audit.py` and its wrapper written as a mirror
  of the pseudo-count audit; `ncd_ratio_utils.TARGET_LISTS` holds the chosen list per score (raw ratio: empty).
  Full run local, 5 min; audit by independent code, no difference. Results in §10.2. V-null is enriched for the
  tumor programs, surface and secreted genes and shares 368 of 500 genes with the pseudo-count target list;
  V-abs is enriched only for macrophage genes and depends most on expression; M holds nuclear-retained genes.
  Claude recommends V-null first 500; the user has not decided. Step 4R not started.
- 2026-11-22 (list chosen; document completed): the user chose the V-null list, first 500 genes
  (`ncd_ratio_utils.TARGET_LISTS["raw_ratio"] = "v_null"`); `3_audit.py` rerun, `target_genes.csv` and `.npy`
  written, all other tables unchanged. The user also decided that the agreement of the substates of the two
  scores is not examined, because the gene lists differ; the two analyses are kept parallel. The planned section
  "Comparison of the two scores" was removed. The document was made self-contained on the user's request: the
  procedure of the gene selection and of the audit is written out (§5), the planned later steps are described
  (§6), a step table was added (§8). Sections renumbered: the mirrored code is §7, the decisions §9, the open
  points §10, the results §11 (11.1 step 2R, 11.2 step 3R); earlier Log entries cite the numbers of their time
  (decisions §7, open points §8, results §10.1 and §10.2, comparison §6). Every number of §11 was checked against
  the output tables. Step 4R not started.
- 2026-11-22 (step 4R implemented): `raw_ratio/4_embedding.py`, `4_embedding.sh` (SLURM array of 8 tasks) and
  `4_review.py` written as mirrors of the pseudo-count step; `make ncd-raw-push` and `ncd-raw-pull` added. One gene
  list (V-null 500), so 1 x 2 x 4 = 8 tasks against 24; both corrections are parallel approaches and the review
  chooses neither. Shared helpers: the gene lists of step 4 and their names are per score
  (`LISTS_BY_SCORE`, `review_utils.LIST_NAMES`); a pseudo-count task in quick mode gives the same PCA and clusters
  before and after. Tested locally: all 8 tasks on 4000 cells per sample and the review ran through; test output
  deleted. Procedure, commands and files in §6.1 to §6.4. Not run on HGCC yet; nothing submitted by Claude.
- 2026-11-22 (step 4R run, checked and reviewed; documents audited): the user ran the 8 tasks on HGCC (24 to
  52 min each) and pulled the results (1.6 GB). Claude checked the pulled files (all complete, same 596,389
  cells in the same order in every task, cluster sizes recomputed, one sample recomputed from the counts with
  own code), ran `raw_ratio/4_review.py` and audited its key numbers by independent code: no difference. Results
  in §11.3: PC1 is the cell-wide lean under both corrections; no cluster is a solid substate under either
  correction; EMT and interferon form clusters under both, with clusters that carry the same genes shifted to
  the nucleus. No correction is chosen. Code audit of the raw-ratio scripts and the shared helpers they use: no
  error in the logic; three figure layouts of the review fixed in `shared/review_utils.py` (legend over the
  bars, title cut off, overlapping labels; tables unchanged); docstrings and comments brought up to date;
  `3_audit.py` rerun after a wording change in its summary (tables identical). Document: status, §6, §8 and §10
  brought up to date, stale statements removed, the shared rules of §2, §4 and §5 written out with their
  reasons so that the document reads alone, every number of §11.1 and §11.2 checked against the tables (one
  p value corrected in the last digit). Steps 5R and 6R not started.
- 2026-11-23 (step 5R implemented, run and audited): go-ahead by the user for the annotation under both
  corrections in parallel, with resolution selection, initial run, audit and fine tuning, and labels by the
  functional category of the genes. `raw_ratio/5_annotation.py` mirrors the pseudo-count script (score switch,
  own `CONFIG` and label colours, no recommendation between the corrections). Initial run: no solid cluster at
  any resolution, the sweep rule returned 0.5. Audit by Claude: resolution 1.2 for both corrections by content;
  cut of the flag kept at 0.6; labels per cluster written into `CONFIG`. Refined run: 17 labels (`zscore`) and
  16 (`depth`); programs EMT, interferon, E2F / G2M, TNFa, mitosis and inflammatory genes under both, with
  mirrors shifted to the nucleus; 84 % of the cells in the labels of the lean and of RNA splicing, which the
  null also shows; no solid label. Independent recomputation: no difference. Two figure layouts fixed in
  `shared/annotation_utils.py` (tables identical after the rerun; pseudo-count outputs not rewritten). Results
  in §11.4, procedure in §6.5. Step 6R not started.
- 2026-11-23 (audit of steps 2R to 5R: code, outputs, documents): requested by the user before step 6R.
  Reruns of `2_selection.py`, `3_audit.py`, `4_review.py` and `5_annotation.py` with the current code: all 158
  tables identical to the existing ones. Independent recomputation of every step with own code: no difference.
  Code: no error in the logic; no unused import, name or dead branch; every difference of a raw-ratio script
  from its pseudo-count counterpart is one the score or a decision requires. Corrected: three statements in the
  comments of `CONFIG` in `5_annotation.py` (the largest Jaccard of the EMT cluster with a half is 0.29, not
  0.28; the number of large clusters at resolution 1.5; the share of localisation markers of one cluster).
  Document: new §5.7 (how steps 2R and 3R are run, every output file); §8 rewritten as one table with state,
  sections and the files to open first; the test of the gene classes written out exactly in §6.4 and §6.5 (110
  classes, Benjamini-Hochberg within one clustering); the statement that every script has a quick mode
  corrected (step 5R has none); in §11.4 the q values to two significant digits and the count of large
  clusters at resolution 1.5 under `depth` corrected (8, not 7); run time of step 5R about 3 min.
  `raw_ratio/logs/4_review.log` added. No result changed.
- 2026-11-23 (step 6R implemented, run and audited): go-ahead by the user for the stress link under both
  corrections, mirroring the pseudo-count step. Decided by the user: the label "RNA splicing genes cytoplasmic
  (low depth)" stays in the analysis. `raw_ratio/6_stress.py` mirrors the pseudo-count script (score switch,
  no label left out, no recommendation). The colours of the raw-ratio labels moved from `5_annotation.py` to
  `shared/annotation_utils.LABEL_COLORS` (step 5R rerun, tables identical). Quick run, then full run (19 min).
  Result: the labels are linked to environmental stress through EMT / matrix (tumor boundary, fibroblasts) and
  interferon (IFNG signature, immune cells), with weaker mirrors; the four large labels (84 % of the cells)
  follow cell shape and depth; over all cells the link is weaker than that of cytoplasmic expression and close
  to or below that of nuclear expression; added to nuclear expression the score gives about a third of the
  gain of cytoplasmic expression. The two corrections give the same picture. Independent recomputation: no
  difference; reference tables equal to those of the pseudo-count step. Results in §11.5, procedure in §6.6.
- 2026-11-23 (final audit of steps 2R to 6R: code, outputs, documents): requested by the user. `6_stress.py`
  rerun in full: all tables identical; the tables of steps 2R to 5R identical to the record of the morning
  audit (209 tables in all). Independent recomputations: step 6R extended to every label (530 comparisons),
  step 5R (452), no difference; the flags "reproducible" and "reproducible within sample" and the counts of the
  comparison table rebuilt from the label tables, no difference. Code: the six raw-ratio scripts and the four
  shared modules scanned and compared with their pseudo-count counterparts, no error, no unused code; every
  label of both analyses has a fixed colour. Document: every number of §11.5 compared with the tables (306
  comparisons): seven values corrected in the last digit (six odds ratios, one gain; rounding of already
  rounded values); the rule of the reference labels completed in §6.6 (a substate defined by an axis is left
  out of that axis); the outcome added to the expectation of §3.4; a summary of the whole analysis with the
  answer to the question of §1 added at the top of §11. `code/1_exploration/README.md`: the raw-ratio run
  order as one table, stale phrases removed. No result changed.
