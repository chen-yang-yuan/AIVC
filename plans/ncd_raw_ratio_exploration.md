# Nucleocytoplasmic discordance (NCD) as the raw ratio: plan

Status 2026-11-22: steps 2R (gene selection: statistics and the three candidate lists) and 3R (audit of the
three lists) are run and audited by Claude. Chosen by the user on 2026-11-22: the V-null list, first 500 genes
(`ncd_ratio_utils.TARGET_LISTS["raw_ratio"]`). Step 4R (pooled embedding and clustering under both corrections) is implemented and tested locally
(2026-11-22); its run on HGCC is the user's and is pending (commands in §6.3). This document covers one score only: the raw cytoplasm-to-nucleus ratio
q = c / n with rule-based values for the special cases, analysed on its log2 scale L (§2). The analysis on the
pseudo-count log ratio r = log2((c + 1) / (n + 1)) is run through step 6 and has its own document,
`plans/ncd_pseudo_ratio_exploration.md`, called the pseudo-count document below. The two analyses are parallel:
same cells, same gene filter, same steps and code; they differ in the score and in the chosen gene list. The
substates of the two scores are not compared with each other (user, 2026-11-22; §9). The exact procedure of the
gene selection is in §5, the planned later steps in §6, the decisions and their reasons in §9, the results in
§11. This document follows the maintenance rule of `CLAUDE.md`: sections describe the latest state, the Log is
append-only.

## 1. Purpose

The advisor named the plain cytoplasm-to-nucleus ratio as the NCD indicator on 2026-11-18 (pseudo-count
document, §1). The analysis so far used the pseudo-count log ratio, because one formula covers the pairs in
which one or both counts are zero. The raw ratio with rule-based values was a sensitivity version at first and
was dropped on 2026-11-18 without a run. The advisor wants to see it, so the user asked on 2026-11-22 for a
parallel set of analyses on the raw ratio.

Question of this analysis, the same as for the pseudo-count score: does the raw ratio, on genes selected from
the raw ratio itself, organise tumor cells into substates that have a spatial pattern and a biological meaning,
and are these substates linked to tumor stress?

Relation to the pseudo-count analysis: the two are kept parallel and each is read on its own. Their gene lists
differ (V-null here, V-abs there; 368 of 500 genes in common), so a difference between their substates could not
be assigned to the score. The agreement of the substates of the two scores is therefore not examined (user,
2026-11-22). What is reported about the relation is descriptive and belongs to the gene selection: how the
score behaves against r (§3) and how the gene lists overlap (§11.1, §11.2).

Scope: as in the pseudo-count document. Tumor cells with at least one nuclear transcript of the five carcinoma
samples (BC, OC, CC, LC, Prostate), compartment matrices of `processed_data/`, sample-corrected pooled analysis.
The substates need not match the substates of cytoplasmic expression cell by cell.

## 2. Score: raw ratio with rules

For gene g in cell i, c = cytoplasmic count and n = nuclear count (definitions and audit of the counts:
pseudo-count document, §2 and §10.8).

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

**Cells and genes of the analysis:** the same as for the pseudo-count score (decisions of 2026-11-18, pseudo-count
document, its §2 and §8). Cells: the 596,389 tumor cells with at least one nuclear transcript (BC 97,480, OC 155,852,
CC 212,479, LC 43,054, Prostate 87,524). Genes: the 4972 protein-coding panel genes. No Q20 filter. Leakage is
not considered.

## 3. Properties of the score, next to the pseudo-count score

Discussed with the user on 2026-11-22, before any code. The pair shares are from step 0 of the pseudo-count
document (its §2 and §10.3; the 2967 filtered genes); they are counts of pair types and do not depend on the
score. The statements about q follow from the rules of §2. They were written as expectations before any run; what the data showed is in §11.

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
neighbourhoods) they are the rule, and the ratio of summed counts needs no rule-based value. This is the
fallback of the pseudo-count document (its §6); it is noted here as an option and is not planned.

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
- Running both keeps the two analyses comparable correction by correction and follows the user's standing
  decision that the correction is open and later steps run under both.

Decided by the user (2026-11-22): both corrections, in parallel, through steps 4R to 6R, as in the pseudo-count
analysis (§6).

## 4. Gene filter (shared steps 0 and 1)

Steps 0 and 1 of the pseudo-count document (its §3) do not depend on the score and are reused without a rerun.
Scripts `code/1_exploration/2_ncd/shared/0_counts.py` and `1_filter.py`.

| Step | What is reused | Where |
|---|---|---|
| 0, counts check | Pair types, detection rates, measurable genes (at least 200 cells with two or more transcripts in at least 3 of 5 samples) | `output/1_exploration/ncd/shared/0_counts/` |
| 1, gene filter | The 2967 genes in the top 3000 by mean count per cell in at least 3 of 5 samples | `output/1_exploration/ncd/shared/1_filter/` |

The gene universe is the 4972 protein-coding panel genes. A gene is kept if it is among the 3000 genes with the
largest mean count per cell (cytoplasmic + nuclear) in at least 3 of 5 samples: 2967 genes
(`shared/1_filter/filtered_genes.npy`, panel order, read with `ncd_ratio_utils.load_filtered_genes`). Leakage is
not considered. A gene is called measurable if it has at least 200 cells with two or more transcripts in at
least 3 of 5 samples (2436 of the 4972 genes, all of them among the 2967). The reasons for these rules are in
the pseudo-count document (its §8). The distribution of q and L, in place of the distribution of r of step 0,
is reported in step 2R (§11.1).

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
  (advisor; pseudo-count document, its §1).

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

The size is that of the pseudo-count analysis (reason there, its §8: the genes are the later prediction target,
and weak genes make the prediction harder). Step 4R runs on the primary list only; no nested larger list and
no union of lists (user, 2026-11-22).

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

The script writes no target list while `ncd_ratio_utils.TARGET_LISTS["raw_ratio"]` is empty. Claude wrote the
audit with a recommendation; the user decided.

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

## 6. Substates: embedding, clustering and the later steps (steps 4R to 6R)

Step 4R embeds and clusters the cells on L, pooled over the five samples after a correction within each
sample. It is implemented and tested locally on a subsample (2026-11-22); the run on HGCC is the user's and is
pending. Steps 5R and 6R are not started. Each step mirrors the step of the pseudo-count analysis with the same
number.

### 6.1 Procedure of step 4R

Script `raw_ratio/4_embedding.py`; the correction is `ncd_ratio_utils.correct_within_sample`.

**Input.** The cells of the analysis (§2, 596,389 cells; all of them, no further cell filter) and the 500 genes
of the primary list (§5.6). The score matrix of a sample is cells x genes with L of every pair; an empty pair
is 0.

**Correction within each sample, per gene.** Two versions. They are parallel approaches: both are run with the
same outputs, neither is preferred, and both go on to step 5R (user, 2026-11-22; why both are relevant for L:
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

Heavy part on HGCC: SLURM array `raw_ratio/4_embedding.sh`, 8 tasks, 16 CPUs and 64 GB each, time limit 12 h (the
pseudo-count tasks took 20 to 43 min). The user submits and pulls; the commands are also in the header of
`4_embedding.sh` and in `code/1_exploration/README.md`:

| # | Where | Command |
|---|---|---|
| 1 | Local, repo root | `make push` |
| 2 | HGCC | `cd ~/hulab/projects/AIVC && git pull` |
| 3 | Local, repo root | `make ncd-raw-push-dry`, then `make ncd-raw-push` (sends `shared/1_filter/filtered_genes.npy` and `raw_ratio/3_audit/target_genes.npy`) |
| 4 | HGCC | `cd ~/hulab/projects/AIVC/code/1_exploration/2_ncd/raw_ratio && sbatch 4_embedding.sh` |
| 5 | HGCC | `squeue -u $USER`; `tail logs/ncd_raw_4_embedding_<job>_<task>.out` |
| 6 | HGCC | `conda activate preprocessing-env && python3 4_embedding.py --status` |
| 7 | HGCC, if a task failed | `sbatch --array=<ids> 4_embedding.sh` (complete tasks are skipped) |
| 8 | Local, repo root | `make ncd-raw-pull-dry`, then `make ncd-raw-pull` (about 1.6 GB into `output/1_exploration/ncd/raw_ratio/4_embedding/`) |
| 9 | Local, `code/1_exploration/2_ncd/raw_ratio/` | `python 4_review.py` (AIVC-env, about 1 min) |

Before the job has run, `make ncd-raw-pull-dry` ends with an rsync error, because the folder does not exist on
HGCC yet.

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

Local test (2026-11-22): all 8 tasks on 4000 cells per sample and the review on them ran through; every task
folder has the files above; the test folder was deleted. These numbers are not results.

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
   secreted genes (name-based, `3_audit/gene_audit.csv`). Hypergeometric test against the genes of the list,
   both directions, at least 4 hits, Benjamini-Hochberg over all tests of a correction, q below 0.01.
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

### 6.5 Steps 5R and 6R (planned)

**Step 5R: resolution, annotation and figures** under both corrections (`raw_ratio/5_annotation.py`, local).
Every cluster is named by the gene class of its enriched genes (enrichment of the score); a cluster whose
enrichment follows the detection rate of the genes is flagged "expression-level"; the annotation is independent
of the cytoplasmic substates. Resolution and labels are reviewed anew for this score.

**Step 6R: link of the labels to tumor stress** under both corrections (`raw_ratio/6_stress.py`, local). The
rules of step 6: bootstrap blocks drawn within sample, the flag "reproducible within sample", summaries also
without the two cell-shape axes. References are the cytoplasmic and the nuclear expression substates of the
same cells, as in step 6. The labels of the pseudo-count score are not a reference (§1).

Inherited decisions (user, dates in the pseudo-count document, its §8): both corrections run in parallel and
the choice between them stays open; the cell-wide lean is not removed (advisor); every stage ships figures of
the same kind as the earlier analyses (UMAPs, tissue maps, heat maps), saved at 300 dpi.

## 7. How the code mirrors the pseudo-count analysis

The code of this analysis largely mirrors the pseudo-count code and differs only where the score requires it
(user, 2026-11-22).

- One script per step with the name of its pseudo-count counterpart, in the parallel folder: step 2R is
  `code/1_exploration/2_ncd/raw_ratio/2_selection.py` and writes to `output/1_exploration/ncd/raw_ratio/2_selection/`,
  and so on to `6_stress.py`. Same tables, figures, file names and column names, so the outputs of the two
  analyses have the same form.
- The helper modules are in `code/1_exploration/2_ncd/shared/` and are used by both analyses.
  `ncd_ratio_utils.py` has the score switch `use_score`: it sets the score function (`ratio_score` returns r or
  L), the output subfolder (`step_dir`) and the chosen list (`TARGET_LISTS`). The default is the pseudo-count
  score, so the pseudo-count scripts and outputs do not change. A raw-ratio script calls
  `use_score("raw_ratio")` right after the imports. The raw score itself is `raw_ratio` (q) and `raw_log_ratio`
  (L), with the constants `CAP` = 10 and `CAP_CHECK` = 5.
- A raw-ratio script starts as a copy of the pseudo-count script. Differences are limited to what the score or
  a decision requires and are named in the docstring of the script. Step 2R adds the check of the rules, the
  distribution of the score, the cap check and the overlap with the pseudo-count lists. Step 3R treats three
  lists as candidates and uses the pseudo-count target list as a reference.
- After every change to a shared module the pseudo-count script that uses it is run in quick mode and must
  give the numbers it gave before (done for steps 2R and 3R: identical tables).

## 8. Planned steps

| Step | Content | Output to review |
|---|---|---|
| 0, 1 (shared, done) | Counts check and gene filter of the pseudo-count document (§4) | Reused |
| 2R (`raw_ratio/2_selection.py`, local, 8 min; done, run and audited 2026-11-22) | L, null, and the three candidate lists V-null, V-abs and M; cap check; overlap with the pseudo-count lists (§5.1 to §5.4) | Per-gene table, the three rankings, two overview figures |
| 3R (`raw_ratio/3_audit.py`, local, 5 min; done, run and audited 2026-11-22) | Audit of the three lists (§5.5); V-null chosen (§5.6) | Comparison with recommendation; the target list |
| 4R (`raw_ratio/4_embedding.py` + `4_embedding.sh` on HGCC, 8 tasks; `4_review.py` local; implemented and tested on a subsample 2026-11-22, run on HGCC pending) | Pooled embedding and clustering of the primary list under two corrections, each on the data, the null and two transcript halves (§6.1 to §6.4) | Diagnostic figures and comparison table of the two corrections |
| 5R (`raw_ratio/5_annotation.py`, local; not started) | Resolution, annotation and figures under both corrections (§6.5) | Annotated figures |
| 6R (`raw_ratio/6_stress.py`, local; not started) | Link of the labels to stress under both corrections (§6.5) | Stress tables and figures per correction |

Rules:

- One step at a time. A step is not implemented before the results of the previous step are reviewed with the
  user and the user agrees to go on.
- Where a heavy step runs (local or HGCC) is asked before the run.
- Every script has a `--quick` mode where it reads the counts (20,000 random cells per sample, output in
  `<step>_quick/`). A quick run is a development check, not a result, and its folder is deleted afterwards.
- Every figure is saved at 300 dpi (`ncd_ratio_utils.FIG_DPI`).
- The scripts, outputs and results of the pseudo-count analysis are not changed by this analysis.
- Scripts are in `code/1_exploration/2_ncd/raw_ratio/` (helpers and steps 0 and 1 in `2_ncd/shared/`), outputs in
  `output/1_exploration/ncd/raw_ratio/`, one numbered folder per step (map in the `README.md` of
  `output/1_exploration/ncd/`). A script is run from its own folder.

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
| Folders (user, 2026-11-22) | Code `code/1_exploration/2_ncd/raw_ratio/`, outputs `output/1_exploration/ncd/raw_ratio/`, next to `pseudo_ratio/` and `shared/` on both sides; same script and step-folder names as the pseudo-count analysis (`2_selection.py` to `6_stress.py`) | The two analyses are parallel and explicit, and what does not depend on the score exists once | Separate top-level folders per score |

## 10. Open points

No decision is open before any step: the points listed here until 2026-11-22 are decided (§9). One option
remains and is not planned:

- The raw ratio on summed counts of groups of cells (§3.2), if the per-cell score proves too sparse.

Inherited open questions of the pseudo-count document (its §8) hold here as well: the choice between the two
corrections, and the form of the output of a later prediction model.

## 11. Results

One subsection per step.

### 11.1 Step 2R: selection statistics and candidate lists (run 2026-11-22)

What was run:

- Script `code/1_exploration/2_ncd/raw_ratio/2_selection.py` (a mirror of `pseudo_ratio/2_selection.py`; score switch
  `ncd_ratio_utils.use_score("raw_ratio")`), local, 8 min. Log: `code/1_exploration/2_ncd/raw_ratio/logs/2_selection.log`.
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
`target_genes.npy` and left every other table unchanged (§5.6). Audit by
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
| TNFa signalling via NFkB (79) | 23 (0.004) | 12 (0.70) | 9 (0.94) | 23 (0.004) |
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
- A quarter of the list (the 132 genes only in V-null) are mostly nuclear-leaning RNA-processing genes. Their
  effect on the embedding is seen in step 4R; the null and the transcript halves of that step are the check.
- The rule keeps a preference for well-detected genes.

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
