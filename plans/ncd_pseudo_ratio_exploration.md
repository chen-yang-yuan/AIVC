# Nucleocytoplasmic discordance (NCD) as a pseudo-count log ratio score: plan

This document covers one score only: the pseudo-count log ratio r = log2((c + 1) / (n + 1)), called the
pseudo-count score below. It is not the raw ratio c / n. The raw ratio with rule-based values for the special
cases is analysed in parallel and has its own document, `plans/ncd_raw_ratio_exploration.md` (user,
2026-11-22). Until 2026-11-22 this document was named `plans/ncd_ratio_exploration.md`.

Status 2026-11-22: steps 0 to 3 are run, reviewed and audited (last audit 2026-11-19, no error in any
result), and the input matrices are audited against the raw data (§10.8). Two restrictions were added after the audits, and steps 0 to 3 rerun each time: the tumor
cells without nuclear transcripts are removed, and only protein-coding genes are used. All results below are
from the last rerun. Current state of the genes: gene filter with N = 3000 (2967 genes); target list V-abs
(filtered genes ranked by the variance of the score across cells), primary list = the first 500 genes, the
first 1000 as a nested check and the union with the V-null first 500 (630 genes) as a second check. Step 4,
the pooled embedding and clustering, is run on HGCC for three gene lists and two per-sample corrections,
reviewed and audited (procedure §5, results §10.9). Decided by the user on 2026-11-19: the primary list (V-abs
500) is carried on. The correction is open: the review of step 4 favoured `depth`, and on 2026-11-20 the user
asked to take both corrections through step 5 and to decide afterwards. Step 5 (resolution, annotation and
figures for V-abs 500 under both corrections, with a final comparison; procedure §5.6, results §10.11) is run
and audited by Claude. Step 6 (link of the labels
to tumor stress under both corrections; procedure §5.7, results §10.12) is run and audited by Claude (2026-11-21).
The correction is kept open by the user (2026-11-21), and both sets of results are kept. Every step and result
of this document is on the pseudo-count score. The exact procedure of the gene selection is in §3
and §4, the decisions and their reasons in §8, the results in §10. This document replaced
`plans/old/ncd_exploration_stale_residual_model.md` as the plan of the NCD analysis on 2026-11-18. It follows the maintenance
rule of `CLAUDE.md`: sections describe the latest state, the Log is append-only.

## 1. Purpose and why the analysis restarts

The first NCD analysis (2026-11-14 to 2026-11-18) scored each gene in each cell by a binomial residual after
removing a per-cell shift (alpha) and a per-cell scale (kappa) of the cytoplasmic fraction. It was negative: no
reproducible substates and no stress link. The advisor's judgement (reported by the user on 2026-11-18):

- The cell-level terms, kappa in particular, may be biology and not a confounder. Removing them leaves a residual
  that is uninformative by construction. The negative result is therefore a result about that model, not about
  NCD.
- Two alternatives: (1) the plain cytoplasm-to-nucleus ratio as the NCD indicator; (2) the regression model
  without kappa.
- Alternative (1) comes first. The ratio is the most direct indicator of the cytoplasm-nucleus balance, and it is
  easier to diagnose whether NCD is feasible on a ratio than on a residual. The ratio drops the abundance of the
  gene, should still add information that absolute cytoplasmic expression does not show, and does not depend on
  cell size.

Alternative (2) is kept as a later option and is not planned here.

Alternative (1) is analysed in two forms. This document holds the first: the pseudo-count log ratio (§2), which
was chosen on 2026-11-18 because one formula covers the special cases. The second, the raw ratio c / n with
rule-based values for the special cases, was dropped on 2026-11-18 and taken up again on 2026-11-22 because the
advisor wants to see it; its plan is `plans/ncd_raw_ratio_exploration.md`. Steps 0 and 1 (counts check, gene
filter) do not depend on the score and are shared by the two analyses.

Question of this analysis: does the pseudo-count score, on genes selected from the score itself, organise tumor cells
into substates that have a spatial pattern and a biological meaning? The substates need not reproduce the
substates of cytoplasmic expression (`plans/subtype_exploration.md`).

Scope: tumor cells (`cell_type_merged == "Malignant cell"`) with at least one nuclear transcript (§2) of the five
carcinoma samples (BC, OC, CC, LC, Prostate), compartment matrices of `processed_data/` (§2), sample-corrected
pooled analysis.

## 2. Score: pseudo-count log ratio

For gene g in cell i, c = cytoplasmic count and n = nuclear count.

**Score of this document (decided 2026-11-18):**

    r = log2((c + 1) / (n + 1))

| Case | c | n | r | Ratio it stands for | Raw ratio q of the parallel analysis |
|---|---|---|---|---|---|
| No transcript | 0 | 0 | 0 | 1 (balanced, neutral) | 1 (rule) |
| Cytoplasm only | 1, 2, 3 | 0 | 1, 1.58, 2 | above 1, larger with more transcripts | 10, 10, 10 (rule: the cap) |
| Nucleus only | 0 | 1, 2, 3 | -1, -1.58, -2 | below 1 | 0, 0, 0 |
| Both | 2 | 2 | 0 | 1 | 1 |
| Both | 4 | 1 | 1.32 | 2.5 | 4 |

The last column is for comparison only; q and its rules are defined in `plans/ncd_raw_ratio_exploration.md`, §2.
r is not the logarithm of q: the pseudocount pulls every ratio towards 1 (4 against 1 gives 2.5, not 4).

r needs no transformation before the selection or the embedding: the logarithm is part of its definition, and
swapping c and n flips the sign, so the scale is symmetric around 0. The only processing is the per-sample
correction and the clip of §5.1. The raw ratio is not symmetric; its analysis runs on L = log2 q with q = 0
replaced by 1 / cap (decided by the user, 2026-11-22), which is on the same scale as r. How the
two scores carry the expression level (r grows with the counts, q is most extreme at the lowest counts) and what
each gains and costs is described in §3 of the raw-ratio document (discussion of 2026-11-22). The two analyses are
kept parallel; their substates are not compared with each other, because their target gene lists differ
(V-abs here, V-null there, 368 of 500 genes in common; user, 2026-11-22).

- One rule gives the three special cases that were to be hard coded. An empty pair gets the balanced value, a
  cytoplasm-only pair a positive value, a nucleus-only pair a negative value.
- The score is symmetric in the two compartments, and it grows with the evidence: three transcripts against none
  score higher than one against none.
- Positive r: the gene is more cytoplasmic in this cell. Negative r: more nuclear. Unit: log2 of a count ratio.

The raw ratio c / n with rule-based values for the special cases is not used in this document. It is analysed
in parallel in `plans/ncd_raw_ratio_exploration.md` (user, 2026-11-22).

**What c and n are** (audited against the raw data, §10.8):

- The counts come from the compartment matrices `data/<sample>/processed_data/{cytoplasmic,nuclear}_expression_matrix.npz`,
  built by `code/1_preprocessing/1_clean.ipynb` and `code/2_outcome/1_split_expression.ipynb` from the 10x
  transcript table. n = transcripts of the cell with the 10x flag `overlaps_nucleus` = 1, c = the other
  transcripts of the cell. c + n is every gene transcript assigned to the cell. (In the processed transcript
  table `1_clean.ipynb` renames the 10x flag to `in_nucleus`; the convention "nuclear: `in_nucleus == 1`,
  cytoplasmic: `overlaps_nucleus == 0`" of `CLAUDE.md` names the columns of that table and is the same split.)
- The nucleus is the 2D outline of the nuclear segmentation; depth is ignored. Cytoplasm above and below the
  nucleus counts as nuclear. The nuclear share of a cell's counts therefore follows the nucleus share of the
  cell area (correlation 0.81 to 0.89 by sample).
- No quality filter: 10 to 17 % of the transcripts are below Q20, equally in both compartments. Q20 is not
  applied (§8).

**Cells of the analysis** (decided 2026-11-18): the tumor cells with at least one nuclear transcript, summed
over all 5001 panel genes. A tumor cell with zero nuclear transcripts has n = 0 for every gene, so every
detected gene would score positive; this is an artefact of segmentation, not a state of the cell. The removed
cells are the cells without a segmented nucleus plus a few with a small nucleus that holds no transcript. The
matrices are not rebuilt: `ncd_ratio_utils.load_counts` drops these rows.

| | BC | OC | CC | LC | Prostate |
|---|---|---|---|---|---|
| Tumor cells | 102,180 | 160,250 | 221,355 | 44,624 | 95,429 |
| Removed: no segmented nucleus | 4686 | 4397 | 8804 | 1568 | 7857 |
| Removed: nucleus without any transcript | 14 | 1 | 72 | 2 | 48 |
| Share removed | 4.6 % | 2.7 % | 4.0 % | 3.5 % | 8.3 % |
| Cells of the analysis | 97,480 | 155,852 | 212,479 | 43,054 | 87,524 |

**Genes of the analysis** (decided 2026-11-18): the protein-coding genes of the panel, 4972 of 5001. The
biotype is the Ensembl biotype (release 116, looked up through mygene.info by `gene_biotype.py`, table
`data/_utils/gene_biotype.csv`). Dropped: 26 long non-coding RNAs (BCAR4, CASC8, CCAT2, CRNDE, CYTOR, DLEU1,
DLEU2, FENDRR, H19, HOTAIR, MEG3, MIAT, NORAD, PART1, PCA3, PCAT1, PCGEM1, PRNCR1, PVT1, SNHG1, SNHG8, SNHG11,
SNHG15, SNHG17, SOX2-OT, UCA1), the immune-receptor constant segments IGHE and TRDC, and CBSL (annotated as an
artifact). `ncd_ratio_utils.load_counts` drops these columns, so every rule below is stated among the coding
genes. The cell rule above counts the transcripts of all panel genes.

**Facts the score has to face** (step 0, §10; the cells and genes of the analysis, the 2967 genes of N = 3000):

| Quantity | BC | OC | CC | LC | Prostate |
|---|---|---|---|---|---|
| Non-empty (gene, cell) pairs | 8.2 % | 11.4 % | 5.0 % | 25.4 % | 7.7 % |
| Of the non-empty pairs: cytoplasm only | 40 % | 40 % | 51 % | 43 % | 47 % |
| Of the non-empty pairs: nucleus only | 51 % | 49 % | 42 % | 35 % | 44 % |
| Of the non-empty pairs: both compartments | 9 % | 11 % | 7 % | 22 % | 9 % |

- A nucleus-empty pair is not rare: 40 to 51 % of the non-empty pairs have transcripts only in the cytoplasm.
  The reason is counting: 78 to 82 % of the non-empty pairs hold a single transcript (59 % in LC).
- Most scores are therefore 0, +1 or -1. A score differs from 0 only where the gene is detected, so the score
  matrix carries detection, that is abundance, with a sign. Substates of the score can then repeat the
  expression substates for that reason alone. The stale document set pseudo-count log ratios aside for this
  reason (its §3.3). Here it is not a reason to drop the score; it is the main thing the checks of §5 have to
  separate.
- The score is not free of depth. Being a ratio does not remove it: an empty pair is 0, and the pseudocount
  makes the size of r grow with the counts, so a deeper cell scores further from 0 in every gene. Evidence,
  and what the depth correction of step 4 does about it, in §10.10.

## 3. Gene filter (steps 0 and 1)

Purpose: remove genes that are too lowly expressed in tumor cells to carry a score. The kept genes are the
candidates of the target list. The gene universe is the 4972 protein-coding panel genes (§2); the restriction
to coding genes comes first, so that "top N" means the N most expressed coding genes of a sample.

Procedure (`0_counts.py` computes the table, `1_filter.py` applies the rule), on the cells of the analysis (§2):

1. Expression of a gene in a sample = (cytoplasmic count + nuclear count, summed over the cells) / number
   of cells. The two counts together are all transcripts assigned to the cell (§2, measurement).
2. Within each sample the 4972 genes are ranked by this expression (rank 1 = highest; equal values in
   panel order).
3. A gene is kept if its rank is N or better in at least 3 of the 5 samples. Equivalently: its third-best rank
   over the samples (`entry_N`) is N or better.

| Constant (`ncd_ratio_utils.py`) | Value | Meaning |
|---|---|---|
| `N_FILTER` | 3000 | N of the rule |
| `MIN_SAMPLES` | 3 | Samples in which a gene must qualify, here and in every later rule |
| `MIN_CELLS_GE2` | 200 | Cells with two or more transcripts of the gene that a sample needs for the variation statistic of §4.2 |

Result: 2967 genes (`output/3_ncd/shared/1_filter/filtered_genes.npy`, panel order).

Two terms used below:

- Detected: a gene is detected in a cell if c + n is at least 1.
- Measurable gene: at least 200 cells with two or more transcripts in at least 3 of 5 samples. 2436 of the 4972
  genes are measurable, and all of them are among the 2967 kept genes.

Leakage is not considered (decided 2026-11-18). All transcripts assigned to a tumor cell are treated as its
own. No gene is flagged or removed because neighbouring cell types express it. Genes of other cell types leave
the analysis only through low expression in tumor cells.

Why coding genes only, why N = 3000 and why 3 of 5 samples: §8; the evidence is in §10.4 and §10.5.

## 4. Target gene list (steps 2 and 3)

The 634 target genes of the earlier stages are not used. Three candidate lists were built from the score on
the 2967 filtered genes (step 2, `2_selection.py`): V-null and V-abs by variation of the score across cells, M
by the mean score. An audit compared them (step 3, `3_audit.py`). **The target list is V-abs; its first 500 genes are the
primary list.** M is not carried further; V-null is kept as the documented alternative (§10.7).

### 4.1 Rules common to the three lists

- **Within sample.** Every statistic is computed within one sample. Nothing is computed on the pooled cells.
- **Detected cells only.** Every statistic of a gene uses only the tumor cells in which the gene is detected.
  An empty pair scores 0 whatever the gene does; over all cells every statistic would mostly measure the
  detection rate.
- **Aggregation over samples.** In each sample the eligible genes are ranked by the statistic of the list
  (rank 1 = largest). The rank of a gene over the samples is its third-best within-sample rank (`entry_K`). The
  list of size n is the n genes with the smallest `entry_K`. This is the same as: a gene qualifies in a sample
  if it is in that sample's top K, it is selected if it qualifies in at least 3 of 5 samples, and K is set so
  that the list has n genes. Genes with the same `entry_K` are ordered by the median of the statistic over the
  samples (larger first).
- **Direction.** No list is restricted to one direction; cytoplasm-leaning and nucleus-leaning genes both
  enter. The direction of a gene is an annotation: cytoplasmic if the median over samples of its centred mean
  score (§4.2) is above 0, nuclear otherwise.

Why selection within samples and not on the pooled cells:

- Selection on the pooled uncorrected score would pick genes whose balance differs between samples (tissue, section,
  segmentation). The per-sample standardisation of step 4 removes exactly that difference, so such genes would
  enter the embedding with nothing left.
- Selection on the pooled score after per-sample standardisation avoids that, but it is a cell-weighted average
  of the within-sample variances. CC (212,000 cells) and OC (156,000) outweigh LC (43,000), and a gene
  can enter on the strength of one sample.

### 4.2 Statistics per sample and gene

Computed by `ncd_ratio_utils.pair_stats`, written to `2_selection/gene_stats.csv`. For one gene in one sample,
over the D cells in which it is detected, with r the score of the gene in each of these cells:

| Column | Definition |
|---|---|
| `cells_detected`, `detection_rate` | D, and D / number of tumor cells |
| `cells_ge2` | Cells with two or more transcripts of the gene (c + n of at least 2) |
| `cytoplasmic_fraction` | p = sum of c / sum of (c + n) over the cells |
| `mean_r` | Mean of r |
| `mean_r_centred` | `mean_r` minus the median of `mean_r` over the 2967 genes in the sample |
| `var_r` | Variance of r (mean of r squared minus squared mean) |
| `null_var_mean`, `null_var_sd` | Mean and SD of the variance of r over 20 draws of the null (below) |
| `excess` | `var_r` / `null_var_mean` |
| `z` | (`var_r` - `null_var_mean`) / `null_var_sd` |
| `excess_t2` | Variance of r on the cells with exactly two transcripts of the gene, divided by the exact binomial variance for two transcripts with the gene's cytoplasmic fraction on these cells. Reported only with at least 200 such cells. A check, not used for any ranking |

**The count-preserving null** (`ncd_ratio_utils.null_counts`). Every (cell, gene) pair keeps its total
t = c + n. The t transcripts are reassigned to the compartments at random: c* is drawn from Binomial(t, p) with
p the cytoplasmic fraction of the gene in the sample, and n* = t - c*. The null has the same sparsity and the
same abundance as the data and lets cells differ in nothing. 20 draws per sample (`N_NULL`), random seed 0
(`SEED`).

Two properties that follow:

- Cells with one transcript of the gene carry no information on variation. Their score is +1 or -1, the
  variance of a two-valued score is fixed by its mean, and it is the same in the data and in the null.
  Differences between cells show only where a gene has two or more transcripts in a cell (18 to 22 % of the
  non-empty pairs, 41 % in LC; §10.3). This is why `cells_ge2` is required for V-null.
- A gene also exceeds the null when the whole cell leans to one compartment. This follows the decision that
  cell-level differences count as biology (§1).

### 4.3 Definition of the three lists

| | V-null | V-abs (the target list) | M |
|---|---|---|---|
| Idea | Variation above what counting alone gives | Plain variation: the most variable genes | Constant lean to one compartment |
| Statistic in a sample | `excess` | `var_r` | Absolute value of `mean_r_centred` |
| Genes ranked in a sample | Only genes with `cells_ge2` of at least 200 and `z` of at least 3 in that sample | All 2967 | All 2967 |
| Extra condition | None | None | The 3 or more samples in which the gene qualifies must agree on the sign of `mean_r_centred` |
| Aggregation | §4.1 | §4.1 | §4.1 |
| Genes that can be ranked | 2350 | 2967 | 2967 |

Constants: `Z_MIN` = 3, `MIN_CELLS_GE2` = 200, `N_NULL` = 20. The rankings are computed by
`ncd_ratio_utils.entry_ranks` and written to `2_selection/gene_summary.csv` (`entry_K_*`, `rank_*`); the first
1000 genes of each are `list_v_null.csv`, `list_v_abs.csv` and `list_m.csv`.

Notes on each list:

- **V-abs.** A cell with one transcript scores +1 or -1, so the variance of a gene is highest when its
  transcripts split half and half, whether or not cells differ. The variance therefore follows the balance and
  the expression level of the gene (§10.6). The audit weighed this against its gene content (§10.7).
- **V-null.** Qualification is on evidence (z), the rank is on the size of the excess. The 531 filtered genes
  that are not measurable cannot enter.
- **M.** The mean is centred within the sample because the overall balance differs by sample (median mean
  score BC -0.18, OC -0.13, CC +0.06, LC +0.11, Prostate -0.01). "Absolute" is measured from 0, so without
  centring the top of the BC and OC rankings would be filled from the nuclear tail and the top of the CC and LC
  rankings from the cytoplasmic tail. No minimum of detected cells is needed: every filtered gene is detected in
  at least 734 cells in at least 3 samples.

### 4.4 Size of the list

| List | Size | Constant | Use |
|---|---|---|---|
| Primary | First 500 genes of the ranking | `LIST_SIZE` | The target genes of the analysis and of the later prediction |
| Larger nested list | First 1000 | `LIST_SIZE_CHECK` | Check of step 4: do the substates change with more genes? Outcome: no further solid substate, more classes only at higher resolution (§10.9) |
| Union with V-null | V-abs first 500 plus V-null first 500: 630 genes | | Check of step 4: does the choice between V-abs and V-null matter for the substates? Outcome: the V-null part adds clusters that the null also shows (§10.9) |
| Smaller nested list | First 250 | not set | A possible further check: can the target shrink? Not planned |

The ranked files hold the first 1000 genes (`LIST_SIZE_POOL`). Decided by the user on 2026-11-18 (first 1000
with a check at 500, then revisited to 500 with a check at 1000). Confirmed after step 4 (2026-11-19): the primary
list of 500 is the list of the later steps (`ncd_ratio_utils.CHOSEN_LIST`). Reasons in §8.

### 4.5 Audit of the lists (step 3)

Run after step 2 and before any embedding (`3_audit.py`, output `3_audit/`), at the size of the primary list. Question: which list is the most
plausible biologically? Agreed in the review of step 2: M is a reference only, so the audit decides between
V-null and V-abs; the judgement is on gene content first, not on a single number. The two lists share 370 of
500 genes, so three gene sets are compared: shared (370), only V-null (130), only V-abs (130). M and the 634
genes are reference columns.

| Aspect | Exact procedure |
|---|---|
| Overlap | Genes shared at sizes 500 and 1000; median rank of the genes of one list in the other |
| Gene content | Number of genes of each curated program (`subtype_utils.CURATED_PROGRAMS`), hallmark set (`hallmark_pathways_filtered.gmt`) and of the surface and secreted annotation in each gene set; one-sided hypergeometric test against the 2967 filtered genes, not corrected for the number of groups |
| Direction and expression | Direction, detection rate, cytoplasmic fraction per gene set |
| Reproducibility across samples | Spearman over genes of the within-sample statistic between each pair of samples (10 pairs); number of samples in which a listed gene is in the top K |
| Stability across cells | The cells of every sample are split in two random halves. The statistics of §4.2 are recomputed in each half (with 100 instead of 200 cells with two or more transcripts), the lists rebuilt per half over the five samples, and compared with each other and with the full list |
| Reliability of the per-cell score | For every pair with two or more transcripts, each transcript is assigned to half A or half B with probability 0.5 and r is computed in each half. Per gene and sample: Pearson correlation of the two half-scores over these pairs (at least 200 pairs); median over samples. Reference: the same on 5 draws of the null. The reference is slightly below 0, not exactly 0, because the two halves share the total of the pair |
| Dependence on expression | Within each sample the genes are put in 10 bins of the detection rate and the statistic is replaced by its percentile within the bin; the lists are rebuilt from these percentiles by the rule of §4.1. Reported: how many genes of the list remain |

Surface and secreted genes are annotated by gene-name patterns written in the script (`SURFACE`, `SECRETED`;
133 and 63 of the filtered genes; the annotation of every gene is in `3_audit/gene_audit.csv`). This is a
proxy: no atlas annotation is in the repo, and a few matches are not surface or secreted proteins in the strict
sense (for example CD68, SERPINH1).

### 4.6 The chosen list

V-abs (decided by the user on 2026-11-18 on the recommendation of the audit at size 1000; reasons in §8,
evidence and the closer comparison at size 500 in §10.7). Recorded in `ncd_ratio_utils.TARGET_LIST`. Files:
`3_audit/target_genes.csv` (the first 1000 genes of the ranking with their statistics; the flag
`in_primary_list` marks the first 500) and `3_audit/target_genes.npy` (the 1000 gene names in the order of the
ranking); `3_audit/target_genes_union.csv` and `.npy` (the union of the V-abs and V-null first 500, with the
set of each gene: shared, only V-abs, only V-null). `ncd_ratio_utils.load_target_genes("primary")` returns the
500, `"larger"` the 1000 and `"union"` the 630.

## 5. Substates: embedding, clustering and their checks (step 4)

Step 4 embeds and clusters the cells on the score, pooled over the five samples after a correction within each
sample. It was run for three gene lists and two versions of the correction; the review of §5.4 then gave the
evidence for one list and one correction. The list is chosen (user, 2026-11-19): V-abs 500. For the correction
the review favoured `depth` (§10.9); the user reopened this on 2026-11-20, and both corrections go through step 5
(§5.6) before the decision. The form follows the sample-corrected pooled analysis of cytoplasmic expression
(`plans/subtype_exploration.md`, `expression/4_pooled_embedding.py --correction sample`), so the two can be
read side by side.

### 5.1 Procedure

Script `4_embedding.py`; the correction is `ncd_ratio_utils.correct_within_sample`.

**Input.** The cells of the analysis (§2, 596,389 cells; all of them, no further cell filter) and the genes of
one list (§4.4). The score matrix of a sample is cells x genes with r of every pair; an empty pair is 0.

**Correction within each sample, per gene.** Two versions, both run and both annotated in step 5; not chosen yet:

| Step | `zscore` | `depth` |
|---|---|---|
| 1. Regress out depth: residual of the least-squares fit of r on an intercept and log10(depth + 1), over the cells of the sample | no | yes |
| 2. z-score: subtract the mean over the cells of the sample, divide by the SD (n - 1 in the denominator) | yes | yes |
| 3. Clip at -10 and +10 | yes | yes |

- Depth of a cell = all its transcripts (c + n) over the 4972 protein-coding genes, not only the genes of the
  list. The regression is the formula of the cytoplasmic analysis (`regress_out_covariate`).
- After step 2 every gene has mean 0 and SD 1 in every sample. This removes the differences between samples
  in the balance of a gene (tissue, section, segmentation) and in its spread, before pooling.
- Step 3 is the convention of the cytoplasmic analysis (there only the upper side is clipped; here both
  sides, because the score has a sign). It touches rarely detected genes: their few non-zero scores lie far
  from the mean.
- What the `depth` version is: a correction for sensitivity (how many transcripts of the cell were counted),
  not a biological quantity. The corrected value is the score relative to cells of the same sample and depth,
  in SD units. Interpretation, limits and evidence in §10.10.
- Nothing else is removed at cell level. The cell-wide lean to one compartment stays in the data (advisor,
  §1) and is reported.

**Pooled.** The five corrected matrices are stacked. Then, with the parameters of the cytoplasmic analysis:

| Step | Setting | Constant |
|---|---|---|
| PCA | 50 components, arpack solver | `N_COMPS_PCA` |
| Neighbours | 30 nearest neighbours on the first 30 PCs | `N_NEIGHBORS`, `N_PCS` |
| UMAP | scanpy defaults, on the neighbour graph | |
| Clusters | Louvain on the neighbour graph at resolutions 0.5, 0.8, 1.0, 1.2, 1.5 (Leiden if the `louvain` package is missing on HGCC; `summary.txt` says which) | `RES_GRID` |

Random seed 0 everywhere. No resolution is chosen in this step; the choice belongs to the annotation of step 5.

### 5.2 Lists, corrections and runs: 24 tasks

| Factor | Values |
|---|---|
| Gene list | `primary` (V-abs first 500), `larger` (V-abs first 1000), `union` (V-abs 500 plus V-null 500, 630 genes) |
| Correction | `zscore`, `depth` |
| Run | `data`, `null`, `half_a`, `half_b` |

| Run | Counts | Question |
|---|---|---|
| `data` | Observed | The result |
| `null` | One draw of the count-preserving null of §4.2: every pair keeps its total, the transcripts are reassigned with the gene's cytoplasmic fraction in the sample | Is the structure more than abundance and counting? |
| `half_a`, `half_b` | Every transcript of a pair goes to half A with probability 0.5, otherwise to half B; the two halves sum to the data | Do the clusters repeat on independent transcripts of the same cells? No UMAP |

Every run goes through the whole procedure of §5.1 by itself (own correction, own PCA, own clusters). The
cell covariates (depth, nuclear share) are always those of the observed cell.

### 5.3 Execution and output

Heavy part on HGCC: SLURM array `4_embedding.sh`, 24 tasks, 16 CPUs and 64 GB each. Run on 2026-11-19: 20 to
43 min per task, Louvain in every task, 4.8 GB of results. The exact commands are in the header of
`4_embedding.sh` and in `code/3_ncd/README.md`:

1. Local: `make push`. HGCC: `git pull` in `~/hulab/projects/AIVC`.
2. Local: `make ncd-push` (sends the gene lists of steps 1 and 3).
3. HGCC, in `code/3_ncd/pseudo_ratio/`: `sbatch 4_embedding.sh`. `python3 4_embedding.py --status`
   lists the complete tasks; `sbatch --array=<ids> 4_embedding.sh` reruns failed ones.
4. Local: `make ncd-pull` (pulls `output/3_ncd/pseudo_ratio/4_embedding/`).

Output per task, `4_embedding/<list>/<correction>/<run>/`:

| File | Content |
|---|---|
| `cells.csv.gz` | Per cell: sample, id, coordinates, areas, depth, nuclear share of counts, detected genes of the list, UMAP, cluster at each resolution |
| `pca.npy`, `pca_variance.csv` | The PCs (order of `cells.csv.gz`), variance explained |
| `gene_scaling.csv` | Per sample and gene: mean and SD of r, slope on depth, detection rate |
| `cluster_gene_means.csv.gz` | Per resolution, cluster and gene: mean corrected score, mean r, detection rate |
| `cluster_sizes.csv` | Clusters by sample, with the median covariates |
| `checks.csv`, `summary.txt` | Correlation of PC1 to PC10 with the cell covariates, sample effect, check of the correction |
| `connectivities.npz` | The neighbour graph (data runs) |

No count matrix is written; the cells are those of `load_counts` in the same order (verified, §10.9).

Review, local (2 min): `4_review.py` with `review_utils.py` reads these files and writes `4_embedding/review/`:

| Folder | Content |
|---|---|
| `review/summary.txt` | All tables as text, the decision on top |
| `review/comparison/` | `comparison.csv` (one row per list and correction), `by_resolution.csv`, `list_agreement.csv`, `overview.png`, `umap_<list>_<correction>.png` (data and null by sample, cluster, depth, nuclear share) |
| `review/sample_effect/` | `sample_effect.csv` (per list, correction and sample), `sample_umap_data.png`, `sample_umap_null.png`, `sample_clusters.png` |
| `review/biology/` | `biology.csv` (one row per list and correction), `biology_by_resolution.csv`, `substates.csv` (one row per cluster), `cluster_markers_specific.csv`, `biology_substates.png`, `biology_markers_<list>_<correction>.png` |

The figures of the review are diagnostic. The annotated figures (tissue maps, marker plots) are made in step 5
for the chosen list (`ncd_ratio_utils.CHOSEN_LIST`) under both corrections (§5.6).

### 5.4 Review: criteria for the correction and the list

Everything is read at resolution 1.0 (`REF_RES`), with the other resolutions in `by_resolution.csv` and
`biology_by_resolution.csv`. The review has three parts.

**Part 1, comparison of the six combinations.**

| Criterion | Measure | Decides mainly |
|---|---|---|
| Sample effect | Share of a cell's neighbours from its own sample, divided by the sample's share of the cells (1 = perfect mixing), data and null; Cramér's V of cluster and sample | Correction |
| Depth and geometry | Largest Spearman of PC1 to PC10 with depth and with the nuclear share of counts; share of the variance of depth and of the nuclear share that lies between clusters | Correction |
| More than counting | Variance explained by the first 30 PCs and by PC1, data against null; number of leading PCs more than 10 % above the null; clusters of the null and their agreement with the data | List |
| Repeatable | Adjusted Rand index (ARI) of the clusters of half A and half B | List, correction |
| Agreement of the tasks | ARI of the clusters of the data between the six combinations | Whether the choice matters |
| Spatial pattern | Share of a cell's 10 nearest tumor cells in the tissue that are in its cluster, divided by the share expected from the cluster sizes; data against null | List |

**Part 2, sample effect per sample** (added on the user's request, to judge the correction by eye).
UMAPs with one sample in colour over the others, the same number of cells per sample, for the data and for
the null; the over-representation of each sample in each cluster; per sample the neighbour ratio of part 1,
the number of distinct samples among a cell's graph neighbours, and the share of its cells in clusters where
the sample is over-represented more than 3 times.

**Part 3, biology of the clusters** (added on the user's request, to judge the lists by what their clusters
are). All from the cluster means of the score:

1. Specific markers. The median over the genes of a cluster's mean corrected score is its general lean; the
   remainder per gene is the specific shift. Markers are the 30 genes with the largest positive remainder
   (shifted to the cytoplasm in this cluster) and the 30 with the largest negative one (shifted to the nucleus).
   Reason: in a cluster that leans as a whole, the genes with the highest raw mean only repeat the lean.
2. Expression or localisation. Per marker the detection rate in the cluster against all cells, and the mean
   score among the cells that detect the gene, cluster against all cells (minus the cluster's median of this
   difference). Reason: an empty pair scores 0, so expression alone moves a mean score. A description on the
   uncorrected score, not a test.
3. Gene classes. Hallmark sets, curated programs, GO BP and Reactome sets (`data/_utils/`), surface and
   secreted genes (name-based), for the union list the part of the gene. Hypergeometric test against the genes
   of the list, both directions, at least 4 hits, Benjamini-Hochberg over all tests of a combination, q below 0.01.
4. Type. Uniform shift share U = (general lean)² / (mean over the genes of the squared mean corrected score):
   near 1 if all genes shift together, near 0 if few genes shift. Lean band: U of 0.4 or more. Class-marked
   substate: U below 0.4 and a class. Unmarked: neither. These types belong to the review of step 4; step 5
   types the clusters differently (§5.6).
5. Quality per cluster: best Jaccard overlap with a cluster of half A, half B, the null and the other lists;
   samples that contribute at least half their expected share; same-cluster tissue neighbours over chance.
   Solid substate: class-marked, Jaccard 0.3 or more with both halves, below 0.1 with the null, 3 or more samples.
6. Control: the clusters of the null go through 1 to 4. Sensitivity: the types at every resolution.

Limits of part 3: it is a screening for the choice of the list, not the annotation of step 5. Markers come
from cluster means, not from a test per cell. A longer list holds more genes of each class. The halves carry
half the transcripts, so their overlap understates repeatability. The thresholds (30 markers, 4 hits, q 0.01,
Jaccard 0.3 and 0.1, 3 samples) were fixed before the tables were read; the lean-band rule was changed once
(§8).

**Decision rule, fixed before the numbers were read.** First the correction, on the primary list and
confirmed on the other two: the version with the weaker sample and depth effect, unless it loses
repeatability. Then the list, within the chosen correction: structure above the null, repeatability, spatial
pattern, content of the clusters. Tie rule: if the lists differ little, the primary list stays (smallest
target for the later prediction, §4.4). No single number decides; Claude gives the evidence and a
recommendation, the user decides.

### 5.5 Expectation, and where the checks stand

Expectation (advisor): not all cytoplasmic substates are recovered. The ratio substates should show a spatial
pattern and some should have a biological meaning. One specific expectation: surface markers have an unbalanced
distribution between nucleus and cytoplasm, enter the target list, and mark a class of tumor cells at the tumor
boundary.

Checks that decide whether a cluster is a ratio substate:

| Check | Question | Where it is done |
|---|---|---|
| Count-preserving null | Is the cluster more than abundance and counting? | Per cluster in step 4 (§10.9), per label in step 5 (§10.11): Jaccard with the null clusters |
| Split halves of the transcripts | Does the cluster exist in both halves? | Per cluster in step 4, per label in step 5: Jaccard with the clusters of the halves |
| Samples | Is the cluster present in several samples? | Per cluster in step 4, per label in step 5 |
| Space | Is there a spatial pattern? | Same-cluster tissue neighbours in steps 4 and 5; distance to the tumor boundary, to immune cells and fibroblasts, and tissue maps in step 5 |
| Cell geometry (cell area, nucleus share of the area) | Reported, not removed | Nuclear share of the transcripts in step 4; areas per label in step 5 |
| Cytoplasmic substates (agreement of labels) | New information, or expression seen again? Reported, not a pass criterion | Step 5 |

Step 5 (§5.6) chooses the resolution and annotates the clusters of the chosen list under both corrections.
The annotation is independent of the cytoplasmic substates; the agreement with them is a side result. The
surface-marker class is looked for explicitly: a cluster marked by surface-marker genes of the target list,
and its distance to the tumor boundary (result in §10.11: not found). Two reading notes. Transcripts of
neighbouring cells assigned to a boundary tumor cell would give a similar picture; no correction is applied
(§3). mRNAs of surface proteins are translated at the ER, so their imbalance is first a property of the gene;
whether it differs between cells is the question.

### 5.6 Step 5: resolution, annotation and figures under both corrections

Requested by the user on 2026-11-20: step 5 runs for V-abs 500 under `zscore` and under `depth`, with the same
intermediate results for both; the correction is decided afterwards, on which one gives the more distinct and
the more biologically meaningful clusters. The step has a resolution selection, an initial run and an audit
with fine tuning, as the cytoplasmic substate analysis. The annotation is self-contained: it does not have to
reproduce the cytoplasmic substates.

Script `5_annotation.py` with `annotation_utils.py`, local, 2.5 min. It reads the task folders of step 4 and
recomputes the corrected score of every cell from the local counts (checked against the cluster means of
step 4). Nothing is re-clustered: the five stored resolutions are used.

| Step | Content | Rule |
|---|---|---|
| 1. Resolution sweep | Per resolution: clusters by type, distinct gene classes, clusters repeated in both halves, clusters the null also shows, solid clusters, ARI of the halves, Cramér's V with sample, spatial ratio | Markers, classes, Jaccard overlaps and thresholds of §5.4; the types are those of row 3. Solid: class-marked, Jaccard 0.3 or more with both halves, below 0.1 with the null, 3 or more samples (a cluster that follows expression level is not solid). Suggested resolution: the smallest one with the most distinct classes among solid clusters (the rule of the cytoplasmic sweep, with the checks of step 4). The value used is set in `CONFIG` after the audit |
| 2. Cluster table | Size, samples, covariates, specific markers in both directions, classes, type, quality | Markers, classes and quality as §5.4, part 3; type as row 3 |
| 3. Annotation | Automatic label per cluster, then the reviewed labels of `CONFIG`; clusters with the same label merge | One rule for every cluster (user, 2026-11-20): the best gene class of its specific markers and the direction of the markers that carry it; without a class "Unmarked". The uniform shift share U of §5.4 is reported and decides no label. Flag: `expression_rho`, the Spearman correlation over the 500 genes of the specific shift with the detection rate of the gene in all cells; at 0.6 or more in absolute value the cluster "follows expression level", and the label says so with the direction of the cell-wide lean. Types: follows expression level; else class-marked; else unmarked. Confidence: high = solid (class-marked only); review = also in the null (Jaccard 0.1 or more), or fewer than 2 samples, or Jaccard with a half below 0.1; medium = other class-marked |
| 4. Labels | The measures of step 2 for the merged labels | Jaccard with the halves and the null: best over all five resolutions, because a merged label may match a coarser cluster. Also: share of a cell's graph neighbours with its own label over chance; silhouette on the 30 PCs (30,000 cells) |
| 5. Class scores | Per cell the mean corrected score over the genes of a class, z-scored over the cells; mean per label | Classes: the curated programs, surface and secreted genes, and every class found for a cluster or label |
| 6. Characteristics | Depth, nuclear share, cell area, nucleus share of the area, detected genes; distance to the nearest non-tumor cell (tumor boundary; "Unknown" cells do not count), immune cell and fibroblast | Medians per label |
| 7. Cytoplasmic substates | Cross-table, ARI and AMI with the pooled sample-corrected cytoplasmic labels of the same cells | Reported only; not a criterion and not used for the labels |
| Final comparison | One table for the two corrections, the label tables side by side, the correspondence of the two label sets | Evidence and recommendation by Claude; the user decides |

Workflow: initial run with `CONFIG = {"res": None, "manual_labels": {}}` for both corrections; audit by Claude
of the tables at every resolution and of the figures; the resolution and the labels per cluster are written into
`CONFIG` with dated reasons; refined run with the same script.

Why the flag. The cell-wide lean is kept in the data (§5.1), and the correction centres every gene over the
cells, not every cell over its genes. With r = log2((c+1)/(n+1)) a frequently detected gene follows the lean of
its cell and a rarely detected gene stays near 0. In a cluster made by the lean, the genes that are "enriched"
after the cluster's median is removed are therefore the frequently detected ones (or, in a nucleus-leaning
cluster, the rarely detected ones). Such a cluster gets a gene class like any other, and the flag shows that
the class reflects the expression level of its genes. The cut of 0.6 was set after the values were seen
(programs and their mirrors at most 0.52, the clusters of the lean at least 0.63); it adds a note to a label
and never decides its class.

Output, `5_annotation/<correction>/` (the same files for both corrections) and `5_annotation/comparison/`:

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

### 5.7 Step 6: link of the labels to tumor stress under both corrections

Requested by the user on 2026-11-21: step 6 runs for both corrections in parallel, with the same results for
each in its own folder, and follows the stress analysis of the cytoplasmic substates
(`plans/stress_substate_exploration.md`; its §3 to §5 define the axes, the groups, the stress subtypes and the
statistics). The expectation is that of §5.5 and of the user (2026-11-14): what counts is whether the NCD
substates are linked to tumor stress, primarily environmental stress.

Script `6_stress.py` with `stress_link_utils.py`, local, 17 min. The statistics and the figure helpers are
imported from `expression/stress_utils.py` and `stress_figures.py`, which are not changed.

**Input.** The per-cell stress table of the stress analysis (`output/3_ncd/expression/stress/stress_axes/`:
28 axes, their pooled z values and groups, the two stress labellings, the 200 um blocks), read and not
recomputed; the labels of step 5; the PCs and the neighbour graph of step 4; the PCs, graphs and labels of the
pooled cytoplasmic and nuclear expression analyses. Cells: the 596,389 cells of the NCD analysis, all found in
the stress table (623,838 tumor cells). The pooled z values and the groups of the table are kept, so the
thresholds are those of the cytoplasmic analysis.

| Part | Content |
|---|---|
| A. Profile | Per label and axis the median pooled z and the share in the High group. Per axis the R2 of the labels beyond sample, R2(axis ~ sample + label) minus R2(axis ~ sample), with block-bootstrap interval; the same beyond sample, depth and nuclear share of the transcripts (slopes per sample); Kruskal-Wallis epsilon2 |
| B. Groups against labels | Per axis Cramér's V and AMI of the High / Low (Close / Away) group with the labels and with the clusters. Per label and axis the log2 odds ratio, pooled, Mantel-Haenszel (stratified by sample) and per sample |
| Stress subtypes | Labels against the environmental and the expression stress subtypes: contingency, log2 enrichment (pooled, per sample, and against the expectation within sample), Cramér's V and AMI with interval |
| D. Class scores | Spearman correlation of the per-cell class scores of step 5 with every axis, pooled and partial on sample |
| C. Information | Ridge on the 50 PCs, out-of-fold over 5 spatial-block folds and over the samples: R2 and AUROC per axis; the same with the axes standardised within sample; R2 by decile of depth; Moran's I of every axis on the neighbour graph. Feature sets: NCD score (one per correction), nuclear expression, cytoplasmic expression, nuclear + NCD, and nuclear + cytoplasmic as the benchmark of what is added to nuclear expression |
| Reference | Parts A, B and the stress subtypes for the cytoplasmic and the nuclear expression substates of the same cells, through the same code |
| Comparison | The two corrections and the two references side by side |

Rules:

- **Reproducible** (as in the cytoplasmic analysis): absolute log2 odds ratio (or log2 enrichment) above 0.5,
  bootstrap interval excludes 0, same sign in at least 3 of the 5 samples.
- **A sample counts for the sign only with at least 20 cells of the label.** The continuity correction gives a
  label that is absent from a sample a sign as well.
- **Reproducible within sample** (added here): reproducible, and the sample-stratified value has the same sign
  and is above 0.5 in absolute value. For the odds ratios this is the Mantel-Haenszel log2 odds ratio; for the
  stress subtypes the log2 enrichment against the expected count summed over the samples (independence within
  each sample). The pooled odds ratio of a label that sits mostly in one sample
  is a difference between samples (the LC-specific label under `depth`: pooled +4.6 with `k_myeloid`,
  stratified +0.5). The figures and the counts of §10.12 use this flag.
- **Bootstrap:** 100 resamples of the 200 um blocks, drawn within each sample.
  `stress_utils.block_resample` of the cytoplasmic analysis draws the blocks over all samples together (it
  reads the sample as the text before the first "_" of the block id, which is "Xenium" for every block),
  against its description. Step 6 has its own function; the reference labels go through it as well.
- **"Low depth" is left out** of the association measures (`zscore`: 16.6 % of the cells), as in the
  cytoplasmic analysis. The labels that follow expression level are kept; every table carries the type of the
  label.
- **Cell-shape axes.** `cell_area` and `nucleus_ratio` belong to the 20 environmental axes of the stress
  analysis. For the NCD score they are close to its own covariates (within-sample Spearman correlation of
  `nucleus_ratio` with the nuclear share of the transcripts 0.82, of `cell_area` with depth 0.71). Every
  summary is therefore also given for the 18 environmental axes without them, and the headline figures leave
  them out. The two granule axes ("other") follow depth as well (0.41).

Output, `6_stress/<correction>/` (the same files for both corrections), `reference/`, `comparison/`:

| Folder | Tables | Figures |
|---|---|---|
| `<correction>/` | `profile.csv`, `correspondence_axes.csv`, `correspondence_labels.csv`, `contingency_stress_env.csv`, `contingency_stress_expr.csv`, `stress_subtype_correspondence.csv`, `stress_subtype_summary.csv`, `signal_strength.csv`, `class_correlation.csv`, `information.csv`, `information_within_sample.csv`, `information_by_depth.csv`, `information_summary.csv`, `morans_i.csv`, `summary.txt` | `profile_heatmap.png`, `odds_ratio_heatmap.png`, `dotplot_label_axes.png`, `boxplot_axes_by_label.png`, `stacked_groups_by_label.png`, `stress_subtype_enrichment.png`, `stress_subtype_composition.png`, `sankey_labels_vs_stress.png`, `forest_reproducible.png`, `class_axis_heatmap.png`, `information.png`, `information_gain_and_morans_i.png`, `information_by_depth.png`, `spatial_<label>_vs_<axis>.png` (the three strongest pairs reproducible within sample, one per label), `spatial_labels_vs_stress_<sample>.png` |
| `reference/` | `cytoplasmic_*.csv`, `nuclear_*.csv`: the tables of parts A, B and the stress subtypes | |
| `comparison/` | `comparison.csv` (one column per labelling), `axes_both.csv` and `information_both.csv` (one row per axis), `reproducible_pairs_both.csv` (pairs reproducible within sample under either correction) | `comparison.png` |
| `summary.txt` | All summaries as text | |

## 6. Fallback if single-cell scores are too sparse

Ratio of summed counts over small groups of cells (neighbours in expression space or in the tissue), which
replaces single transcripts by tens of transcripts per gene. An option only; not planned.

## 7. Planned steps

| Step | Content | Output to review |
|---|---|---|
| 0 (`0_counts.py`, done) | Counts check on the most expressed genes: share of empty, cytoplasm-only, nucleus-only and two-sided pairs per sample; pairs and cells per gene with two or more transcripts; distribution of r; detection rates by expression rank | One table and one figure; sets N |
| 1 (`1_filter.py`, done) | Gene filter (§3) | Gene list with detection rates |
| 2 (`2_selection.py`, done) | Score, null, and the three candidate lists V-null, V-abs and M (§4.1 to §4.4) | Per-gene table, the three rankings; sets the list size |
| 3 (`3_audit.py`, done) | Audit of V-null against V-abs, M as reference (§4.5); V-abs chosen (§4.6) | Comparison with recommendation; the target list |
| 4 (`4_embedding.py` on HGCC, `4_review.py` local; done, run and audited 2026-11-19) | Pooled embedding and clustering for three gene lists and two corrections, each on the data, the null and two transcript halves (§5.1 to §5.3); audit of list and correction (§5.4) | Diagnostic figures and comparison table; the list and the correction to carry on |
| 5 (`5_annotation.py`, local; run and audited by Claude 2026-11-20, decision on the correction open) | Resolution, annotation and figures of the clusters of V-abs 500 under both corrections; final comparison of the corrections (§5.6) | Annotated figures and the comparison table; the correction to carry on |
| 6 (`6_stress.py`, local; run and audited by Claude 2026-11-21) | Link of the labels of step 5 to stress under both corrections (environmental and expression stress of `plans/stress_substate_exploration.md`; §5.7) | Stress tables and figures per correction, the comparison with the expression substates as reference |

Rules:

- One step at a time. A step is not implemented before the results of the previous step are reviewed with the
  user and both agree to go on. This holds strictly for steps 0 to 3, which fix the genes.
- Where a heavy step runs (local or HGCC) is asked before the run.
- Every script has a `--quick` mode where it reads the counts (20,000 random cells per sample, output in
  `<step>_quick/`). A quick run is a development check, not a result, and its folder is deleted afterwards.
- Every figure is saved at 300 dpi (`ncd_ratio_utils.FIG_DPI`), also the diagnostic ones (user, 2026-11-19).
- The steps of this table are all on the pseudo-count score. Steps 0 and 1 are also the first two steps of the
  raw-ratio analysis, which reuses their outputs.
- Folders (since 2026-11-22, parallel for the two scores). Code in `code/3_ncd/`: `shared/` holds
  what does not depend on the score (`0_counts.py`, `1_filter.py`, `check_upstream.py`, `gene_biotype.py`) and
  the helper modules of both analyses (`ncd_ratio_utils.py`, `review_utils.py`, `annotation_utils.py`,
  `stress_link_utils.py`); `pseudo_ratio/` holds steps 2 to 6 of this document (`2_selection.py` to
  `6_stress.py`); `raw_ratio/` holds the same steps of the raw-ratio analysis. `subtype_utils.py` in
  `code/3_ncd/` is shared with the cytoplasmic analysis. Outputs in `output/3_ncd/`, with the
  same three subfolders and one numbered folder per step (`shared/0_counts/`, `shared/1_filter/`,
  `shared/upstream_check/`, `pseudo_ratio/2_selection/` to `pseudo_ratio/6_stress/`; map in the `README.md`
  there). `ncd_ratio_utils.step_dir` resolves the folder of a step. A script is run from its own folder.

## 8. Decisions and their rationale

All decided on 2026-11-18 by the user unless noted; the Log has the order of events.

| Decision | Value | Why | Alternatives considered | Evidence |
|---|---|---|---|---|
| NCD indicator | Cytoplasm-to-nucleus ratio per gene and cell | Advisor: the most direct indicator of the balance; the residual model removed what may be biology | Model without kappa (later option) | §1 |
| Score | r = log2((c + 1) / (n + 1)) | One rule covers the empty, cytoplasm-only and nucleus-only pairs; symmetric; grows with the evidence | Raw ratio c / n with rule-based special cases: dropped on 2026-11-18, taken up again on 2026-11-22 as a parallel analysis in its own document (`plans/ncd_raw_ratio_exploration.md`) | §2 |
| Leakage | Not considered | All transcripts of a tumor cell are treated as its own | Flagging genes of neighbouring cell types | §3 |
| Cells of the analysis | Tumor cells with at least one nuclear transcript | A cell with zero nuclear transcripts has n = 0 for every gene and scores positive on every detected gene: a segmentation artefact that would add variance to every gene and sit in the embedding as cells with only positive scores. 2.7 to 8.3 % of the tumor cells per sample | Rule by segmentation (nucleus area missing): differs by 137 cells that have a small nucleus without any transcript; the user chose the count rule, which leaves no cell with an empty nucleus | §2, §10.8 |
| Genes of the analysis | Protein-coding panel genes only (4972 of 5001), applied before the expression filter | The project studies NCD as a response to tumor stress. For a coding RNA the cytoplasmic share is what is available for translation; long non-coding RNAs are mostly held in the nucleus as a fixed property of the gene, so their balance is extreme but hardly differs between cells. Applied first, so that the universe is defined once and "top N" means the N most expressed coding genes | Keeping all genes; restricting after the expression filter (same genes within about a dozen at the margin, but the filter would have two parts to explain). The effect is small: V-abs had only NORAD and H19 among its first 1000 | §2, §10.8 |
| Quality filter | None (all decoded transcripts) | The low-quality share is the same in both compartments, so it does not shift the balance; the gain is small (variance of the score 3 to 4 % lower, gene ranking nearly unchanged), the cost is 10 to 17 % fewer transcripts in already sparse scores, and the counts would differ from the earlier stages | Q20: kept as a possible sensitivity check | §10.8 |
| Gene filter, measure | Mean count per cell (cytoplasmic + nuclear), ranked within sample | The filter is about whether tumor cells express the gene at all | | §3 |
| Gene filter, N | 3000 (2967 genes) | The filter only has to remove genes with too little data; the variance ranking then does the selecting. 3000 keeps every one of the 2436 measurable genes. The embedding uses the target list, not the filtered genes, so the sparser extra genes do not reach it. Above 3000 nothing is gained. Re-examined when the list size went to 500: a stricter N only deletes genes from the list (37 of the 500 at N = 2000, 15 at N = 2500), and the deleted genes are subset-expressed state genes (POSTN, CXCL9, SERPINE1, IFIT2, PLAU, HMMR) | 2000 (nearly every kept gene measurable, but 488 measurable genes lost) and 2500 (the value of the rule fixed before the run; 80 measurable genes lost). All three are reasonable | §10.2 to §10.4 |
| Samples required | 3 of 5, in the filter and in every list | The analysis looks for substates shared by the samples; a gene expressed or variable in one or two tumors cannot support one. 3 of 5 tolerates two samples in which a gene is weak | 5 of 5 would drop 697 of the 2967 genes; pooled selection is dominated by the large samples (§4.1) | §10.5 |
| Cells used for the statistics | Cells in which the gene is detected | Empty pairs score 0 for every gene; with them every statistic measures the detection rate | All cells | §4.1 |
| Data required for V-null | 200 cells with two or more transcripts, in the sample | Single-transcript cells carry no information on variation, so the statistic needs cells with two or more transcripts. 200 is a round minimum fixed before step 0; it was not tuned. Also the definition of a measurable gene | | §4.2, §10.1 |
| Null | Count-preserving, 20 draws, evidence z of at least 3 | Same sparsity and abundance as the data. 20 draws are enough to estimate the mean and SD of the null variance; z of 3 is a conventional evidence threshold, fixed before the run. The threshold matters little: 95.0 to 99.5 % of the genes with enough cells pass it, by sample | | §10.6 |
| Candidate lists | V-null, V-abs and M, same size, same aggregation | The user asked whether absolute variation or variation above a null is the better rule and to try both; M was the alternative by mean score | | §4.3 |
| List size | Primary list 500; the first 1000 as nested check; 250 a possible further check | The selected genes are the later prediction target (their NCD, or their cytoplasmic expression if NCD is not feasible), and more genes, above all weakly informative ones, make the prediction harder. The gene statistics give no natural cut: quality falls gradually along the ranking. The first 500 are better detected (median 15 % against 9 % for the second 500), the samples agree on them more, they hold 63 % of the non-zero scores of the 1000 and 37 of its 55 surface genes. The lists are nested, so step 4 could test whether 1000 changes the substates; it does not add a solid substate (§10.9), and 500 was confirmed on 2026-11-19 | 1000 as primary (the first decision, when sparsity of the score was the main argument); 250, 750 | §10.7 (rank bands) |
| M | Reference only, not a candidate | M ranks genes that sit constantly in one compartment, not genes that differ between cells, and substates need the latter. 412 of its first 500 genes are nuclear-leaning, a third of the first 500 are not measurable, and it holds about half as many program genes as the variation lists | | §10.6 |
| Target list | V-abs | Decided on the audit at size 1000, on biological plausibility of the gene content: there the genes only in V-abs were surface receptors, junction and signalling genes and those only in V-null mostly nuclear-retained RNAs, and V-abs loses little by the null criterion (nearly all of its own genes exceed the null). Both lists are equally stable under a split of the cells | V-null: less tied to the expression level. At size 500 the comparison is closer (370 of 500 genes shared; V-abs ahead on surface and secreted genes, V-null on interferon, proliferation and TNFa genes and on independence from expression: 363 against 275 genes kept when expression is held fixed). The user kept V-abs and added the union of the two lists (630 genes) as a check of step 4; outcome: the V-null part adds clusters that the null also shows, V-abs stays (§10.9) | §10.7 |
| Correction before pooling | Within each sample, per gene: z-score, in two versions, without (`zscore`) and with (`depth`) a regression on depth first; both run and compared | Per-sample z-scoring removes the sample differences in the balance and spread of a gene, as in the cytoplasmic analysis. Whether depth should also be regressed out was not clear for a ratio, so the user asked to run both and to judge them by the sample effect | One version only | §5.1 |
| Correction after step 4 (user, 2026-11-19; reopened 2026-11-20, see the next row) | `depth` | (1) Weaker sample effect on every list and for every sample: neighbours from the own sample 2.73 against 3.08 times chance (V-abs 500), Cramér's V of cluster and sample 0.16 against 0.19. (2) No PC follows depth (0.05 against 0.33). (3) Under `zscore` the null embedding itself separates the samples (1.75 times chance) and follows depth, so part of its structure is a counting effect of depth; under `depth` the null mixes the samples (1.10), visible in the UMAPs by sample. (4) The two transcript halves agree more at resolution 1.0 (0.174 against 0.138). It is also the form of the cytoplasmic analysis | `zscore`: more repeatable only at resolution 0.5 for the 500 list and the union (0.36 against 0.22), where the clusters are bands along depth and nuclear share | §10.9; interpretation of the correction in §10.10 |
| Correction: decided after step 5 (user, 2026-11-20) | Open. Both corrections are annotated in step 5 with the same procedure | The user wants to judge the corrections on the annotated clusters: which gives the more distinct and the more biologically meaningful substates. The review of step 4 judged them on sample effect, depth and repeatability | Keeping the decision of 2026-11-19 | §5.6, §10.11 |
| Cell-level lean | Not removed, reported | Advisor: the cell-level terms may be biology (§1). Depth is the amount of RNA, not the balance, so the depth version does not remove the lean | Regressing out the nuclear share of counts | §5.1 |
| Embedding parameters | 50 PCs computed, 30 used, 30 neighbours, Louvain at five resolutions | The values of the cytoplasmic analysis, so the two analyses can be read side by side. Not tuned | | §5.1 |
| Runs per list | Data, count-preserving null, two transcript halves | The null shows what abundance and counting alone give; the halves show whether a cluster repeats on independent transcripts. All heavy work of the audit is done in one HGCC round | Data only; data and null | §5.2 |
| Where step 4 runs | HGCC, SLURM array of 24 tasks; the user submits and pulls | The user's choice | Local | §5.3 |
| When list and correction are chosen | The list right after step 4 (2026-11-19). The correction after step 5 (changed by the user on 2026-11-20; first plan: both after step 4) | The lists differ little and the tie rule holds, so one list is enough for the annotation. For the correction the user wants the annotated clusters as evidence | Both after step 4 | §5.4, §5.6 |
| Decision rule of the review | Correction first, then the list within it; tie rule: the primary list stays | Fixed before the numbers were read, so that the choice does not follow the result | A composite score: not used, the criteria measure different things | §5.4 |
| Gene list for the substates (user, 2026-11-19) | V-abs 500, the primary list, confirmed | (1) On the quantitative measures the three lists differ little, so the tie rule holds: the smallest list is the easier prediction target. (2) Biology of the clusters: with `depth` it gives EMT, interferon and G2/M as separate clusters at the reference resolution, 1 class-marked cluster in the null, and the weakest sample effect of the three. (3) The same solid substate (EMT) appears with every list, so nothing solid is lost | V-abs 1000: slightly more repeatable (ARI of the halves 0.213 against 0.174) but no further solid substate, interferon merged into the CC cluster, more classes (hypoxia, TNFa, lysosome) only from resolution 1.2. Union: its extra clusters are marked by the V-null genes and the null shows clusters with the same marking | §10.9 |
| Lean-band rule of the step 4 review | Uniform shift share U of 0.4 or more | A band shifts all genes together, a substate few genes; U measures exactly that and separates the clusters cleanly (bands 0.54 to 0.80, the others 0.18 or less, one cluster at 0.42) | Mean nuclear share of the cluster's cells, at least 0.5 SD from the mean (first version): it put the EMT cluster among the bands, and was replaced before the tables were used for the decision | §5.4 |
| Annotation rule of step 5 (user, 2026-11-20) | Every cluster is named by the gene class of its enriched genes (enrichment of the score, not of expression). U is reported only. A cluster whose enrichment follows the detection rate of the genes (absolute Spearman correlation 0.6 or more) is flagged "expression-level" | The user asked for labels from the function of the enriched genes instead of a threshold on U set by Claude. The clusters called lean bands do have enriched genes: secreted genes against RNA-metabolism and Myc-target genes, with the sign following the lean; the correlation with the detection rate is 0.63 to 0.98 there and at most 0.52 in the programs. The flag keeps such a label from being read as a functional state | Labels by U (first version of step 5, replaced). Enrichment labels without the flag. Centring every cell before the embedding: it removes the lean, which is kept on the advisor's judgement (row "Cell-level lean"); a sensitivity analysis at most | §5.6, §10.11 |
| Resolution of the clustering | Not chosen in step 4; the review reads 1.0 | The choice depends on the annotation; five resolutions are stored for every task | | §5.1, §5.5 |
| Resolution of step 5 (Claude's audit, 2026-11-20) | 1.2 for both corrections | The smallest resolution at which every program (EMT, interferon, G2/M, each with its nuclear mirror, and the EMP1/HOPX cluster) is a separate and complete cluster under both corrections. At 0.8 interferon is merged with the EMP1/HOPX cluster (`zscore`) or G2/M has no cytoplasm-shifted cluster (`depth`); at 1.0 G2/M has 2,308 cells under `zscore`; 1.5 adds no program under `zscore` and one more mirror under `depth`, with three unmarked clusters holding 32 % of the cells. One resolution for both keeps the annotations comparable | The value of the sweep rule (0.8 for both): the rule counts classes among solid clusters, and only the EMT cluster is solid at any resolution, so it does not separate the resolutions | §10.11 |
| Labels of step 5 (Claude's audit, 2026-11-20) | A program is named once per direction: "X" when its genes are the markers shifted to the cytoplasm, "X, nuclear" when the same genes are the markers shifted to the nucleus. The clusters that follow expression level are named by the class all of them share (secreted genes, relatively nuclear or relatively cytoplasmic) and merged per direction. Clusters without a class are named from their markers and covariates | Independent of the cytoplasmic substates (user). The mirror clusters carry the same genes in the other compartment, which is the information specific to NCD, so they are not merged with the program | Merging a program with its mirror; labelling by the cytoplasmic substate with the largest overlap | §10.11, comments in `5_annotation.py` |
| Step 6 under both corrections (user, 2026-11-21) | The stress link is computed for `zscore` and `depth` with the same outputs, modelled on the stress analysis of the cytoplasmic substates | The correction is not decided; the stress link is one more piece of evidence for it | Waiting for the decision before step 6 | §5.7, §10.12 |
| Rules of step 6 (Claude, 2026-11-21) | Bootstrap blocks drawn within sample; a sample counts for the sign with 20 cells of the label or more; second flag "reproducible within sample" (Mantel-Haenszel odds ratio); summaries also without the two cell-shape axes; nuclear + cytoplasmic expression as benchmark of the gain over nuclear expression | Each rule answers something seen in the first full run: the resampling of the earlier analysis pooled the samples; a one-sample label passed the pooled rule; `nucleus_ratio` alone set every maximum; a gain without a benchmark cannot be read | Using the rules of the cytoplasmic analysis unchanged (kept as the flag `reproducible`) | §5.7 |
| Order of work | One step at a time, each after review | The gene selection fixes everything downstream | | §7 |

Open:

- The model without kappa (advisor's alternative 2), after the ratio analyses.
- The parallel analysis on the raw ratio (`plans/ncd_raw_ratio_exploration.md`): its gene selection (target list V-null 500)
  and its embedding under both corrections are done (2026-11-22); its annotation and its stress link under both corrections are done (2026-11-23). No comparison of the substates of the two
  scores is planned (user, 2026-11-22).
- 250 genes as a further nested check of the list size.
- Q20 as a sensitivity check, if a result looks fragile.
- The output of a later prediction model for NCD: cytoplasmic fraction with a binomial likelihood, uncorrected r with
  depth as input, the corrected score, or the substate label (options with their arguments in §10.10, point 4).
  Not decided; the corrected score of step 4 is an analysis tool, not the target by default.
- The correction (`zscore` or `depth`): kept open by the user after steps 5 and 6 (2026-11-21); both sets of
  results are kept. Evidence: the comparison of step 5 (§10.11) and the stress link of step 6 (§10.12), which
  hardly separates the two.
- Whether `stress_utils.block_resample` of the cytoplasmic stress analysis is corrected and that notebook rerun
  (§5.7). On the same cells the intervals with the corrected resampling are about as wide (§10.12).
- Still open after step 5 (§10.11): whether the dominant axis (cell-wide lean) is biology or segmentation
  geometry; whether the nucleus-shifted mirror clusters are states or counting noise.

## 9. Where the earlier analysis is

| Item | Location |
|---|---|
| Plan document of the residual model (stale) | `plans/old/ncd_exploration_stale_residual_model.md` |
| Scripts `7` to `13` and `ncd_utils.py` | `code/3_ncd/old/ncd_residual/` (do not run from there) |
| Outputs and run logs | `output/3_ncd/old/ncd_residual/` |

## 10. Results

All results of §10.1 to §10.7 are from the last rerun of 2026-11-18, on the cells of the analysis (tumor cells
with at least one nuclear transcript) and the genes of the analysis (protein-coding panel genes; §2). What the
two reruns changed is in §10.8.

### 10.1 Step 0: counts check (run 2026-11-18)

What was run:

- Script `code/3_ncd/shared/0_counts.py` with `ncd_ratio_utils.py`, local, about 40 s. Log:
  `code/3_ncd/shared/logs/0_counts.log`.
- Input: the cytoplasmic and nuclear count matrices of the five samples, the 4972 protein-coding genes. Cells: BC 97,480,
  OC 155,852, CC 212,479, LC 43,054, Prostate 87,524.
- Output: `output/3_ncd/shared/0_counts/`. Start with `summary.txt` and `counts_overview.png`.

| File | Content |
|---|---|
| `gene_table.csv` | Per sample and gene: expression, rank, detection, cells with two or more transcripts, pair types, mean and variance of r |
| `gene_consensus.csv` | Per gene: the N at which it enters the set, measurable or not, medians over samples |
| `by_n.csv` | Per sample and N: sparsity, pair types, the genes at the margin |
| `pair_composition.csv` | Non-empty pairs by number of transcripts and type |
| `retention.csv` | Known gene groups kept by N |
| `measurable_curve.csv` | Share of measurable genes along the order of entry |

Definitions:

- Gene set of N: genes in the top N by mean count per cell in at least 3 of 5 samples (§3). The set is
  slightly smaller than N (2000: 1950 genes; 2500: 2487; 3000: 2967).
- Measurable gene: at least 200 cells with two or more transcripts in at least 3 of 5 samples. This is the data
  the variation statistic needs (§4.2). 2436 of the 4972 genes are measurable.

Check: the summed counts of the pairs equal the sums of the matrices in every sample. With all 4972 genes the
share of non-empty pairs is BC 5.3 %, OC 7.2 %, CC 3.2 %, LC 16.1 %, Prostate 5.0 %.

### 10.2 Sparsity by N

Range over BC, OC, CC and Prostate; LC separately, because its depth is about three times higher.

| N | Genes | Non-empty pairs | LC | Pairs with two or more transcripts | LC | Non-zero scores per cell (median) | LC |
|---|---|---|---|---|---|---|---|
| 1500 | 1395 | 8.2 to 18.3 % | 39 % | 1.6 to 4.7 % | 18.1 % | 98 to 225 | 500 |
| 2000 | 1950 | 6.7 to 15.2 % | 33 % | 1.3 to 3.6 % | 14.4 % | 112 to 261 | 596 |
| 2500 | 2487 | 5.7 to 12.9 % | 29 % | 1.0 to 2.9 % | 12.0 % | 122 to 283 | 659 |
| 3000 | 2967 | 5.0 to 11.4 % | 25 % | 0.9 to 2.5 % | 10.4 % | 128 to 297 | 691 |
| 4972 | 4972 | 3.2 to 7.2 % | 16 % | 0.6 to 1.6 % | 6.4 % | 135 to 315 | 733 |

The share of non-empty pairs falls slowly with N. From 2000 to 3000 the set grows by about 1000 genes, the
share of non-empty pairs falls by 2 to 4 points (8 in LC), and a cell gains 16 to 36 non-zero scores (95 in LC).

### 10.3 Types of non-empty pairs (N = 3000)

| Transcripts in the pair | Share of non-empty pairs | Cytoplasm only | Nucleus only | Both |
|---|---|---|---|---|
| 1 | 78 to 82 % (LC 59 %) | 44 to 55 % | 45 to 56 % | 0 |
| 2 | 14 to 15 % (LC 21 %) | 27 to 39 % | 27 to 37 % | 31 to 38 % |
| 3 to 4 | 4 to 5 % (LC 13 %) | 15 to 26 % | 14 to 22 % | 56 to 66 % |
| 5 and more | 1 to 2 % (LC 7 %) | 5 to 12 % | 3 to 7 % | 84 to 91 % |

The cytoplasm, nucleus and both columns are shares within the row, ranges over the five samples.

- The advisor expected cytoplasm-only pairs to be rare. They are 40 to 51 % of the non-empty pairs. The cause is
  counting: most pairs hold one transcript, which is in one compartment by necessity. Where a gene has five or
  more transcripts in a cell, 5 to 12 % of the pairs are still cytoplasm-only and 3 to 7 % nucleus-only.
- The balance of cytoplasm-only against nucleus-only differs by sample: nucleus-only is ahead in BC and OC,
  cytoplasm-only in CC, LC and Prostate. The per-sample standardisation has to absorb this sample effect.
- For the variation statistic only the pairs with two or more transcripts count (§4.2): 18 to 22 % of the
  non-empty pairs, 41 % in LC.

### 10.4 Choice of N

| N | Genes | Measurable in the set (of 2436) | Not measurable in the set | Measurable genes left out | Measurable among the last 250 genes entered |
|---|---|---|---|---|---|
| 1500 | 1395 | 1395 | 0 | 1041 | 100 % |
| 2000 | 1950 | 1948 | 2 | 488 | 99 % |
| 2500 | 2487 | 2356 | 131 | 80 | 66 % |
| 3000 | 2967 | 2436 | 531 | 0 | 7 % |
| 3500 | 3469 | 2436 | 1033 | 0 | 0 % |

Known gene groups kept (curated programs and hallmark sets of the earlier stages; 1680 coding panel genes in these
groups, 973 of them measurable):

| | N = 2000 | N = 2500 | N = 3000 |
|---|---|---|---|
| Measurable program and hallmark genes kept (of 973) | 766 (79 %) | 936 (96 %) | 973 (100 %) |
| The 634 target genes kept (633 are coding) | 509 (80 %) | 574 (91 %) | 613 (97 %) |
| Interferon (curated), measurable genes kept | 72 % | 92 % | 100 % |
| Complement / acute phase (curated) | 50 % | 90 % | 100 % |
| Hallmark hypoxia | 75 % | 99 % | 100 % |
| Hallmark TNFA signalling via NFKB | 65 % | 93 % | 100 % |
| Hallmark EMT | 58 % | 87 % | 100 % |

**Conclusion: 2000, 2500 and 3000 are all reasonable choices. The analysis proceeds with N = 3000 for now.**

| N | For | Against |
|---|---|---|
| 2000 | Nearly every gene of the set is measurable; the densest scores | 488 measurable genes (20 %) are not candidates, among them a quarter or more of the interferon, hypoxia and TNFA genes |
| 2500 | The value of the rule fixed before the run (largest N at which at least half of the last 250 genes entered are measurable: 2598, rounded down; it keeps 90 % of the measurable program genes from N = 2304 on). Balance of the two concerns | 80 measurable genes are left out |
| 3000 | All measurable genes are candidates | 531 genes of the set are not measurable; scores slightly sparser over the whole set |

Rationale for 3000 (user's decision, 2026-11-18; Claude agrees):

- The purpose of the filter is to define the candidates for the target list. More measurable candidates is the
  gain that matters, and 3000 keeps nearly all of them.
- The cost is small. The substate analysis embeds the target list (500 genes), not the 2967 filtered
  genes, so the zeros of the extra genes do not reach it. The 531 non-measurable genes cannot enter list
  V-null. They can enter lists V-abs and M.
- The rule fixed before the run counted the non-measurable genes as a cost. Given the point above that cost is
  low, so the rule was stricter than needed.
- Above 3000 nothing is gained: no measurable gene has an entry rank above 3000.

What the filter drops at N = 3000:

- Genes of other cell types, as intended: Myeloid border (curated) keeps 9 of 24 genes, hallmark Allograft
  rejection 41 %, Inflammatory response 50 %, EMT 56 % of their panel genes.
- Surface genes checked by hand: EPCAM, F11R, CD47, CDH1, CD44, ERBB3, ERBB2, EGFR, MUC1, ITGAV, CDH3, ITGB4,
  ITGA6 and MET are in the set. CD274, PROM1, FOLR1 and MSLN are out by the 3-of-5 rule: each is in the top
  3000 of one or two samples only (FOLR1 detected in 77 % of the LC and 10 % of the OC cells, PROM1 in 21 % of
  LC, MSLN in 11 % of OC, CD274 in at most 2.5 %) and in under 1 % of the cells of the other samples.

**N and the target list** (asked again on 2026-11-18, when the list size went to 500 and the coding
restriction was added). Tightening N only deletes genes from the ranking; the order of the remaining genes does
not change. So the effect on the list is exact:

| | N = 2000 | N = 2500 | N = 3000 (used) |
|---|---|---|---|
| Genes kept by the filter | 1950 | 2487 | 2967 |
| Primary list of 500: genes shared with the list at N = 3000 | 463 | 485 | 500 |
| List of 1000: genes shared | 889 | 961 | 1000 |

- The threshold hardly matters for the list of 500: 463 of its genes are already in the top 2000 by expression.
- The genes a stricter N would delete are low on average because only some cells express them, and they vary
  strongly where they are expressed. At N = 2000: FCGBP, POSTN, CXCL9, CP, SFRP4, SERPINE1, COL5A1, IFIT2,
  UBD, ASPM, HMMR, PLAU, TGFB2, PLAT, PLK4, IL18 among 37 genes. At N = 2500: 15 genes, among them SFRP4,
  HMMR, NES, LEF1, INHBA, IL18.
- Removing the 29 non-coding genes from the 5001 does not loosen the threshold: "top 3000" moves by about a
  dozen ranks.
- The user kept N = 3000.

Consequences for step 2:

- The list by variation above the null is selected among the measurable genes; the other lists among all 2967
  genes.
- The comparison with the null has to be made within sample (the pair types differ by sample, §10.3).

### 10.5 Step 1: gene filter (run 2026-11-18)

Script `code/3_ncd/shared/1_filter.py` (a few seconds; reads the per-gene table of step 0). Output
`output/3_ncd/shared/1_filter/`: `filtered_genes.npy` (the list, input of step 2; read by
`ncd_ratio_utils.load_filtered_genes`), `gene_filter.csv` (all 4972 genes with ranks and counts per sample),
`dropped_sample_specific.csv`, `kept_per_sample.csv`, `top_n_overlap.csv`, `groups_kept.csv`, `summary.txt`,
`filter_overview.png`.

Result: **2967 of the 4972 protein-coding genes are kept.**

| Genes | Number |
|---|---|
| Kept, in the top 3000 of all 5 samples | 2270 |
| Kept, in the top 3000 of 4 samples | 386 |
| Kept, in the top 3000 of 3 samples | 311 |
| Dropped, in the top 3000 of 2 samples | 325 |
| Dropped, in the top 3000 of 1 sample | 523 |
| Dropped, in the top 3000 of no sample | 1157 |

Of the kept genes 2436 are measurable (the data V-null needs) and 531 are not; no measurable gene is dropped.

The kept genes per sample:

| | BC | OC | CC | LC | Prostate |
|---|---|---|---|---|---|
| Genes of the sample's own top 3000 that are kept | 2762 | 2797 | 2772 | 2733 | 2763 |
| Detection rate, median over genes | 5.4 % | 7.6 % | 2.9 % | 20.4 % | 4.9 % |
| Detection rate, 10th to 90th percentile | 1.2 to 18 % | 1.8 to 26 % | 0.7 to 11 % | 3.8 to 55 % | 1.0 to 18 % |
| Cells with two or more transcripts, median over genes | 563 | 1160 | 578 | 1933 | 423 |
| Genes with fewer than 200 such cells in this sample | 747 | 416 | 712 | 355 | 979 |
| Cytoplasmic fraction, median over genes | 0.42 | 0.44 | 0.53 | 0.55 | 0.49 |
| Genes with a positive mean r on detected cells | 25 % | 20 % | 61 % | 65 % | 47 % |

- The samples agree well on what is expressed: any two per-sample top-3000 lists share 2582 to 2665 genes, and
  91 to 93 % of each sample's own top 3000 are kept.
- Direction: by the median over samples, 1274 kept genes are more cytoplasmic (mean r above 0) and 1693 more
  nuclear, so both directions are well represented among the candidates. The sign agrees in all five samples
  for only 1095 genes, because the overall balance differs by sample (BC and OC lean nuclear; CC and LC lean
  cytoplasmic; Prostate is balanced). This is the sample effect of §10.3 seen per gene; mean scores must be
  compared within sample (relevant for list M).
- The cytoplasmic fraction of a gene ranges from 0.10 to 0.17 up to 0.56 to 0.71 (1st and 99th percentile over
  genes, range over the samples),
  with a sharp upper edge in every sample. No gene is close to fully cytoplasmic, while some are close to fully
  nuclear. The likely reason is the measurement (not tested directly): the nucleus is a 2D outline, so
  cytoplasmic transcripts above and below the nucleus count as nuclear (§2, §10.8).

What is dropped:

- Genes of other cell types, as in §10.4 (Myeloid border 15 of 24 dropped; hallmark Allograft rejection,
  Inflammatory response, Kras signalling and EMT lose 44 to 62 % of their panel genes).
- Sample-specific genes. 848 dropped genes are in the top 3000 of one or two samples; 119 of them have a rank
  of 1000 or better there and 63 a rank of 500 or better (Prostate 19, CC 14, LC 11, BC 10, OC 9). These are
  lineage and tissue genes of the tumor: NKX3-1, TRPM8, FOLH1, HOXB13, KLK4 (prostate); GATA3, PDZK1,
  ANKRD30A (breast); NKX2-1 (lung); DSG3, SERPINB4, A2ML1 (squamous, CC); MUC16, SOX17, FOLR1 (ovary). The full
  list is `dropped_sample_specific.csv`.
- These genes are dropped by design: the analysis looks for substates shared by the samples, and a gene
  expressed in one or two tumors cannot support a shared substate. If they are wanted later (for example for a
  per-sample analysis), the rule can be relaxed; the table gives what is needed.
- Curated programs are nearly complete (Interferon 25 of 27, Complement 11 of 12, Stress response 16 of 17,
  Lysosome and Cholesterol synthesis complete); cell-cycle and growth hallmark sets are complete or nearly so
  (E2F targets 111 of 111, G2M checkpoint 114 of 116, MYC targets 79 of 79). 613 of the 634 target genes are
  kept.

### 10.6 Step 2: selection statistics and candidate lists (run 2026-11-18)

Script `code/3_ncd/pseudo_ratio/2_selection.py` (local, 4 min; 20 null draws per sample). Output
`output/3_ncd/pseudo_ratio/2_selection/`: `gene_stats.csv` (per sample and gene), `gene_summary.csv` (per
gene: medians, rank under the three rules, direction), `list_v_null.csv`, `list_v_abs.csv`, `list_m.csv` (first
1000 genes of each ranking), `list_overlap.csv`, `groups_in_lists.csv`, `summary.txt`,
`selection_overview.png`. Check: mean and variance of r per gene reproduce the table of step 0.

**Almost every gene with enough data varies more than counting, but by little.**

| | BC | OC | CC | LC | Prostate |
|---|---|---|---|---|---|
| Genes with at least 200 cells holding two or more transcripts | 2220 | 2551 | 2255 | 2612 | 1988 |
| Of these, above the null (z of at least 3) | 2110 | 2431 | 2243 | 2591 | 1951 |
| Excess (observed / null variance), median | 1.09 | 1.05 | 1.07 | 1.11 | 1.07 |
| Excess, 90th percentile | 1.15 | 1.09 | 1.12 | 1.27 | 1.11 |
| Excess on pairs with exactly two transcripts, median | 1.46 | 1.30 | 1.49 | 1.26 | 1.37 |

- 2350 genes are above the null in at least 3 of 5 samples (1492 in all five). The null does not thin the
  candidates; it only orders them.
- The excess is small: the variance of r is typically 5 to 11 % above counting. Only 19 genes have a median
  excess above 1.2 and 491 above 1.1. EEF1G stands alone at 2.1.
- On pairs with exactly two transcripts the variance is 26 to 49 % above the binomial expectation: the two
  transcripts of a gene in a cell sit in the same compartment more often than chance. Over all detected cells
  this is diluted by the single-transcript cells, which is why the overall excess is small.

**What each ranking follows.**

| Ranking | Spearman of the gene's rank with its detection rate | Reading |
|---|---|---|
| V-null | -0.64 | Favours highly expressed genes: they have more cells with several transcripts, where the excess shows |
| V-abs | -0.56 | Favours highly expressed and balanced genes (variance against detection rate: 0.42 to 0.77 by sample) |
| M | -0.03 | Independent of expression level |

The excess at exactly two transcripts runs the other way (Spearman with the detection rate -0.69 to -0.83):
at equal count, rarely detected genes are the more over-dispersed ones. Its correlation with the overall excess
is 0.22. So the V-null ranking is partly a ranking by expression level.

**The three lists.**

| Size | List | Top K needed | Cytoplasmic / nuclear | Median detection rate | Measurable genes |
|---|---|---|---|---|---|
| 250 | V-null | 337 | 166 / 84 | 14.9 % | 100 % |
| 250 | V-abs | 350 | 213 / 37 | 20.8 % | 100 % |
| 250 | M | 324 | 6 / 244 | 3.4 % | 60 % |
| 500 | V-null | 597 | 338 / 162 | 12.7 % | 100 % |
| 500 | V-abs | 622 | 413 / 87 | 14.8 % | 99 % |
| 500 | M | 632 | 88 / 412 | 4.3 % | 66 % |
| 1000 | V-null | 1066 | 641 / 359 | 10.2 % | 100 % |
| 1000 | V-abs | 1075 | 768 / 232 | 11.3 % | 98 % |
| 1000 | M | 1161 | 377 / 623 | 5.7 % | 76 % |

"Top K needed" is the within-sample K that gives the size. It is close to the size itself, so the samples
agree well on all three rankings.

Along the V-null ranking the median excess of the gene at the rank falls gradually (single genes, so the
values are noisy): 1.14 to 1.16 at ranks 50 and 100, 1.10 at 250, 500 and 750, 1.07 at 1000 and 1500, 1.04 at
2000. There is no clear elbow.

Genes shared (size 1000; size 500 in brackets):

| | V-null | V-abs | M | 634 target genes (613 filtered) |
|---|---|---|---|---|
| V-null | | 770 (370) | 368 (109) | 364 (197) |
| V-abs | | | 240 (65) | 387 (217) |
| M | | | | 210 (49) |

- V-null and V-abs are largely the same list (770 of 1000 and 370 of 500 shared). M is a different list.
- V-null, first genes: EEF1G, POSTN, NOTCH2NLA, NR4A1, YWHAZ, LDHA, H3F3B, VPS13A, ZC3HAV1L, NDRG1, SOST,
  EIF3C, TUBB, CXCL10, PABPC1L, CDH1, GRN, CSNK1A1, TRIM25, PKM. A mix of abundant cytoplasmic genes,
  nuclear-retained transcripts and known state genes (NR4A1, NDRG1, CXCL10).
- V-abs, first genes: EEF1G, H3F3B, YWHAZ, EIF3C, PKM, CSNK1A1, NDRG1, LDHA, RAC1, TUBB, NR4A1, HNRNPD, EIF4G1,
  ERRFI1, CDH1, HSPA8, EPCAM. Mostly abundant, balanced, cytoplasm-leaning genes.
- M, first genes: PABPC1L, LENG8, NOTCH2NLA, U2AF1, SOST, TOMM40, YJEFN3, CYTH2, KCNIP2, RSPH9. The top of M is
  the nuclear tail (412 of the first 500 genes are nuclear), because the nuclear tail is longer: the
  cytoplasmic fraction of a gene goes down to 0.1 but not above about 0.7 (§10.5). Many of these genes are
  rarely detected and have little excess over the null; a third of the first 500 are not measurable.
- Known programs (genes in the first 1000 of V-null / V-abs / M): Interferon 16 / 15 / 9 of 25, Stress response
  10 / 12 / 7 of 16, hallmark Hypoxia 36 / 38 / 16 of 75, E2F targets 57 / 56 / 29 of 111, TNFA signalling
  41 / 41 / 18 of 79. The variation lists hold about twice as many program genes as M.
- Surface genes: CDH1, EPCAM and CD47 are in the first 100 of both variation lists; ERBB3 in the first 250 of
  both; CD44 and F11R in the first 1000 of both, ITGB4 in the first 1000 of V-abs. MUC1, EGFR (V-null), ERBB2
  and ITGAV rank lower. In M only EPCAM and CDH1 are in the first 500.

Reviewed 2026-11-18: M as a reference only; list size 500 with 1000 as the nested check (§4.4); audit in §10.7.

### 10.7 Step 3: audit of V-null against V-abs (run 2026-11-18)

Script `code/3_ncd/pseudo_ratio/3_audit.py` (local, 4.5 min; procedure in §4.5). The audit is read at
the size of the primary list, 500; the numbers at 1000 are in `summary.txt` and `set_profile.csv`.
Settings: random seed 0; cell split with 100 cells with two or more transcripts required per half; reliability
on pairs with two or more transcripts, at least 200 per gene and sample, 5 null draws; 10 detection-rate bins.
Output `output/3_ncd/pseudo_ratio/3_audit/`:

| File | Content |
|---|---|
| `summary.txt`, `audit_overview.png` | The comparison in text and in one figure |
| `set_profile.csv` | One row per gene set (shared, only V-null, only V-abs, the lists, the references) |
| `overlap.csv`, `groups.csv` | Overlaps; programs, surface and secreted genes with hypergeometric p |
| `reproducibility.csv`, `stability.csv`, `expression_dependence.csv` | The robustness tables |
| `gene_audit.csv` | Per gene: set, annotation, reliability, found in both halves, kept under expression matching |
| `half_stats.csv` | Statistics of the cell split per sample, half and gene |
| `genes_shared.csv`, `genes_only_v_null.csv`, `genes_only_v_abs.csv` | The three gene sets, ranked |
| `target_genes.csv`, `target_genes.npy` | The V-abs ranking, first 1000 genes; `in_primary_list` marks the first 500 (§4.6) |
| `target_genes_union.csv`, `target_genes_union.npy` | Union of the V-abs and V-null first 500 (630 genes; column `set`: shared, only V-abs, only V-null), the second check of step 4 |

**The gene sets at 500.** 370 genes are shared; each list has 130 genes of its own. (At 1000: 770 shared, 230
each.)

| | Shared | Only V-null | Only V-abs | M (reference) |
|---|---|---|---|---|
| Genes | 370 | 130 | 130 | 500 |
| Cytoplasmic / nuclear lean | 304 / 66 | 34 / 96 | 109 / 21 | 88 / 412 |
| Median detection rate | 15.0 % | 7.1 % | 14.6 % | 4.3 % |
| Median cytoplasmic fraction | 0.54 | 0.40 | 0.52 | 0.31 |
| Median excess over the null | 1.118 | 1.105 | 1.091 | 1.067 |
| Above the null in all 5 samples | 86 % | 64 % | 76 % | 33 % |
| In the 634 target genes | 173 | 24 | 44 | 49 |
| Surface genes (of 133) | 29 | 4 | 8 | 14 |
| Secreted genes (of 63) | 16 | 4 | 7 | 15 |

- The genes only in V-abs are close to V-null: 126 of the 130 exceed the null in 3 samples, and their median
  rank in V-null is 661. The genes only in V-null are further from V-abs (median rank 989).
- Only V-null is a nuclear-leaning set. Its first genes are rarely detected, nuclear-retained transcripts
  (ZC3HAV1L, SOST, PABPC1L, KAT2A, OGT, KCNC3, LENG8). It also holds state genes: proliferation (E2F1, MYBL2,
  TOP2A, EZH2, SKP2, CHAF1A), inflammation and stress (CXCL2, LIF, PLAUR, GADD45A, IFIT1).
- Only V-abs is a cytoplasm-leaning, well-detected set. It holds surface and signalling genes (F11R, BCAM,
  ALCAM, DDR1, ITGA2, NECTIN2, TGFBR1, IL6ST, CTNNB1, SOX9, ESR1, AHR, TGFB2, PDGFA), next to abundant genes of
  general cell function (GANAB, NONO, HNRNPF, CANX, YWHAQ, KPNB1, PSMC5).

**Gene content of the whole lists at 500.** Mixed: V-abs is ahead on surface and secreted genes, V-null on
several programs.

| Group (genes among the filtered) | V-null | V-abs | M |
|---|---|---|---|
| Surface (133) | 33 (p = 0.011) | 37 (p = 0.0008) | 14 |
| Secreted (63) | 20 (p = 0.002) | 23 (p = 0.0001) | 15 |
| Hallmark apical junction (67) | 17 (p = 0.048) | 16 (p = 0.086) | 7 |
| Hallmark epithelial mesenchymal transition (56) | 22 (p = 0.00005) | 20 (p = 0.0005) | 8 |
| Hallmark hypoxia (75) | 23 (p = 0.002) | 23 (p = 0.002) | 8 |
| Hallmark TNFa signalling via NFkB (79) | 27 (p = 0.0001) | 23 (p = 0.004) | 7 |
| Hallmark E2F targets (111) | 33 (p = 0.0004) | 31 (p = 0.002) | 12 |
| Hallmark G2M checkpoint (114) | 34 (p = 0.0003) | 30 (p = 0.006) | 12 |
| Curated interferon (25) | 12 (p = 0.0003) | 9 (p = 0.016) | 2 |
| Curated lysosome (22) | 5 (p = 0.31) | 7 (p = 0.063) | 5 |

p: hypergeometric, against the 2967 filtered genes, not corrected for the number of groups.

**Robustness at 500.**

| | V-null | V-abs | M |
|---|---|---|---|
| Spearman of the statistic between samples (mean of 10 pairs) | 0.60 | 0.56 | 0.49 |
| Spearman of the statistic between cell halves (mean of 5 samples) | 0.92 | 0.96 | 0.96 |
| List found again in both cell halves (of 500) | 421 | 437 | 460 |
| Spearman of the statistic with the detection rate | 0.36 | 0.59 | -0.02 |
| List kept when expression is held fixed (of 500) | 363 | 275 | 399 |
| Median reliability of the per-cell score | 0.222 | 0.211 | 0.147 |

- Both lists are stable under a split of the cells. Of the genes of their own, each list finds about 70 %
  again in both halves.
- V-abs depends more on the expression level, and more so at 500 than at 1000: 275 of its 500 genes (55 %)
  stay when the statistic is ranked within detection-rate deciles, against 363 (73 %) for V-null. Of the 130
  genes only in V-abs, 33 % stay. After this matching the two lists share 312 genes.
- Reliability does not separate the lists. The correlation of the two half-scores is about 0.2 for every gene
  set, also for all filtered genes (0.202), against -0.01 under the null. The per-cell score carries a signal
  that is shared by nearly all genes. It is a cell-level lean to one compartment (what the archived model
  called the per-cell scale), and it largely follows cell geometry (§10.8). Step 4 has to show whether there
  is structure beyond it.

**The choice at size 500.** V-abs was chosen by the user on 2026-11-18 on the audit at
size 1000, where the genes only in V-abs were the more plausible set and V-abs was ahead on the surface,
junction and EMT groups. At size 500 the comparison is closer:

- For V-abs: more surface and secreted genes (37 and 23 against 33 and 20); its own genes are well detected
  and nearly all exceed the null; slightly more stable under a split of the cells.
- For V-null: more interferon, proliferation and TNFa genes; much less tied to the expression level (73 %
  against 55 % kept under matching); its own genes include known state genes.
- Against V-abs: part of its own genes are abundant genes of general cell function.
- Against V-null: its own genes are led by rarely detected, nuclear-retained transcripts.

The two lists share 370 of 500 genes.

**Decision (user, 2026-11-18): V-abs first 500 stays the primary list.** Step 4 has two checks: the V-abs
first 1000 (nested), and the union of the V-abs and V-null first 500. The union has 630 genes: the 370 shared,
the 130 only in V-abs and the 130 only in V-null (447 cytoplasm-leaning and 183 nucleus-leaning genes, median
detection rate 13.2 %, 241 of the 634 genes, 41 surface and 27 secreted genes). If the substates of the union match those of
the primary list, the choice between the two rules does not matter for the result.

The primary list (V-abs, first 500): 413 cytoplasm-leaning and 87 nucleus-leaning genes, median detection rate
14.8 %, 217 of the 634 target genes of the cytoplasmic analysis, 37 surface and 23 secreted genes, 84 % above
the null in all five samples. The larger list (first 1000): 768 / 232, median detection rate 11.3 %, 387 of
the 634, 55 surface and 31 secreted genes.

**The V-abs ranking in bands** (basis of the list size, §8):

| Rank band | Median variance of r | Median detection rate | In known programs | In the 634 genes | In the top 1000 of all 5 samples | Median reliability |
|---|---|---|---|---|---|---|
| 1 to 100 | 1.20 | 29 % | 57 % | 42 % | 77 % | 0.20 |
| 101 to 250 | 1.16 | 17 % | 61 % | 42 % | 59 % | 0.21 |
| 251 to 500 | 1.13 | 11 % | 46 % | 45 % | 30 % | 0.22 |
| 501 to 750 | 1.11 | 9.5 % | 48 % | 36 % | 14 % | 0.22 |
| 751 to 1000 | 1.10 | 8.1 % | 38 % | 32 % | 1 % | 0.22 |
| 1001 to 1250 | 1.09 | 7.7 % | 39 % | 30 % | 0 % | 0.22 |

The quality of the genes falls gradually with the rank and there is no break. The second 500 are less often
detected, the samples agree on them less (the last-but-one column falls toward rank 1000 partly by
construction, since the rank is the third-best sample), and they hold fewer program genes. The per-cell
reliability does not fall with the rank.

### 10.8 Audit of the compartment count matrices (run 2026-11-18)

All steps read the compartment matrices, not the raw data. Script
`code/3_ncd/shared/check_upstream.py` (local, 4 min; not a step of the analysis, it changes no
result). Output `output/3_ncd/shared/upstream_check/`: `summary.txt`, `upstream_overview.png`,
`rebuild_check.csv`, `qv_by_compartment.csv`, `qv_by_gene.csv`, `variant_summary.csv`, `variant_by_sample.csv`,
`variant_genes.csv`, `geometry.csv`, `geometry_by_gene.csv`.

**A. The matrices are built correctly.** The code of the two notebooks was read and the matrices were rebuilt
independently from `raw_data/transcripts.parquet` (nuclear = 10x flag `overlaps_nucleus` = 1, cytoplasmic = 0,
for the cell ids and genes of the matrices).

| | BC | OC | CC | LC | Prostate |
|---|---|---|---|---|---|
| Transcripts of the tumor cells (million) | 35.6 | 81.8 | 43.5 | 71.4 | 32.1 |
| Entries that differ from the stored nuclear matrix | 0 | 0 | 0 | 0 | 0 |
| Entries that differ from the stored cytoplasmic matrix | 0 | 0 | 0 | 0 | 0 |
| With Q20: entries of c + n that differ from the 10x count matrix | 0 | 0 | 0 | 0 | 0 |

Rows are the malignant cells of the current `adata.h5ad` in the same order, ids unique; columns are the panel
genes in the order of the AnnData. The last row also confirms that cells and counts are aligned in the AnnData.

**B. Three properties of the measurement** (not errors of the code):

| | BC | OC | CC | LC | Prostate |
|---|---|---|---|---|---|
| Tumor cells without a segmented nucleus | 4686 (4.6 %) | 4397 (2.7 %) | 8804 (4.0 %) | 1568 (3.5 %) | 7857 (8.2 %) |
| Of these, with any nuclear transcript | 0 | 0 | 0 | 0 | 0 |
| Cells with a nucleus but zero nuclear transcripts | 14 | 1 | 72 | 2 | 48 |
| Share of the transcripts in cells with zero nuclear transcripts | 2.3 % | 1.6 % | 2.0 % | 1.3 % | 4.9 % |
| Transcripts below Q20, nuclear | 12.2 % | 12.1 % | 11.7 % | 17.3 % | 10.6 % |
| Transcripts below Q20, cytoplasmic | 12.7 % | 13.1 % | 12.1 % | 17.5 % | 10.3 % |
| Correlation over cells: nuclear share of counts with nucleus share of the cell area | 0.84 | 0.81 | 0.85 | 0.89 | 0.81 |
| Variance of r of a target gene explained by the cell's area ratio (median over genes) | 7 % | 4 % | 6 % | 14 % | 7 % |

- Cells with zero nuclear transcripts: n = 0 for every gene, so every detected gene scores positive. Every
  cell without a segmented nucleus is such a cell. 137 further cells have a small nucleus (median 8 to 12 square
  micrometres by sample, against 35 to 56 over all tumor cells with a nucleus) with no transcript in it; they
  are low-count cells (median 35 to 126 transcripts against 173 to 1432).
- Q20: the share of low-quality transcripts is the same in the two compartments, so it does not shift the
  balance (cytoplasmic share of the transcripts changes by at most 0.3 points). It adds noise.
- Geometry: the cell-wide lean of the score follows the area ratio of nucleus and cell. For a single gene the
  area ratio explains 4 to 14 % of the variance of r. This is the cell-level signal seen in the reliability
  check of §10.7. The correlation is over the cells of the analysis with at least 50 transcripts; the variance
  explained is per gene of the primary list, over its detected cells.

**C. Effect on the gene selection.** The gene filter and the V-abs ranking were computed for four variants,
all on the protein-coding genes. The reference is all tumor cells with all transcripts.

| | All tumor cells | Cells without nuclear transcripts removed (the analysis) | Q20 | Both |
|---|---|---|---|---|
| Genes kept by the filter | 2965 | 2967 | 2961 | 2962 |
| Of these, in the filter of the reference | 2965 | 2964 | 2951 | 2951 |
| Primary list of 500: genes shared with the reference | 500 | 461 | 435 | 425 |
| List of 1000: genes shared | 1000 | 946 | 888 | 869 |
| Spearman of the V-abs rank with the reference | 1 | 0.985 | 0.968 | 0.952 |
| Cytoplasm-leaning genes in the list of 500 | 390 | 413 | 388 | 414 |

- Per gene the statistics hardly move: the Spearman correlation with the mean of r of the reference is 0.997
  or more in every sample and variant, with its variance 0.94 to 0.997. The lists change at their margin,
  where many genes have nearly the same variance.
- Removing the cells lowers the mean score of every gene slightly (median change -0.02 to -0.05) and matters
  most in Prostate, which has the most such cells.
- Q20 lowers the variance of r by 3 to 4 % (median).
- The script checks that its removal variant reproduces the gene filter and the target ranking of the analysis
  exactly.

**Decisions (user, 2026-11-18).** The cells with zero nuclear transcripts are removed; Q20 is not applied
(reasons in §8). Steps 0 to 3 were rerun. Afterwards the genes were restricted to protein-coding genes and the
primary list size set to 500, and steps 0 to 3 rerun again.

**What the reruns changed.**

| | Run 1: all tumor cells, all panel genes | Run 2: cells without nuclear transcripts removed | Run 3 (current): also protein-coding genes only |
|---|---|---|---|
| Cells | 623,838 | 596,389 | 596,389 |
| Genes in the universe | 5001 | 5001 | 4972 |
| Genes kept by the filter | 2965 | 2966 | 2967 |
| Measurable genes among the kept | 2457 | 2445 | 2436 |
| Genes above the null in 3 of 5 samples | 2387 | 2361 | 2350 |
| V-null and V-abs: genes shared at 1000 | 775 | 766 | 770 |
| V-abs first 500: genes in common with the run before | | 461 | 498 |
| V-abs first 1000: genes in common with the run before | | 947 | 997 |

- Run 2 against run 1: the filter keeps 2963 genes in common; the list moves toward cytoplasm-leaning genes,
  because the removed cells had pushed every gene's score upward.
- Run 3 against run 2: the filter loses its 15 non-coding genes (CRNDE, CYTOR, DLEU1, DLEU2, H19, NORAD, PCAT1,
  PRNCR1, PVT1, SNHG1, SNHG15, SNHG17, SOX2-OT, UCA1 and CBSL) and gains 16 coding genes at the margin. In the
  primary list H19 and NORAD leave and ENPP1 and INHBA enter. V-abs had kept nearly all non-coding RNAs out
  already: they are nuclear-retained and vary little.
- N = 3000 stands (§10.4). The audit of step 3 is now read at size 500, where it is closer than at 1000
  (§10.7).

### 10.9 Step 4: pooled embedding and clustering, review and decision (run 2026-11-19)

The 24 tasks ran on HGCC (20 to 43 min each, Louvain in all tasks) and were pulled to
`output/3_ncd/pseudo_ratio/4_embedding/` (4.8 GB). `4_review.py` (local, 2 min) wrote
`4_embedding/review/` (files in §5.3). Procedure in §5.1 to §5.3, criteria and rules in §5.4.

**Decision (user, 2026-11-19): `depth` correction, primary list V-abs 500.** Reasons at the end of this
section and in §8.

#### Files and recomputation

All 24 task folders are complete (`summary.txt` present; 8 files, 9 in the `data` runs). Every task has the
596,389 cells in the same order. Genes: 500, 1000, 630. No missing value in a PCA or cell table.

Audit of the numbers (2026-11-19), recomputed from the local count matrices with separate code:

| Check | Result |
|---|---|
| Cell ids, depth and nuclear share of every cell against `load_counts` | Equal |
| LC, V-abs 500: mean and SD of r, slope on depth, detection rate per gene, against `gene_scaling.csv` | Largest difference 2e-8 |
| Mean corrected score and mean r per gene of one cluster (interferon, 6344 cells), all samples recomputed, against `cluster_gene_means.csv.gz` | Largest difference 4e-5 (rounding of the file) |
| Null: detection rate per gene equals the data | Exact |
| Halves: detection of each half at most that of the data, of the two together at least | Holds |

#### Comparison at resolution 1.0

`review/comparison/comparison.csv`, figure `overview.png`:

| Measure | 500 zscore | 500 depth | 1000 zscore | 1000 depth | union zscore | union depth |
|---|---|---|---|---|---|---|
| Neighbours from the own sample over chance, data | 3.08 | 2.73 | 3.54 | 3.09 | 3.38 | 2.91 |
| The same, null | 1.75 | 1.10 | 2.03 | 1.12 | 1.93 | 1.13 |
| Cramér's V, cluster by sample | 0.190 | 0.159 | 0.325 | 0.174 | 0.303 | 0.171 |
| Largest abs. Spearman of PC1 to 10 with depth | 0.33 | 0.05 | 0.36 | 0.06 | 0.40 | 0.06 |
| Largest abs. Spearman with nuclear share (always PC1) | 0.84 | 0.85 | 0.86 | 0.87 | 0.85 | 0.86 |
| Variance between clusters, depth (eta²) | 0.18 | 0.17 | 0.25 | 0.18 | 0.28 | 0.18 |
| Variance between clusters, nuclear share (eta²) | 0.59 | 0.64 | 0.63 | 0.67 | 0.62 | 0.65 |
| Variance of the first 30 PCs, data | 0.095 | 0.093 | 0.058 | 0.056 | 0.082 | 0.079 |
| The same, null | 0.066 | 0.064 | 0.035 | 0.033 | 0.055 | 0.052 |
| Variance of PC1, data | 0.028 | 0.027 | 0.021 | 0.020 | 0.025 | 0.024 |
| The same, null | 0.004 | 0.002 | 0.002 | 0.001 | 0.004 | 0.002 |
| Leading PCs above the null | 8 | 8 | 11 | 10 | 9 | 9 |
| Clusters, data | 13 | 12 | 11 | 9 | 13 | 12 |
| Clusters, null | 5 | 6 | 5 | 6 | 8 | 6 |
| ARI half A with half B | 0.138 | 0.174 | 0.180 | 0.213 | 0.161 | 0.170 |
| ARI of a half with the data (mean) | 0.30 | 0.28 | 0.34 | 0.34 | 0.31 | 0.28 |
| ARI null with data | 0.015 | 0.002 | 0.018 | 0.003 | 0.036 | 0.020 |
| Same-cluster tissue neighbours over chance, data | 1.20 | 1.17 | 1.21 | 1.17 | 1.22 | 1.20 |
| The same, null | 1.12 | 1.03 | 1.14 | 1.04 | 1.14 | 1.06 |

ARI between the clusterings of the six data runs: 0.27 to 0.43 (`list_agreement.csv`).

#### Sample effect per sample

`review/sample_effect/`: `sample_umap_data.png`, `sample_umap_null.png`, `sample_clusters.png`,
`sample_effect.csv`.

| Neighbours from the own sample over chance | BC | CC | LC | OC | Prostate |
|---|---|---|---|---|---|
| V-abs 500, zscore, data | 2.06 | 1.43 | 7.87 | 1.31 | 2.70 |
| V-abs 500, depth, data | 1.80 | 1.26 | 6.87 | 1.25 | 2.46 |
| V-abs 1000, zscore, data | 2.41 | 1.56 | 9.13 | 1.49 | 3.10 |
| V-abs 1000, depth, data | 2.05 | 1.35 | 7.87 | 1.40 | 2.77 |
| Union 630, zscore, data | 2.27 | 1.58 | 8.72 | 1.40 | 2.93 |
| Union 630, depth, data | 1.90 | 1.32 | 7.45 | 1.32 | 2.58 |
| V-abs 500, zscore, null | 1.37 | 1.26 | 3.22 | 1.03 | 1.88 |
| V-abs 500, depth, null | 1.05 | 1.07 | 0.95 | 0.85 | 1.56 |

- `depth` lowers the ratio for every sample and every list. In the null UMAPs `zscore` leaves visible
  patches of LC, BC and Prostate; under `depth` the samples overlap completely.
- The sample effect that remains is LC. In every combination the LC cells fill both ends of the main axis
  (the two tails of the UMAP); the other four samples overlap well. Share of the LC cells in clusters where
  LC is over-represented more than 3 times: 40 % (500 zscore), 16 % (500 depth), 36 % (1000 zscore), 28 % (1000 depth), 34 % (union zscore), 0 % (union depth). The correction is per gene, so it does not equalise the
  spread of the cell-wide lean between samples, and LC has the widest.
- Cells whose graph neighbours are all from their own sample: below 1 % except LC
  (3 to 10 %).
- One cluster is specific to CC in every combination (EMP1, HOPX, MXD1, DUSP5, TMPRSS2, CDKN1A; 14,000 to
  20,000 cells; only CC reaches half of its expected share, in the union `depth` run one more sample).

#### Biology of the clusters

`review/biology/`: `biology.csv`, `substates.csv`, `cluster_markers_specific.csv`,
`biology_by_resolution.csv`, `biology_substates.png`, `biology_markers_<list>_<correction>.png`. Resolution 1.0:

| Measure | 500 zscore | 500 depth | 1000 zscore | 1000 depth | union zscore | union depth |
|---|---|---|---|---|---|---|
| Clusters | 13 | 12 | 11 | 9 | 13 | 12 |
| Lean bands | 4 | 5 | 5 | 5 | 4 | 5 |
| Cells in lean bands | 59 % | 90 % | 67 % | 93 % | 52 % | 65 % |
| Class-marked substates | 6 | 6 | 6 | 4 | 8 | 7 |
| Cells in them | 5.9 % | 7.4 % | 33.3 % | 7.1 % | 46.7 % | 35.3 % |
| Solid substates | 1 | 1 | 1 | 1 | 1 | 1 |
| Unmarked clusters | 3 | 1 | 0 | 0 | 1 | 0 |
| Class-marked clusters of the null | 0 | 1 | 2 | 1 | 4 | 1 |
| Null clusters with any class (incl. union parts) | 0 | 1 | 2 | 1 | 7 | 3 |

Class-marked substates by resolution (0.5, 0.8, 1.0, 1.2, 1.5): 500 depth 1, 5, 6, 6, 8; 1000 depth 1, 3, 4, 9, 12; union depth 1, 5, 7, 9, 11.

What the clusters are (the same in all lists unless said):

- **Lean bands.** The large clusters shift all genes together. Under `depth` they hold
  90 % (500) and 93 % (1000) of the cells.
- **EMT / matrix** (COL5A1, POSTN, SERPINE1, INHBA, MMP14, PLAU; 13,000 to 16,000 cells). The only solid
  substate, and solid in all six combinations: Jaccard 0.31 to 0.34 with both halves, 0.02 to 0.04 with the
  null, all five samples, tissue neighbours 2.9 to 3.3 times chance.
- **Interferon** (IFIT3, CXCL10, GBP1, MX1; 5,000 to 6,000 cells). Its own cluster only with the 500 list;
  tissue neighbours 6.9 to 8.0 times chance; Jaccard with the halves 0.22 (`depth`), below the 0.3 line. In
  the 1000 and union lists the interferon genes join the CC cluster.
- **G2/M** (CCNB1, BIRC5, TPX2; 5,000 cells with `depth`). Its own cluster only with the 500 list at
  resolution 1.0 (in the others from 1.2 on); weakly repeatable (Jaccard 0.02 and 0.20).
- **Mirror clusters.** Each of the three programs has a second, smaller cluster in which the same genes are
  shifted to the nucleus (500 `depth`: clusters 7, 11, 10; 3,600 to 9,100 cells). In both clusters of a pair
  the program genes are detected 3 to 5 times more often than in all cells; among the detecting cells the
  score is 0.7 to 0.9 higher in one and 0.9 to 1.0 lower in the other. So a pair is the cells that express
  the program, split by where its transcripts are. The mirrors are less repeatable (Jaccard 0.08 to 0.16).
- **CC cluster** (EMP1, HOPX; above). No class with the 500 list; "IL2 STAT5" or "interferon" with the others.
- **Only with the 1000 list:** under `zscore` a surface and adhesion cluster (ITGB4, LAMA3, ITGA3, ITGB6,
  CDH3; 4,500 cells, class "surface genes", Jaccard 0.17) and a myeloid-like cluster (ITGB2, FCGR2A, MSR1;
  646 cells, likely transcripts of neighbouring macrophages). Under `depth` at resolutions 1.2 and 1.5 it
  adds hypoxia, TNFa and lysosome classes that the 500 list shows only in part (TNFa at 1.5).
- **Only with the union:** large clusters marked by the V-null part of the list (LENG8, PABPC1L, SOST,
  NOTCH2NLA; 36 % of the cells with `depth`, 62 % with `zscore`). The null reproduces clusters with this marking, so they are not evidence
  of a substate.
- **Expression or localisation.** In the class-marked substates 90 to 100 % of the cytoplasm-side markers
  shift among the detecting cells (median per combination), and 23 to 68 % also differ in detection. The
  substates are cells that express a program and hold its transcripts on one side.
- **Surface-marker class** (the advisor's example): its own cluster at resolution 1.0 only with the 1000
  list under `zscore`, and not repeatable there. In the 500 list ITGB6, LAMA3 and LAMB3 are markers of the
  EMT cluster.

#### What holds for every list and correction

- One axis dominates. PC1 has 2.0 to 2.8 % of the variance, every later PC 0.2 to 0.3 %. PC1 is the
  cell-wide lean to one compartment (Spearman 0.84 to 0.87 with the cell's nuclear share of transcripts;
  0.68 with the nucleus share of the cell area in the 500 `depth` run). Nuclear share explains 59 to 67 % of
  its variance between clusters. The markers of the bands are the abundant genes (EEF1G, H3F3B, YWHAZ, LDHA)
  on the cytoplasmic side and SFRP4, IL18, INHBA on the nuclear side.
- The null has no such axis (PC1 0.1 to 0.4 %). By construction: the null reassigns the transcripts of a
  pair with the gene's fraction, so it holds no cell-level lean. It shows that the axis is not a counting
  effect; it cannot tell biology from segmentation geometry (§10.8).
- Structure beyond the null is modest: 8 to 11 leading PCs above the null; the clusters of the null do not
  match the data.
- Repeatability on independent transcript halves is low (ARI 0.14 to 0.21 at resolution 1.0, about 0.3 of a
  half with the data). The borders of the bands are not stable.
- Spatial pattern: tissue neighbours share the cluster 1.17 to 1.22 times chance, against 1.04 to 1.14 for
  the null; per cluster 3 to 8 times for the EMT, interferon and CC clusters.
- The sample effect is reduced, not removed (LC, above).

#### Decision and its reasons

The correction paragraph is the reading of step 4; the correction itself is open again (§10.11).

**Correction: `depth`.** On every list it has the weaker sample effect, for every sample; no PC follows
depth (0.05 to 0.06 against 0.33 to 0.40); the two halves agree more at resolution 1.0. The null shows why: under
`zscore` the null embedding itself separates the samples (1.75 to 2.03 times chance) and follows depth, so
part of the `zscore` structure is a counting effect of depth; under `depth` the null is close to chance (1.10
to 1.13) and unrelated to the data clusters (ARI 0.002 to 0.020). The UMAPs by sample show the same. Limit:
at resolution 0.5 the halves agree more under `zscore` for the 500 list (0.36 against 0.22) and the union
(0.30 against 0.27); these coarse clusters are bands along depth and nuclear share.

**List: V-abs 500.**

- On the quantitative measures the lists differ little. V-abs 1000 is somewhat more repeatable (0.213
  against 0.174) and stands further above its null in relative terms (variance of 30 PCs 1.68 times the null,
  against 1.44), but has a stronger sample effect (3.09 against 2.73) and fewer clusters (9, the smallest
  777 cells). The union is ahead of the 500 list only on the spatial ratio (1.20 against 1.17). The tie rule
  of §5.4 applies.
- On the biology the 500 list is the clearest: EMT, interferon and G2/M as separate clusters at the
  reference resolution, one class-marked cluster in the null, the weakest sample effect.
- V-abs 1000 adds no solid substate, merges interferon into the CC cluster at resolution 1.0 and needs
  resolution 1.2 or more for further classes. It stays the alternative if broader classes (hypoxia, TNFa) are
  wanted for the stress analysis of step 6; its results are kept.
- The union adds clusters that the null also shows.

Recommended by Claude on the first review and again after parts 2 and 3; decided by the user on 2026-11-19.
The list is recorded in `ncd_ratio_utils.CHOSEN_LIST`. The correction was reopened by the user on 2026-11-20:
both corrections were annotated in step 5 and the decision follows its comparison (§10.11).

#### Open points for step 5

As they stood after step 4; taken up in §10.11.

- The resolution is not chosen. Class-marked substates of V-abs 500 with `depth`: 1, 5, 6, 6, 8 at the five
  resolutions.
- Dominant axis: 90 % of the cells are in lean bands. Biology or segmentation geometry is open.
- Mirror clusters: a state (for example induction against steady state) or the counting noise of a few
  transcripts.
- Only the EMT substate passes the repeatability line fixed beforehand; interferon is just below it.
- LC fills the tails of the main axis; the CC cluster has no class with the 500 list.
- A surface-marker substate is not found as its own cluster with V-abs 500 and `depth`.

### 10.10 Depth, the score and the correction: interpretation (question of 2026-11-19)

Asked by the user before step 5, recorded here in case the interpretability of the score or of the sample
correction is revisited. The questions: the correction regresses out cell depth, is that biologically
interpretable, given that a ratio should already remove depth? Why does it reduce the sample effect? And what
would a later model that predicts NCD give as output? Numbers from the step 4 files of the 500 list
(`4_embedding/primary/depth/data` and `null`: `gene_scaling.csv`, `cells.csv.gz`) and from the review.

| Per sample (V-abs 500) | BC | CC | LC | OC | Prostate |
|---|---|---|---|---|---|
| Median transcripts per cell (depth) | 310 | 172 | 1426 | 438 | 290 |
| Median detected genes of the list per cell | 83 | 54 | 238 | 111 | 77 |
| Spearman over cells: depth with detected genes of the list | 0.98 | 0.97 | 0.99 | 0.98 | 0.99 |
| Spearman over genes: depth slope of the score with the gene's mean score, data | 0.99 | 0.97 | 0.99 | 0.84 | 0.99 |
| The same, null | 1.00 | 0.99 | 1.00 | 0.99 | 1.00 |
| Neighbours from the own sample over chance, `zscore`, null | 1.37 | 1.26 | 3.22 | 1.03 | 1.88 |
| The same, `depth`, null | 1.05 | 1.07 | 0.95 | 0.85 | 1.56 |

**1. Does the score already remove depth? No.** Two reasons, both from the form r = log2((c + 1) / (n + 1)):

- An empty pair scores 0. A deeper cell detects more genes, so more of its scores differ from 0 (first
  correlation of the table, 0.97 to 0.99).
- The pseudocount ties the size of r to the counts. A gene with a 2:1 balance scores 0.58 with 2 and 1
  transcripts and 0.93 with 20 and 10; r reaches the true log ratio (1.00) only as the counts grow.

So in a deeper cell every gene is pushed further in the gene's usual direction. The data show it: across the
genes, the slope of the score on depth follows the gene's mean score (0.84 to 0.99 per sample; the slope has
the sign of the mean score for 90 % of the gene and sample pairs). The null, which holds counting and no
biology, shows the same more cleanly (0.99 to 1.00; 97 %). Depth explains little of one gene's
score (median 0.1 % of its variance, 90th percentile 1.3 %), but the effect has the same form in all
genes and adds up to an axis: the largest correlation of a PC with depth is 0.33 under `zscore` and
0.05 under `depth` (0.05 to 0.06 over the three lists).

**2. Is the correction biologically interpretable?** It is a correction for sensitivity, of the kind of a
regression on library size: it removes the part of the score that says how many transcripts of the cell were
counted. The corrected value of a gene in a cell reads: the score relative to the cells of the same sample
with the same depth, in SD units. Limits:

- Depth also carries biology (cell size, transcriptional activity). A real shift between the compartments
  that goes with depth is removed with it.
- The correction is linear in log depth and acts on the mean of the score, including the empty pairs. After
  it an empty pair is no longer 0, and the corrected value is not a ratio.
- It does not touch the cell-wide lean to one compartment: PC1 follows the nuclear share of the cell's
  transcripts as before (0.85 under `depth`, 0.84 under `zscore`).

**3. Why does it reduce the sample effect?** Measured: under `zscore` the embedding of the null separates the
samples (1.75 times chance, mean over the samples) and under `depth` it does not (1.10); the last two
rows of the table give it per sample. So part of the sample effect is a counting effect of depth. Reading of
the mechanism, not tested directly: the z-score per sample centres every gene but leaves the depth axis
inside each sample; the samples differ strongly in depth (median 172 transcripts per cell in CC, 1426 in
LC), so the form of that axis differs by sample and cells find their neighbours in their own sample along it.
The sample effect of the data that remains under `depth` (LC, §10.9) is not explained by this; its likely
source is the spread of the cell-wide lean, which differs between samples (also a reading, §10.9).

**4. What would a prediction model give as output? Open; not decided.** The corrected score is a tool to
find substates. As a prediction target it has three problems: it is relative to the sample (it needs the
sample's mean, SD and depth slope per gene, which a new snRNA-seq sample does not have), it is no longer a
ratio, and it still mixes localisation with detection. Options, per target gene and cell:

| Output | For | Against |
|---|---|---|
| Cytoplasmic fraction of the gene, fitted with a binomial likelihood on (c, n); its log-odds is r without the pseudocount | The likelihood handles depth and sparsity, no pseudocount and no depth regression; defined for a new sample | A cell without a transcript of the gene contributes nothing; the cell-wide lean has to be modelled or left in the target |
| Uncorrected r, with depth as an input of the model | Closest to the present analysis | The target is mostly 0 and depends on depth by construction |
| Corrected score (the z values of step 4) | Matches the substates exactly | The three problems above |
| Substate label | Simple, interpretable | Only one substate (EMT) repeats on independent transcripts so far |

Claude's present preference is the first, with the substates of step 5 used to interpret and evaluate; this
is a preference, not a decision. A binomial likelihood for the output is not the residual model the advisor
rejected: nothing per cell (shift or scale) is removed from the target. The choice belongs to the user and
the advisor and to the model design (`plans/aivc_model/AIVC Model Design Tracker.md`).

**5. If this is revisited, what would test it** (possibilities, none planned):

- Mechanism of point 3: repeat the `zscore` embedding after thinning every cell to the same depth; the
  sample separation of the null should then disappear without a regression.
- A score without the pseudocount (the log-odds of the cytoplasmic fraction) on the cells that detect the
  gene, to see how much of the depth slope is the pseudocount and how much the empty pairs. The raw-ratio
  analysis (`plans/ncd_raw_ratio_exploration.md`, §3) is a version of this: its score has no pseudocount, and
  for pairs with both counts it does not depend on depth.
- The depth regression fitted among the detecting cells only, to separate "detected or not" from "how far".
- The correction on the nuclear share instead of, or in addition to, depth: this would remove the cell-wide
  lean, which the advisor asked to keep (§1), so it is a sensitivity analysis only.

### 10.11 Step 5: resolution, annotation and comparison of the two corrections (run 2026-11-20)

`5_annotation.py`, local, 2.5 min; V-abs 500, 596,389 cells, both corrections with the same procedure (§5.6).
Files in `5_annotation/`. The recomputed cluster means equal those of step 4 (largest difference 5e-5). The
correction is **not decided**; this section gives the evidence.

#### Initial runs

Resolution 0.8 for both corrections (suggested by the sweep rule), automatic labels: 8 clusters under `zscore`
and 9 under `depth`. The output files of an initial run are replaced by the refined run; the printed tables
are kept in `code/3_ncd/pseudo_ratio/logs/`: `5_annotation_initial.log` (resolution 0.8, the first
annotation rule, which is replaced, see the Log) and `5_annotation_enrichment_initial.log` (resolution 1.2,
automatic labels of the present rule of §5.6 for the clusters not yet reviewed).

#### Resolution

| Resolution | Clusters, `zscore` | Class-marked | Distinct classes | Solid | ARI of the halves | Clusters, `depth` | Class-marked | Distinct classes | Solid | ARI of the halves |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.5 | 5 | 1 | 1 | 0 | 0.355 | 5 | 1 | 1 | 0 | 0.224 |
| 0.8 | 8 | 3 | 2 | 1 | 0.189 | 9 | 5 | 4 | 1 | 0.200 |
| 1.0 | 13 | 6 | 3 | 1 | 0.138 | 12 | 6 | 3 | 1 | 0.174 |
| 1.2 | 14 | 6 | 4 | 0 | 0.137 | 14 | 6 | 3 | 1 | 0.157 |
| 1.5 | 17 | 6 | 3 | 1 | 0.139 | 16 | 8 | 7 | 1 | 0.147 |

Only the EMT cluster is solid, at every resolution where one is (under `zscore` at 1.2 it misses the line
with a Jaccard of 0.30 at the same resolution; as a label it passes with 0.32). The rule therefore does not
separate the resolutions, and the audit set 1.2 for both corrections by content (reasons in §8).

#### Labels after the audit (resolution 1.2, 14 clusters, 12 labels for each correction)

| Label | Markers | Cells, `zscore` | Repeat | Space | Cells, `depth` | Repeat | Space | Samples (`zscore`, `depth`) |
|---|---|---|---|---|---|---|---|---|
| EMT / matrix | COL5A1, POSTN, SERPINE1, INHBA, MMP14, PLAU to the cytoplasm | 2.7 % | 0.32 | 3.1 | 3.0 % | 0.32 | 3.0 | 5, 5 |
| EMT / matrix, nuclear | The same genes to the nucleus | 1.7 % | 0.20 | 1.9 | 2.0 % | 0.22 | 1.8 | 4, 4 |
| Interferon | IFIT3, CXCL10, GBP1, MX1, IFIT2, STAT1 to the cytoplasm | 1.0 % | 0.19 | 6.7 | 1.3 % | 0.23 | 5.6 | 4, 5 |
| Interferon, nuclear | The same genes to the nucleus | 0.7 % | 0.04 | 3.9 | 0.9 % | 0.16 | 2.9 | 4, 4 |
| G2/M | CCNB1, NEK2, BIRC5, KNSTRN, TPX2, KPNA2 to the cytoplasm | 0.9 % | 0.16 | 1.8 | 1.5 % | 0.21 | 1.7 | 5, 5 |
| G2/M, nuclear | The same genes to the nucleus | 0.8 % | 0.15 | 1.6 | 1.1 % | 0.17 | 1.4 | 4, 4 |
| Differentiation / stress (EMP1, HOPX) | EMP1, HOPX, MXD1, DUSP5, TMPRSS2, CDKN1A to the cytoplasm | 2.8 % | 0.29 | 4.1 | 2.8 % | 0.28 | 4.1 | 1, 1 |
| Secreted genes relatively nuclear (expression-level) | Cytoplasm-leaning cells. POSTN, COL5A1, SFRP4, INHBA, CXCL10 to the nucleus (secreted genes); EEF1G, H3F3B, YWHAZ, HNRNPD, PKM to the cytoplasm (RNA metabolism) | 24.9 % | 0.48 | 1.1 | 42.6 % | 0.54 | 1.1 | 5, 5 |
| Secreted genes relatively cytoplasmic (expression-level) | Nucleus-leaning cells. The mirror: IL18, INHBA, SFRP4, POSTN to the cytoplasm; EEF1G, H3F3B, YWHAZ, HNRNPD to the nucleus | 12.8 % | 0.63 | 1.3 | 16.3 % | 0.62 | 1.4 | 4, 5 |
| Unmarked, nucleus-leaning (expression-level) | Weakly nucleus-leaning cells. No class in either direction; EEF1G, PKM, LDHA, H3F3B to the nucleus | 19.2 % | 0.44 | 1.1 | 18.1 % | 0.29 | 1.1 | 4, 4 |
| Low depth (`zscore` only) | Nuclear-retained genes "to the cytoplasm", abundant cytoplasmic genes "to the nucleus"; 80 % of the markers differ in detection | 16.6 % | 0.28 | 1.2 | | | | 5 |
| Housekeeping mRNAs cytoplasmic (`zscore` only) | EEF1G, LDHA, YWHAZ, APP, TUBB to the cytoplasm, nuclear-retained genes to the nucleus | 15.8 % | 0.21 | 1.1 | | | | 4 |
| ER / membrane mRNAs cytoplasmic (`depth` only) | CANX, LAPTM4B, LAMP1, EPCAM, APP, RPN1, PDIA4 to the cytoplasm, nuclear-retained genes to the nucleus | | | | 9.1 % | 0.28 | 1.2 | 5 |
| LC-specific (high depth) (`depth` only) | Strong nuclear lean; 86 % of its cells from LC, median depth 1,687 | | | | 1.2 % | 0.09 | 1.3 | 1 |

Repeat = smaller of the best Jaccard overlaps with a cluster of half A and of half B (line fixed in step 4:
0.3). Space = same-label share among the 10 nearest tumor cells over chance. Samples = samples with at least
half their expected share. "Relatively" = against the other genes of the same cells, whose scores are shifted
as a whole.

Correlation of the enrichment with the detection rate of the genes (`expression_rho`, per label):

| Labels | `zscore` | `depth` |
|---|---|---|
| Programs (EMT, interferon, G2/M) | 0.14 to 0.20 | 0.35 to 0.45 |
| Nuclear mirrors of the programs | -0.41 to -0.52 | -0.19 to -0.30 |
| Differentiation / stress (EMP1, HOPX) | 0.16 | 0.26 |
| Secreted genes relatively nuclear | 0.97 | 0.97 |
| Secreted genes relatively cytoplasmic | -0.97 | -0.98 |
| Unmarked, nucleus-leaning | -0.71 | -0.75 |
| Low depth; Housekeeping mRNAs cytoplasmic (`zscore` only) | -0.52; 0.51 | |
| ER / membrane mRNAs cytoplasmic; LC-specific (`depth` only) | | 0.07; -0.74 |

What the labels are:

- **Six program labels are the same under both corrections.** 74 to 89 % of the cells of a program label under
  `zscore` have the same label under `depth`; the EMP1/HOPX label 80 %. The choice of the correction changes
  the bulk of the cells, not the programs. ARI of the two label sets: 0.35.
- **EMT / matrix** is the only solid label, under both. Its cells are the closest to the tumor boundary (median
  15 um to the nearest non-tumor cell, 24 um for all cells) and to fibroblasts (19 um against 37 um); half of
  them are from CC. Reading note: leakage is not considered (§3), and transcripts of neighbouring fibroblasts
  assigned to a boundary tumor cell would give the same picture.
- **Nuclear mirrors.** Each program has a cluster in which its genes are shifted to the nucleus. The class
  scores are mirror images (EMT +1.9 and -1.5 SD, interferon +2.9 and -2.4, G2/M +1.2 and -1.1 under `depth`).
  The mirrors have a higher nuclear share of all transcripts (0.54 to 0.58 against 0.41 to 0.45 for the
  programs). State (for example induction) or counting noise is still open.
- **Differentiation / stress (EMP1, HOPX)** has no class at resolution 1.2 (hypoxia at 1.5 under `depth`:
  CDKN1A, ANXA2, NDRG1, SLC2A1). 74 to 75 % of its cells are from CC, where they line the gland lumina; it is
  the label furthest from the boundary (50 um) and the most cytoplasmic (nuclear share 0.34 to 0.36). A
  one-sample label by the rule of step 4.
- **Labels that follow expression level.** The clusters formed by the cell-wide lean (57 % of the cells under
  `zscore`, 77 % under `depth`, and the LC-specific label) do have enriched genes, and every cluster with a
  class has the same one: secreted genes, shifted against the lean, with RNA-metabolism and Myc-target genes
  shifted with it. The contrast is frequently detected against rarely detected genes (correlation 0.97 in
  absolute value in the two secreted-gene labels; figure `annotation/expression_follow.png`), and it flips
  sign with the lean. These labels describe the lean of the cell through the genes that can follow it, not a
  secretory or a biosynthetic state. Whether the lean itself is biology or geometry stays open (§10.9). The
  median nuclear share of the transcripts is 0.34 to 0.39 in the relatively-nuclear label and 0.68 to 0.69 in
  the relatively-cytoplasmic one (0.51 for all cells).
- **Other labels of the bulk.** Under `depth` the ER / membrane label (9 %); under `zscore` the low-depth
  label (17 %) and the housekeeping label (16 %). The low-depth label is a depth effect by its content (median depth 167 and 220 transcripts in its two clusters, 287 for all cells): with
  few transcripts every score moves towards 0, so nuclear genes look shifted to the cytoplasm and cytoplasmic
  genes to the nucleus. The housekeeping and the ER / membrane label are the opposite pattern (every gene
  further on its own side). The ER / membrane label is at median depth (269) and all its markers are
  localisation markers, none an expression marker; its markers are weak (mean specific shift 0.07 against 0.39
  to 0.46 for the programs) and the name-based surface class does not score in it (-0.13). Tentative.
- **Surface-marker expectation (§5.5).** No cluster is marked by the surface class under either correction. The
  surface class scores highest in the label of the cytoplasm-leaning cells and the EMP1/HOPX label (0.5 to
  0.8 SD). The label at the tumor boundary is EMT / matrix (secreted class +1.8 to +1.9 SD), not a
  surface-marker label.
- **Cytoplasmic substates** (side result): ARI 0.013 (`zscore`) and 0.016 (`depth`), AMI 0.043 and 0.048. The
  NCD labels are not the cytoplasmic substates again.

#### Comparison of the two corrections

| Measure | `zscore` | `depth` |
|---|---|---|
| Class-marked labels | 6 | 6 |
| Cells in class-marked labels | 7.9 % | 9.8 % |
| Solid labels | 1 (EMT) | 1 (EMT) |
| Repeat of the class-marked labels, median | 0.18 | 0.22 |
| Weakest class-marked label (interferon, nuclear), repeat | 0.04 | 0.16 |
| Labels the null also shows (Jaccard 0.1 or more) | 5 | 3 (the three labels of the lean) |
| Labels that follow expression level | 3 | 4 (with the LC-specific label) |
| Cells in labels that follow expression level | 56.9 % | 78.2 % |
| Cells in unmarked labels that do not follow expression level | 35.2 % | 12.0 % |
| of which a depth artefact by content | 16.6 % (low depth) | 0 |
| Spatial ratio of the class-marked labels, median | 2.5 | 2.4 |
| Marker strength of the class-marked labels (mean specific shift of the 30 cytoplasm-side markers), median | 0.24 | 0.23 |
| Silhouette of the class-marked labels, median | -0.01 | 0.03 |
| Graph neighbours with the own label over chance, all cells | 4.1 | 2.9 |
| Graph neighbours with the own label over chance, class-marked labels, median | 52 | 37 |
| The same as a plain share of the neighbours, class-marked labels (range; median) | 0.46 to 0.67; 0.52 | 0.47 to 0.67; 0.52 |
| Share of the variance of depth between labels | 0.135 | 0.091 |
| Share of the variance of the nuclear share between labels | 0.56 | 0.54 |
| Cramér's V of label and sample | 0.18 | 0.20 (0.11 without the cells of the LC-specific label) |
| Neighbours from the own sample over chance (step 4) | 3.08 | 2.73 |

Reading:

- **Distinctness.** Neither embedding has separated clusters: the silhouettes are near 0 under both, and the
  UMAPs show one cloud. Among the program labels `depth` is slightly ahead (silhouette, repeatability, sizes).
  The graph measure over chance is higher under `zscore`, but it divides by the size of the label and the
  program labels are smaller there; as a plain share, a cell of a program label has the same proportion of
  graph neighbours with its own label under both corrections (0.46 to 0.67).
- **Biological meaning.** The programs are the same. `depth` has more cells in them (9.8 % against 7.9 %; G2/M
  9,183 against 5,386 cells), a nuclear interferon label that repeats better (0.16 against 0.04, both below
  the line of 0.3), and no label that is a depth artefact.
  `zscore` has a sixth of the cells (16.6 %) in a label that is a depth effect, and a further sixth (15.8 %)
  in the housekeeping label, which has no class and the opposite marker pattern.
- **Against `depth`:** one label is LC only (1.2 % of the cells), and more of the cells sit in labels that
  follow expression level (78 % against 57 %). The association of label and sample is 0.20 (0.18 under
  `zscore`); without the cells of the LC label it is 0.11, and the sample effect of the embedding itself is
  weaker (2.73 against 3.08). Among the six program labels the association is 0.08 under both, and 0.14 under
  both when the CC-dominated EMP1/HOPX label is counted with them.
- **Recommendation (Claude):** `depth`, by a moderate margin; the substates of interest hardly depend on the
  choice. The decision is the user's.

Limits: the cut of the expression flag (0.6) was set after the values were seen; one resolution was audited per correction; the labels of clusters without a class rest on their
markers and covariates, read by Claude; repeatability is measured on halves of the transcripts and understates
it; the thresholds are those fixed in step 4.

### 10.12 Step 6: link of the labels to tumor stress under both corrections (run 2026-11-21)

`6_stress.py`, local, 17 min; procedure §5.7; files in `6_stress/`. All 596,389 cells have a row in the stress
table. 5,666 spatial blocks, 100 resamples. Analysed cells: 497,269 under `zscore` (without "Low depth"),
596,389 under `depth`; 579,310 and 570,986 for the cytoplasmic and nuclear reference labels.

Audit by Claude (2026-11-21): for five axes and both corrections Cramér's V, the log2 odds ratio of EMT /
matrix and the R2 beyond sample were recomputed from the stress table and the labels with separate code, and
both contingency tables rebuilt; all equal the written values. A rerun gave identical tables. The reference
labels reproduce the cytoplasmic stress analysis (nuclear: identical V and R2; cytoplasmic: largest difference
of V 0.008, on 4.5 % fewer cells; correlation of the odds ratios 0.9997; median width of the intervals 0.132
against 0.137 with the earlier resampling). The inputs (stress tables, steps 4 and 5, the two imported
modules) are unchanged.

#### Strength of the link (labels)

Median over the axes of a set, largest value in brackets. "Env" here is the 18 environmental axes without
cell shape.

| Measure | NCD labels, `zscore` | NCD labels, `depth` | Cytoplasmic substates | Nuclear substates |
|---|---|---|---|---|
| Env: R2 beyond sample | 0.014 (0.043) | 0.013 (0.036) | 0.038 (0.084) | 0.020 (0.048) |
| Env: R2 beyond sample, depth, nuclear share | 0.013 (0.036) | 0.012 (0.032) | 0.037 (0.082) | 0.019 (0.048) |
| Env: Cramér's V | 0.20 (0.25) | 0.18 (0.22) | 0.24 (0.34) | 0.18 (0.26) |
| Env: AMI | 0.017 (0.027) | 0.015 (0.021) | 0.021 (0.042) | 0.012 (0.025) |
| Env: pairs reproducible within sample | 51 | 58 | 70 | 54 |
| Env: of them with absolute log2 OR above 1 | 27 | 35 | 44 | 28 |
| Signature: R2 beyond sample | 0.010 (0.041) | 0.018 (0.040) | 0.072 (0.115) | 0.069 (0.090) |
| Signature: R2 beyond sample, depth, nuclear share | 0.006 (0.040) | 0.006 (0.039) | 0.068 (0.114) | 0.065 (0.095) |
| Signature: pairs reproducible within sample | 19 | 20 | 22 | 22 |
| Environmental stress subtypes: V / AMI | 0.125 / 0.023 | 0.114 / 0.018 | 0.152 / 0.032 | 0.106 / 0.017 |
| Expression stress subtypes: V / AMI | 0.119 / 0.014 | 0.124 / 0.016 | 0.234 / 0.048 | 0.205 / 0.038 |
| Environmental stress subtypes: pairs reproducible, of them within sample | 18, 10 | 16, 11 | 17, 10 | 13, 7 |
| Expression stress subtypes: pairs reproducible, of them within sample | 17, 15 | 22, 14 | 20, 18 | 15, 13 |

- The NCD labels are linked to environmental stress. The link is about as strong as that of the nuclear
  expression substates on V, AMI and the reproducible pairs, lower on R2 (0.013 to 0.014 against 0.020), and
  about a third of that of the cytoplasmic substates on R2.
- The link to the expression signatures is much weaker than for either expression labelling (R2 0.010 to 0.018
  against 0.07), and a part of it goes with depth (0.006 under both corrections beyond depth and nuclear share).
- **Cell shape.** With `nucleus_ratio` the labels reach R2 0.43 (`zscore`) and 0.36 (`depth`), and V 0.72 and
  0.69. Beyond depth and nuclear share 0.001 is left. The labels that follow expression level are, on the
  stress axes, labels of the nucleus share of the cell area: log2 odds ratio of the High group -4.9 / -3.8
  ("relatively nuclear"), +4.1 / +4.1 ("relatively cytoplasmic"), +3.3 / +2.7 ("unmarked, nucleus-leaning").
  The same holds for the granule axes (R2 0.14 / 0.07, beyond depth and nuclear share 0.006 / 0.008).
- The intervals of R2 are narrow (for example `fibroblast_dist` 0.034, 0.031 to 0.037, under `depth`).

#### Which labels carry the link

Pairs reproducible within sample, without the cell-shape axes (environmental + signature axes):

| Label | `zscore` | `depth` | Main associations (pooled log2 OR, `zscore` / `depth`) |
|---|---|---|---|
| EMT / matrix | 16 + 2 | 17 + 2 | Near fibroblasts (`fibroblast_dist` -3.0 / -2.8; stratified -3.2 / -3.0), tumor boundary (`tumor_frac` -2.7 / -2.5, `nontumor_dist` -2.6 / -2.4), stromal kernel +2.1 / +2.1; near vessels, myeloid and T cells (0.7 to 1.4) |
| EMT / matrix, nuclear | 11 + 2 | 9 + 2 | The same directions, weaker (`fibroblast_dist` -1.6 / -1.6) |
| Interferon | 7 + 3 | 8 + 3 | IFNG signature +3.5 / +3.3 (stratified +3.9 / +3.6); near myeloid and T cells (`myeloid_dist` -0.9 / -1.0, `k_cytotoxic` +0.8 / +0.8) |
| Interferon, nuclear | 2 + 4 | 1 + 2 | IFNG signature +2.4 / +2.3; crowding (+0.8 / +0.5) |
| G2/M and G2/M, nuclear | 2 + 0, 2 + 3 | 1 + 0, 2 + 3 | Crowded neighbourhoods (+0.6 to +0.9); the nuclear mirror also lower hypoxia, TNFA / NFKB and IFNG signatures (-0.7 to -1.0) |
| Differentiation / stress (EMP1, HOPX) | 7 + 5 | 14 + 5 | Far from vessels, tumor core, low immune and stromal kernels (2.0 to 2.5), TNFA / NFKB +2.3 / +2.4. Read with care: 74 to 75 % of the label is CC, the stratified value is carried by CC, and for several of these axes the other samples are near 0 (`forest_reproducible.png`) |
| Labels that follow expression level (three) | 4 + 0 | 3 + 1 | Crowding (+1.2 / +1.1 for "unmarked, nucleus-leaning", -1.1 / -0.6 for "relatively nuclear") |
| Housekeeping mRNAs cytoplasmic (`zscore`) | 0 | | Eight reproducible pairs on the pooled rule (0.5 to 0.7), none within sample |
| ER / membrane mRNAs cytoplasmic (`depth`) | | 0 | None outside cell shape and the granule axes |
| LC-specific (high depth) (`depth`) | | 3 + 2 | Pooled values up to 4.6 are mostly differences between samples. Stratified: SG-marker score +3.2, less crowding (-1.2, -1.0), cytotoxic kernel +0.8, hypoxia +0.5 |

- By the type that step 5 gave the label, environmental pairs within sample and without cell shape: the six
  class-marked program labels 40 (`zscore`) and 38 (`depth`); the labels typed "follows expression level" 4
  and 6 (under `depth` the LC-specific label has this type and adds 3); the labels typed "unmarked", which
  include EMP1/HOPX, 7 and 14.
- Stress subtypes, pairs enriched reproducibly within sample (share of the label's cells; log2 enrichment
  pooled, `zscore` / `depth`): EMT / matrix in "Stromal contact" 43 % / 42 % (+1.3 / +1.3; against the
  expectation within sample +1.2 / +1.2), its nuclear mirror 33 % / 33 % (+0.9 / +0.9); Interferon in
  "Interferon (IFNG)" 54 % / 52 % (+1.8 / +1.8), its mirror 43 % / 40 % (+1.5 / +1.5); EMT / matrix in
  "Inflammatory (TNFA / NFKB)" 34 % / 34 % (+1.2 / +1.2); EMP1/HOPX in "Vascular deprivation" 24 % / 25 %
  (+0.7 / +0.7). EMT / matrix is depleted in "Core isolation" (-2.0 / -1.8).
- The stratified rule removes the pairs that were differences between samples: under `depth` 6 of the 8 pairs
  of the LC-specific label (for example "Immune attack": pooled +2.1, within sample 0.0), and under `zscore`
  the single pairs of the housekeeping label and of the three labels that follow expression level.
- Of the pairs reproducible within sample (all axes), 85 are so under both corrections, 14 only under `zscore`,
  24 only under `depth`.
- Class scores per cell (part D): outside cell shape and granules no partial correlation with an axis exceeds
  0.14 in absolute value (crowding with the housekeeping-type classes, -0.10 to -0.13). The link is carried by
  the small program labels, not by a gradient over all cells.
- The surface-marker class at the tumor boundary (§5.5) is again not found: the label at the boundary is
  EMT / matrix, marked by matrix and secreted genes.

#### Stress information in the embedding (ridge on the PCs, spatial-block folds)

Median R2 over the axes of a set, largest value in brackets.

| Features | Env without cell shape | Signature |
|---|---|---|
| NCD score, `zscore` | 0.007 (0.049) | 0.013 (0.048) |
| NCD score, `depth` | 0.007 (0.036) | 0.008 (0.014) |
| Nuclear expression | 0.055 (0.132) | 0.186 (0.250) |
| Cytoplasmic expression | 0.080 (0.172) | 0.196 (0.266) |
| Gain over nuclear expression when the NCD score is added, `zscore` | +0.014 (+0.048) | +0.036 (+0.055) |
| Gain over nuclear expression when the NCD score is added, `depth` | +0.015 (+0.044) | +0.018 (+0.049) |
| Gain over nuclear expression when cytoplasmic expression is added | +0.036 (+0.077) | +0.075 (+0.107) |

- Alone, the PCs of the NCD score predict the environmental axes about eight times worse than nuclear
  expression (0.007 against 0.055). Exceptions are the axes tied to the score's covariates: `nucleus_ratio`
  0.41 / 0.42, `cell_area` 0.25 / 0.07, granule count 0.24 / 0.15.
- Added to nuclear expression, the NCD score raises R2 on every axis, by 0.014 to 0.015 in the median for the
  environment. That is about 40 % of what cytoplasmic expression adds (0.036). The gain is present in all five
  samples for 5 (`zscore`) and 6 (`depth`) of the 18 environmental axes and for all 5 signatures. With the axes
  standardised within sample the gains are 0.019 and 0.020 (cytoplasmic expression 0.048).
- Reading note: the score is not free of abundance (§10.10), so a part of this gain can be cytoplasmic
  abundance of the 500 genes and not the ratio. The analysis does not separate the two.
- Moran's I of the environmental axes on the neighbour graph: 0.11 (`zscore`) and 0.09 (`depth`), against 0.13
  on the nuclear and 0.16 on the cytoplasmic expression graph.
- Leave-one-sample-out R2 is negative for 15 to 18 of the 18 environmental axes with every feature set: the relations do not transfer between samples at this level.

#### The two corrections

- On the environmental axes the corrections give the same picture: the same labels carry the link with the
  same odds ratios, and R2, V and the information in the PCs differ by less than their spread over the axes.
- `zscore` is higher on R2, V and AMI of the labels (0.014 against 0.013; 0.20 against 0.18) and on the
  signature axes in the PCs (0.013 against 0.008; gain 0.036 against 0.018). `depth` has more pairs
  reproducible within sample (58 against 51; 35 against 27 above 1) and the higher signature R2 of the labels
  (0.018 against 0.010), which disappears beyond depth and nuclear share (0.006 for both).
- Where `zscore` is clearly higher, the axis follows depth: `cell_area` (R2 of the PCs 0.25 against 0.07),
  granule count (0.24 against 0.15), the SG-marker score (0.048 against 0.006) and the 8-TF rule (0.020
  against 0.001); their within-sample correlations with depth are 0.71, 0.41, 0.41 and 0.28. This is the depth
  that the `depth` correction removes, not an extra link to stress.
- The `zscore` numbers are on 83 % of the cells, because "Low depth" is left out.
- **Reading (Claude):** step 6 does not separate the corrections. The recommendation of §10.11 (`depth`, by a
  moderate margin) is unchanged. The user keeps the choice open and keeps both sets of results (2026-11-21).

#### Answer to the question of the step

The NCD substates are linked to environmental stress, through two programs. Cells with matrix and EMT mRNAs
shifted to the cytoplasm sit at the tumor boundary next to fibroblasts, in all five samples. Cells with
interferon mRNAs shifted to the cytoplasm have a high interferon signature and sit nearer to immune cells. The
nuclear mirrors show the same directions, weaker. Nine tenths of the cells are in labels whose stress profile
is cell shape and depth, with crowding as the only environmental association. Measured over all cells the
link is weaker than that of cytoplasmic expression and close to that of nuclear expression, and the score
adds a modest amount of stress information to nuclear expression.

Limits: the stress axes, groups and subtypes are those of the earlier analysis, with its caveats (§6 there);
the stratified rules were added after the first full runs were seen; "EMT / matrix" at the boundary can also
reflect transcripts of neighbouring fibroblasts assigned to boundary tumor cells (§5.5), which this step does
not test; the gain over nuclear expression is not separated from abundance; one label set per correction.

## Log

- 2026-11-18: document created. The advisor judged the residual model of the first NCD analysis wrong (the
  per-cell scale may be biology) and chose the ratio as the indicator. The earlier scripts, outputs and logs were
  moved to the archive folders of §9 and the earlier plan document was renamed and marked stale. Decisions of
  §8 recorded (user): working score log2((c + 1) / (n + 1)), no leakage handling, selection by variation with
  selection by mean score as alternative. No code, no results.
- 2026-11-18 (review by the user): open items settled. N of the filter follows the detection rates of step 0
  (start 2000, then 3000). Target lists of 500 to 1000 genes, set from the variation results, equal size for
  both rules. The raw ratio with hard-coded special cases (empty pair 1, cytoplasm empty 0, nucleus empty capped
  at 5 or 10), until now a sensitivity version, is dropped and will not be run. Selection by mean score is run
  in step 2 next to selection by variation; a new audit step (step 3) compares the two lists and only one goes
  on. Selection is done within samples and aggregated (3 of 5), not on pooled cells (§4.1). Steps are
  implemented strictly one at a time after review.
- 2026-11-18 (variation statistic): the variation statistic of list V is computed on the cells where the gene is
  detected, not on all cells (empty pairs are identical in data and null). Noted that single-transcript cells
  carry no information on variation between cells, so the statistic rests on cells with two or more transcripts
  of the gene; a minimum number of such cells is required. Qualification on evidence, ranking on size.
- 2026-11-18 (step 0 run): `7_ncd_ratio_counts.py` and `ncd_ratio_utils.py` written and run on the five samples.
  Results in §10. Cytoplasm-only pairs are 41 to 52 % of the non-empty pairs (single transcripts). 2459 genes
  are measurable for the variation statistic. The rule fixed before the run gave N = 2500 (2488 genes). The
  estimates from the archived tables that stood in §2 and §3 were replaced by the measured numbers.
- 2026-11-18 (N, user's review of step 0): 2000, 2500 and 3000 are all reasonable; the analysis proceeds with
  N = 3000 for now (2965 genes, 2457 measurable), so that nearly all measurable genes are candidates for the
  target list. Recorded in `ncd_ratio_utils.N_FILTER`. A minimum of detected cells was added to list M (§4.3).
- 2026-11-18 (folder layout): `code/1_exploration/` was split into one subfolder per analysis. The NCD ratio scripts
  are in `code/1_exploration/2_ncd_ratio/`, numbered by step: `7_ncd_ratio_counts.py` became `0_counts.py`. Step 0
  was rerun from the new folder with an identical `summary.txt`.
- 2026-11-18 (step 1 run): `1_filter.py` written and run. 2965 genes kept (rule of §3 with N = 3000), 2457 of
  them measurable; results in §10.5. Dropped by design: genes of other cell types and sample-specific lineage
  genes (65 with a rank of 500 or better in one or two samples). The constants of the rule are now in
  `ncd_ratio_utils` (`N_FILTER`, `MIN_SAMPLES`, `MIN_CELLS_GE2`); step 0 reran with an identical summary. Awaits
  the user's review before step 2.
- 2026-11-18 (review of steps 0 and 1): outputs and documentation of both steps checked; the user agreed to go
  on to step 2. The filter rule stays as decided (sample-specific lineage genes remain dropped). The left-over
  quick run of step 0 (`0_counts_quick/`) was deleted.
- 2026-11-18 (step 2 design, user): variation is selected both ways, above the null (V-null) and by absolute
  variance (V-abs); the audit decides between V-null, V-abs and M on biological plausibility. List M uses the
  mean score centred within sample and no additional threshold (the minimum of detected cells planned earlier
  is dropped: every filtered gene has at least 760 detected cells in 3 samples). Aggregation for all lists: in
  the sample's top K in at least 3 of 5 samples.
- 2026-11-18 (step 2 run): `2_selection.py` written and run. 2387 genes exceed the null in 3 of 5 samples, with
  a small excess (median 5 to 11 % by sample). V-null and V-abs share 775 of their first 1000 genes; M shares
  384 and 233 and is dominated by nuclear-leaning, often rarely detected genes. Results in §10.6. Awaits the
  user's review before step 3.
- 2026-11-18 (review of step 2, user): M is a reference only in the audit, which decides between V-null and
  V-abs. List size 1000, with the first 500 genes of the ranking as a nested sensitivity check in step 4
  (`ncd_ratio_utils.LIST_SIZE`, `LIST_SIZE_CHECK`). The user approved step 3.
- 2026-11-18 (step 3 run): `3_audit.py` written and run. The statistics and the ranking rule of step 2 were
  moved to `ncd_ratio_utils` (`pair_stats`, `entry_ranks`, `ranks_desc`, `third_best`, `top_genes`); a quick
  run of step 2 gave byte-identical tables before and after. Results in §10.7: 775 genes shared; only V-null is
  a nuclear-leaning set led by non-coding RNAs, only V-abs holds surface and signalling genes; V-null is less
  tied to the expression level (837 against 700 genes kept under matching). Claude recommends V-abs. Awaits the
  user's choice before step 4.
- 2026-11-18 (choice of the list, user): V-abs is the target list (1000 genes, first 500 as nested check).
  V-null and M are not carried further. Recorded in `ncd_ratio_utils.TARGET_LIST`; `3_audit.py` writes the list
  as `3_audit/target_genes.csv` and `.npy`. Step 4 is not started.
- 2026-11-18 (audit of steps 0 to 3, on the user's request): scripts, outputs and documents checked against
  each other. No error in the statistics of any step. Fixed: (1) in `3_audit.py` the expression-matched rebuild
  of list M did not follow the rule of step 2 (direction agreement applied after ranking); corrected, the number
  of M genes kept changes from 817 to 882, nothing else changes; (2) the reproducibility row of M now takes the
  direction from the rule of step 2 (same numbers); (3) `0_counts.py` no longer reads the 545-gene file of the
  archived analysis (one row less in `retention.csv`); (4) formatting of the audit summary and figure. Steps 0
  to 3 were rerun: every table is byte-identical to the previous run except the three items above. Document:
  §3 and §4 rewritten as the exact procedure, §8 as a table of decisions with their rationale; corrected "mean
  whole-cell count" (the filter ranks by cytoplasmic plus nuclear count) and the old name "list V" (V-null).
- 2026-11-18 (audit of the compartment matrices, on the user's request): `check_upstream.py` written and run.
  The stored matrices equal an independent rebuild from the raw 10x transcripts in every entry, and with Q20
  their sum equals the 10x count matrix. Three properties of the measurement recorded in §2 and §10.8: 2.7 to
  8.2 % of the tumor cells have no segmented nucleus, 10 to 17 % of the transcripts are below Q20, and the
  nucleus is a 2D outline so that the cell-wide lean follows cell geometry (correlation 0.81 to 0.89).
  Corrected: the sentence in §3 and §10.5 that transcripts overlapping the nucleus belong to neither
  compartment was wrong; c + n is every transcript of the cell. Open for the user: removal of the cells
  without a nucleus and Q20.
- 2026-11-18 (cells of the analysis, user): tumor cells with zero nuclear transcripts are removed (the cells
  without a segmented nucleus plus 137 with an empty small nucleus; the user chose the count rule over the
  nucleus-area rule). Q20 is not applied. `ncd_ratio_utils.load_counts` drops the rows; the matrices are not
  rebuilt. Steps 0 to 3 and `check_upstream.py` were rerun and §2, §3, §4, §8 and §10 rewritten from the new
  outputs (596,389 cells, 2966 filtered genes, 947 of the 1000 target genes unchanged; table in §10.8). No
  conclusion changed. The reason for the list size was reworded (the excess along the V-null ranking falls
  gradually; no plateau up to 1000).
- 2026-11-18 (genes and list size, user): (1) protein-coding genes only, applied before the expression filter
  (4972 of the 5001 panel genes; Ensembl biotype, release 116, through mygene.info because the Ensembl REST
  service was not reachable; `gene_biotype.py`, `data/_utils/gene_biotype.csv`; `ncd_ratio_utils.load_counts`
  drops the other columns). (2) Primary list size 500, the first 1000 as the nested check, 250 documented as
  a possible further check; reason: the selected genes are the later prediction target, and weakly informative
  genes make the prediction harder. (3) N stays 3000 after a check that a stricter N only deletes
  subset-expressed state genes from the list (§10.4). Steps 0 to 3 and `check_upstream.py` rerun; §2, §3, §4,
  §8 and §10 rewritten from the outputs. The primary list changed by 2 genes against the run before. The audit
  of step 3, now read at 500, is closer between V-abs and V-null than at 1000; V-abs was kept as decided and
  the point is put to the user.
- 2026-11-18 (target list at size 500, user): V-abs first 500 stays the primary list. Step 4 gets two checks:
  the V-abs first 1000 (nested) and the union of the V-abs and V-null first 500 (630 genes). `3_audit.py`
  writes the union (`target_genes_union.csv`, `.npy`); `ncd_ratio_utils.load_target_genes` takes "primary",
  "larger" or "union". Step 3 rerun with all existing tables unchanged.
- 2026-11-19 (second audit of steps 0 to 3 and of the upstream check, on the user's request): all scripts
  read again, every number of this document compared with the output tables, all figures looked at. No error
  in any statistic, filter or list. Corrected in this document: the reason why CD274, PROM1, FOLR1 and MSLN
  are dropped (§10.4: expressed in one or two samples only, not "under 1 % of the cells"); the nucleus area
  of the 137 cells with an empty nucleus (§10.8: median 8 to 12 square micrometres); "63 %" for "about two
  thirds" and "95.0 to 99.5 %" for "95 to 99 %" (§8); the percentiles of the cytoplasmic fraction (§10.5);
  the naming of the nuclear flag (§1, §2); the union files added to the file table of §10.7. Code, no rule
  or constant changed: `check_upstream.py` calls its reference variant "reference" (columns
  `..._with_reference`, before `..._with_current`) and computes the geometry part on the cells of the
  analysis (before: all tumor cells with a nucleus; same numbers at the precision given here); the figure of
  step 2 shows the lists of 500; docstrings, labels and run times corrected. Steps 0 to 3 and
  `check_upstream.py` were rerun: every csv and npy of steps 0 to 3 is byte-identical to the run before.
- 2026-11-19 (step 4 implemented, user's go-ahead): `4_embedding.py` with the SLURM array `4_embedding.sh`
  (24 tasks: three gene lists, two corrections, four runs) and the local review `4_review.py`; Makefile targets
  `ncd-push` and `ncd-pull`. Decisions of the user: the score is corrected within each sample before pooling;
  both corrections (z-score only, and depth regression then z-score) are run and audited; data, null and two
  transcript halves per list; the heavy part runs on HGCC, submitted and pulled by the user; the audit of list
  and correction comes right after step 4. Procedure in §5. Tested on a subsample only (all 24 tasks and the review on 4000 cells per sample, one task on 20,000
  cells per sample: 5 min; the test output is deleted). No result yet.
- 2026-11-19 (step 4 run and reviewed): the user ran the 24 tasks on HGCC and pulled the results; all files
  are complete and match the local cells. Review (§10.9): the `depth` correction is better on sample effect,
  depth and repeatability at resolution 1.0; the three lists differ little, so the review recommends the
  primary list (V-abs 500) by the tie rule fixed before the numbers were read. One axis, the cell-wide lean
  to one compartment, dominates every embedding. The user's decision on list and correction is pending; step
  5 is not started.
- 2026-11-19 (review of step 4 extended, user's request): `review_parts.py` adds the sample effect per sample
  (UMAPs with one sample highlighted, clusters by sample) and the biology of the clusters (specific markers in
  both directions, expression or localisation, gene classes, type, quality per cluster, null control). The
  rule for a lean band was changed once, from the nuclear share of the cluster to the uniform shift share,
  before the results were used. Result (§10.9): `depth` is confirmed by the figures; the remaining sample
  effect is LC at both ends of the main axis; EMT is the one solid substate in every list; interferon and
  G2/M are separate clusters only with the 500 list; each program has a nucleus-shifted mirror cluster.
  Recommendation unchanged; decision pending.
- 2026-11-19 (decision and audit of step 4): the user chose the `depth` correction and the primary list
  V-abs 500 for the later steps; recorded in `ncd_ratio_utils.CHOSEN_LIST` and `CHOSEN_CORRECTION`. Audit of
  step 4 on the same day. Results: no error; correction, detection rates, cluster means, cell order, depth and
  nuclear share were recomputed from the local count matrices with separate code and agree with the HGCC
  files. Code: the review is now one script (`4_review.py`, helpers in `review_utils.py`, which replaces
  `review_parts.py`) with three parts; the first gene-content criterion (30 genes with the highest raw mean
  score, `cluster_markers.csv` and four columns of `comparison.csv`) was removed, part 3 replaces it; every
  remaining number of the review is unchanged after the rewrite. Output: `review/` has the subfolders
  `comparison/`, `sample_effect/`, `biology/`. Documents: §5 rewritten as the procedure of a finished step
  with the decision rule, §8 with the reasons of the correction, the list and the rules of the review, §10.9
  rewritten by topic with the decision and the open points for step 5. `4_embedding.py` is unchanged; no
  rerun on HGCC. Step 5 is not started.
- 2026-11-19 (figure resolution, user's request): every figure of the analysis is saved at 300 dpi, set once in
  `ncd_ratio_utils.FIG_DPI` (before: 150 dpi for steps 0 to 3 and the upstream check, 90 to 130 dpi for the
  review of step 4). Steps 0 to 3, `check_upstream.py` and `4_review.py` were rerun to regenerate the 22
  figures; every table and summary is byte-identical to the run before.
- 2026-11-19 (interpretation of depth and of the correction, user's question): recorded in §10.10. The ratio
  score is not free of depth (empty pairs and the pseudocount); the depth correction is a sensitivity
  correction, not a biological quantity; it reduces the sample effect because part of that effect is a
  counting effect of depth, as the null shows. The output of a later prediction model is left open, with four
  options listed. No analysis was changed.
- 2026-11-20 (step 5, user's request): the correction is reopened. Step 5 was implemented (`5_annotation.py`,
  `annotation_utils.py`) and run locally for V-abs 500 under both corrections: resolution sweep, initial run
  (resolution 0.8, automatic labels), audit by Claude, refined run (resolution 1.2, reviewed labels), figures
  and the final comparison (§5.6, §10.11). `ncd_ratio_utils.CHOSEN_CORRECTION` was removed. Six program labels
  (EMT, interferon, G2/M, each with a nuclear mirror) and a CC-dominated EMP1/HOPX label are the same under both
  corrections; the corrections differ in the bulk of the cells, where `zscore` gives a low-depth label with 17 %
  of the cells. Claude recommends `depth`; the user has not decided. Also corrected in §10.9: the largest
  correlation of a PC with depth after the depth correction is 0.05 to 0.06 over the three lists.
- 2026-11-20 (step 5, annotation rule, user's request): every cluster is now named by the gene class of its
  enriched genes; the uniform shift share U no longer decides a label (§5.6, §8). The former lean bands are
  "Secreted genes relatively nuclear", "Secreted genes relatively cytoplasmic" and "Unmarked, nucleus-leaning",
  each flagged "expression-level": their enrichment follows the detection rate of the genes (correlation 0.71
  to 0.98 in absolute value, at most 0.52 in the programs), which is what the cell-wide lean produces with this
  score. New column `expression_rho` and figure `expression_follow.png`. Clusters, resolution and all other
  labels are unchanged; 12 labels per correction. The measures that depend on the label set were updated
  (§10.11). Recorded on the way: the per-sample correction centres genes, not cells, and the lean stays in the
  data by the decision of §8. Claude's recommendation (`depth`) is unchanged; the user has not decided.
- 2026-11-20 (audit of step 5 by Claude): scripts, this document and the result summaries were checked; every
  number of §10.11 was recomputed from the written tables. No error in the pipeline or in the tables; a rerun
  after the code clean-up reproduced all 48 tables exactly. Corrected in §10.11 and §8: the association of
  label and sample among the program labels is 0.08 for the six programs (0.14 only with the EMP1/HOPX label,
  which the text had not said); the explanation of the graph measure was not verified and is replaced by the
  plain neighbour shares, which are equal under both corrections; "a third of the cells on two labels that
  describe depth" overstated it (one label of 16.6 % is a depth effect); 32 %, not 31 %, of the cells are in
  unmarked clusters at resolution 1.5 under `depth`; marker strength of the programs 0.39 to 0.46. Updated to
  the state after step 5: §5.3 to §5.6. Code: `chosen_task_dir` (unused) removed from `ncd_ratio_utils.py`,
  an unused import, stale wording and overlong lines in the step 5 scripts. Recommendation unchanged.
- 2026-11-21 (step 6, user's request): the link of the labels of step 5 to tumor stress was implemented for
  both corrections with the same outputs (`6_stress.py`, `stress_link_utils.py`; §5.7, §10.12), modelled on the
  stress analysis of the cytoplasmic substates, whose stress table and helper modules are read and not changed.
  Run and audited by Claude (independent recomputation, identical rerun, reference labels reproduce the earlier
  analysis). Rules added after the first full run: bootstrap blocks drawn within sample (the earlier
  `stress_utils.block_resample` pools the samples), a sample counts for the sign with 20 cells of the label or
  more, the flag "reproducible within sample", summaries also without the two cell-shape axes, nuclear +
  cytoplasmic expression as benchmark. Result: EMT / matrix (tumor boundary, fibroblasts) and Interferon (IFNG
  signature, immune proximity) carry a reproducible link to stress under both corrections; the labels that
  follow expression level track the nucleus share of the cell area; over all cells the link is weaker than for
  cytoplasmic expression and close to nuclear expression; added to nuclear expression the score gives about
  40 % of the gain of cytoplasmic expression. The step does not separate the corrections; Claude's
  recommendation (`depth`) is unchanged and the user has not decided.
- 2026-11-21 (audit of step 6 by Claude; decision of the user): the user keeps the choice of the correction open
  and keeps both sets of results. Audit of scripts, this document and the result summaries. No error in a
  statistic; every column written before is reproduced by the rerun. Made consistent with the rule of §5.7:
  the stress-subtype pairs now also have the flag "reproducible within sample" (log2 enrichment against the
  expectation within sample), which removes the pairs of the sample-dominated labels (LC-specific 8 to 2 under
  `depth`); the panel of reproducible pairs in `comparison.png` and the new columns of `axes_both.csv` use the
  stratified flag; the strongest stress-subtype pair of a summary is ranked by the stratified value. Corrected
  in §10.12: the counts by type of label are stated with the types of step 5 (LC-specific counts as "follows
  expression level", EMP1/HOPX as "unmarked"). Code clean-up in the two step 6 files (comments, an unused
  return value, long lines, one hand-corrected cell of `summary.txt` regenerated). Added to
  `plans/stress_substate_exploration.md`: the note on its block bootstrap.
- 2026-11-22 (document renamed; raw ratio taken up again): the advisor wants to see the raw ratio c / n with
  rule-based values for the special cases, which was dropped on 2026-11-18 without a run. The user asked for a
  parallel analysis with its own plan document, `plans/ncd_raw_ratio_exploration.md`. This document was renamed
  from `plans/ncd_ratio_exploration.md` to `plans/ncd_pseudo_ratio_exploration.md` and now states that all of
  its steps and results are on the pseudo-count log ratio (title, status, §1, §2, §7, §8). No result and no
  number changed. The references in the other documents and in the docstrings of the scripts were updated to
  the new name; the folders `code/1_exploration/2_ncd_ratio/` and `output/1_exploration/ncd_ratio/` keep their
  names. Earlier Log entries describe the document under its name of the time.
- 2026-11-22 (folders reorganised, user's request): code and outputs of the two NCD analyses are now parallel:
  code `code/1_exploration/2_ncd_ratio/` became `code/1_exploration/2_ncd/shared/` (`ncd_ratio_utils.py`,
  `review_utils.py`, `annotation_utils.py`, `stress_link_utils.py`, `gene_biotype.py`, `check_upstream.py`,
  `0_counts.py`, `1_filter.py`) and `2_ncd/pseudo_ratio/` (`2_selection.py` to `6_stress.py`); output
  `output/1_exploration/ncd_ratio/` became `output/1_exploration/ncd/shared/` (`0_counts/`, `1_filter/`,
  `upstream_check/`) and `ncd/pseudo_ratio/` (`2_selection/` to `6_stress/`). `raw_ratio/` is the third subfolder on both sides and is
  created with the first raw-ratio step. This replaces the statement of the previous entry that the folders keep
  their names. Changed in the scripts: paths only (one more level up, the import path of the shared helpers,
  `ncd_ratio_utils.step_dir` with the constants `SCORE` and `SHARED_STEPS`), the `cd` lines of the SLURM
  wrappers, and the `make ncd-push` / `ncd-pull` targets. No file of the outputs changed (same 474 files and
  sizes). Checked: every script starts from its folder, all inputs resolve, `1_filter.py` rerun with identical
  files, quick runs of `2_selection.py` and `6_stress.py`. Earlier Log entries name the folders of their time.
  On HGCC the output folders have to be moved by the user before the next `make out-pull` or `ncd-pull`
  (commands in `code/1_exploration/README.md`).
- 2026-11-22 (HGCC; discussion of the two scores): the user moved the output folders on HGCC to the new layout;
  `make ncd-pull-dry` and `make out-pull-dry` list no NCD file to transfer. Check of the reorganisation: no old
  path left in scripts, `Makefile` or documents; five comment lines of the SLURM wrappers corrected. Added to §2
  and §10.10: why r has no transformation step, and the pointer to the comparison of the two scores in §3 of the
  raw-ratio document. No result changed.
- 2026-11-22 (raw-ratio analysis, pointer only): the user decided that the raw-ratio analysis runs on the log2 of
  the ratio, builds the same three candidate lists with an audit, and mirrors the code of this analysis; §2
  updated in one sentence. Nothing of this analysis changed.
- 2026-11-22 (raw-ratio analysis, pointer only): its target list is V-null 500 (user). The user decided that the
  substates of the two scores are not compared, because the target lists differ; the two analyses are kept
  parallel. §2 and the open points of §8 say so. Nothing of this analysis changed.
- 2026-11-22 (raw-ratio analysis, pointer only): its embedding step is run and reviewed under both corrections
  (`plans/ncd_raw_ratio_exploration.md`, §11.3). The open point of §8 says so. For it, three figure layouts of
  `shared/review_utils.py` were changed (legend position, title, spacing); no number of this analysis changed and
  its outputs were not rewritten.
- 2026-12-25: project folder reorganised around NCD (user). `code/1_exploration/` is now `code/3_ncd/` and `output/1_exploration/` is now `output/3_ncd/`, one subfolder per analysis; the paths in this document are updated, the earlier Log entries keep the paths of their time. Old-to-new path map: `plans/README.md`.
