# NCD diagnosis: why the patterns of the raw-ratio analysis are not recovered

Created 2026-12-16 (split from `subcellular_framework_brainstorm.md`, which held it as its sections 1 and
2; the section numbers are unchanged). Status (2026-12-20): **diagnosis written; the advisor's diagnostic
check run and audited; a last diagnostic step (section 3: embedding and subtyping on the raw ratio of gene
sets) is implemented and waits for its run on HGCC.** Nothing further is produced without the user's word.

This document is the recap of what is wrong with the NCD analyses so far. It is not part of the NCD module
analysis and it is not a new analysis plan.

- Background: the advisor (2026-12-16) wants neither a new framework nor the cell-baseline task of the NCD
  module analysis for now. He first wants to understand why the patterns of the raw-ratio analysis are not
  recovered in the later analyses.
- Section 1 is the diagnosis proposed for that question, from the existing results.
- Section 2 is the real-data diagnostic check the advisor asked for (tissue maps in OC and CC). Its
  conclusion (2.7) agrees with the diagnosis.
- Section 3 is the last diagnostic step (user, 2026-12-20): the embedding and subtyping that was never run
  on the ratio grouped by gene sets. After it the issue is closed.
- The frameworks other than the NCD ratio are in `subcellular_framework_brainstorm.md` (ideas only).

**Recap in five points.**

1. A program cluster of the raw-ratio analysis is three layers: which cells express the program
   (expression), the cell-wide lean, and a program-specific shift. The tissue pattern comes from the first
   layer (1.3).
2. Every later score removes expression: a ratio of pooled counts cancels it, a residual scaled to variance
   1 divides it out. What remains is the lean and a program-specific part too small to measure in one cell
   (1.4, 1.5).
3. The gene baseline is not the cause. Centring per gene was already part of the raw-ratio z-score; the
   decisive steps are the scaling to variance 1 and the summing over the genes of a program (1.6).
4. In the diagnostic maps the per-gene pattern stays under all five measures because every score is 0 in a
   cell without the gene: the map shows which cells express it. The direction adds a weak spatial structure
   that is mostly the cell-wide lean and goes with the cell baseline (2.5, 2.6).
5. The preserved per-gene pattern is therefore not evidence that an NCD definition carries a
   program-specific signal in single cells (2.6, 2.7).

## 1. Diagnosis: why the patterns of the raw-ratio analysis are not recovered

### 1.1 The question and the answer in one sentence

Question of the advisor (2026-12-16): the raw-ratio analysis shows patterns (for example
`output/1_exploration/ncd/raw_ratio/5_annotation/depth/spatial/tissue_interferon.png`). Why are they not
recovered (1) when genes are pooled into gene sets and (2) after the gene-level baseline correction, which he
takes to be a subtraction of each gene's median?

**Answer.** The patterns in the raw-ratio maps are real tissue patterns, but they show where a program is
expressed, split by the cell-wide lean. The later scores were built to remove expression, and what remains
(the program-specific shift) is small.

This is an explanation from the existing results, not a tested result. The numbers are from
`ncd_raw_ratio_exploration.md` (2, 3, 6.1, 11.3 to 11.5), `ncd_pathway_exploration.md` (4, 12.3, 12.5),
`ncd_module_gene_baseline.md` (3, 5.2, 7, 9, 13.5, 14) and two output tables
(`raw_ratio/3_audit/target_genes.csv`, `module/gene_baseline/0_baseline/gene_table.csv`). Values with a slash
are `zscore` / `depth` for the raw-ratio analysis and BC / OC / CC for the others.

### 1.2 The analyses and their results

| Analysis | Unit and score | Result | Document |
|---|---|---|---|
| Cytoplasmic expression | cell; 634 target genes | Substates shared by five samples (S-phase, G2/M, Interferon, Hypoxia and border labels). Each has a matching stress signature; effects are small (Cramér's V at most 0.40). Nuclear labels of the same cell agree at chance (adjusted Rand index 0.05). | `subtype_exploration.md` 6, `stress_substate_exploration.md` 7 |
| Cytoplasm against nucleus | cell; 50 components each | Environmental axes, median R2 within sample: cytoplasm 0.088, nucleus 0.060 (pooled: 0.072, 0.052, both together 0.098). The advantage sits mainly in cells with few nuclear transcripts. The thinned-cytoplasm control is not run. | `stress_substate_exploration.md` 5.4 |
| NCD, pseudo-count log ratio | cell; 500 genes | Substates link to the environmental axes less than the cytoplasmic substates and no more than the nuclear ones: median R2 beyond sample 0.014 / 0.013 (two corrections) against 0.038 and 0.020. | `ncd_pseudo_ratio_exploration.md` 10.12 |
| NCD, raw ratio | cell; 500 genes | Same measure 0.008 / 0.009. Small program clusters (EMT / matrix, interferon and others, each with a nuclear mirror) carry the link; the four large labels hold 84 % of the cells. | `ncd_raw_ratio_exploration.md` 11.4, 11.5 |
| NCD, pathways | cell + 20 neighbours; 50 programs, relative ratio | Some programs correlate with some stress sources above the null (absolute rho 0.1 to 0.4). Stable within a sample, different between samples. In single cells the same correlations are near 0.01. | `ncd_pathway_exploration.md` 12.5, 12.6 |
| NCD, residual score with gene baseline | cell; 46 programs | Substates are levels of the cell-wide lean (83 / 82 / 78 % of its variation between them). No program confirmed beyond the lean. Stress links are explained by cell geometry. | `ncd_module_gene_baseline.md` 14 |

### 1.3 Three layers of a raw-ratio program cluster

The score of a (gene, cell) pair is L: 0 for an empty pair, +3.32 or -3.32 for a pair seen in one compartment
only, log2(c / n) otherwise. 75 to 95 % of the pairs are empty, and 78 to 93 % of the others are exactly +3.32
or -3.32. Each gene is then z-scored within the sample. Three layers follow.

1. **Expression: which cells have transcripts of the program.** A detected pair is far from 0 in either
   direction. The z-score divides by an SD that is small for a rarely detected gene, so one transcript of a
   rare gene is a value of several SD. A cell with transcripts of several interferon genes lies far from the
   bulk whatever the compartment. This layer sets where the cluster lies on the tissue.
2. **Cell-wide lean: the common direction.** The genes of a cell lean together, so the expressing cells split
   into a cytoplasmic cluster and its mirror. Nuclear share of all transcripts: program cells 0.43 to 0.46,
   mirrors 0.52 to 0.56, all cells 0.51.
3. **Program-specific shift: what NCD is meant to be.** What is left when layers 1 and 2 are taken out.

This is the structure already described for these clusters: detection first, then sign. The pseudo-count
analysis has it as well (an empty pair is 0 there too; its document reads a mirror cluster as the program
split by where its transcripts are).

Evidence that the tissue pattern comes from layer 1:

- The program labels match the substates of cytoplasmic expression: Interferon is 65 / 62 % "Interferon",
  EMT / matrix 67 / 60 % "Stroma border", Mitosis 67 / 62 % "G2/M".
- The mirror, with the same genes in the nucleus, has the same links, weaker. IFNG signature, log2 odds
  ratio: Interferon +3.3 / +3.3, its mirror +2.3 / +2.1. Spatial ratio: 7.3 / 6.1 and 3.8 / 2.9. The link
  does not depend on the direction.
- Membership does not repeat on half the transcripts (Jaccard 0.02 to 0.10 for Interferon), as expected when
  it rests on a few transcripts that fall in the same compartment.
- The pathway analysis shows the same tissue patterns without any compartment: the activity of a program
  (its transcripts pooled over a cell and its 20 nearest tumor cells) gives hot spots, "EMT at the edge of the
  tumor nests, Hypoxia in their cores, Interferon response in patches" (its 12.3).
- The single-cell module search factorised single-gene residuals split by sign and found the expression
  programs of the cells, also in data redrawn without NCD (`ncd_module_gene_baseline.md` 9).

It is not detection alone. The count-preserving null keeps detection and draws the compartment at random; it
has no program cluster (Jaccard of a program label with a null cluster at most 0.07). The data add agreement
of direction among the genes of a cell. The lean gives such agreement to all genes. Whether a
program-specific part exists beyond it is layer 3, and the existing results do not separate the two for these
clusters.

### 1.4 What each later analysis did to the layers

| Analysis | Score and unit | Expression (layer 1) | Lean (layer 2) | What was found |
|---|---|---|---|---|
| Raw ratio (reference) | L per gene, z-scored per gene; single cell; five samples pooled; 500 genes | kept; the weight of a gene grows with its rarity | kept | program clusters with mirrors (9.7 / 12.0 % of the cells) and labels of the lean |
| Pathway, step 1 | C / N of a program; single cell | removed: the ratio cancels the number of transcripts | kept | the ratio of a program mostly follows the ratio of the cell; a null with the lean only reproduces its reliability |
| Pathway, relative ratio in single cells | (C / N) / (C_rest / N_rest) | removed | removed | over-corrects; program-specific reliability 0.05 to 0.08 above the null; not used |
| Pathway, main analysis | relative ratio pooled over a cell and its 20 nearest tumor cells; active cells of the program | held fixed by the selection of the active cells; the patterns appear in the activity maps, not in the score | removed | absolute rho 0.1 to 0.4 with stress sources, different between samples |
| Pathway, tiles | relative ratio per 200 um tile | removed | removed | secondary check; a tile is coarser than a hot spot |
| Module analysis, first version | gene residual pooled over a cell and its 20 neighbours; NMF | reduced: variance 1 whatever the number of transcripts | kept; data with the lean only served as comparison | modules beyond the lean: BC 2 to 3, OC 1, CC 0 |
| Module search, single cells | gene residual split by sign; NMF | kept | kept | the expression programs, also in data without NCD; rejected by its own tests |
| Gene baseline, `pooled` and `equal` | program residual with variance 1; single cell; one sample | removed (`pooled`: divided by the summed variance; `equal`: by the number of detected genes) | kept | 4 to 5 bands of the lean |
| Gene baseline, `genes` | gene residual, not rescaled; single cell; one sample | present, with another weight: by detection rate and by the surprise of the compartment | kept | bands of the lean and single-gene substates (PABPC1L, NOTCH2NLA, ANKRD30A, DDX3X) |

**Pooling genes (question 1).**

- Pooled counts give a real ratio C / N. The number of transcripts of the program cancels, which is the
  purpose of a ratio. In gene space a cell with 4 cytoplasmic and 2 nuclear interferon transcripts on six
  genes has six large coordinates; pooled it is one moderate ratio of 2.
- The patterns are not gone from the pathway analysis. They are in the activity that selects the cells.
  The activity is reliable for a neighbourhood (median program 0.43 / 0.52 / 0.63; Interferon response 0.76)
  and not for a single cell (0.12 to 0.19).
- The main analysis then measured layer 3 only. No clustering was run, and a group of 0.5 to 1 % of the cells
  weighs little in a correlation over all cells.

**Gene baseline (question 2).**

- The centring is not the cause. The raw-ratio analysis already centred every gene within the sample (the
  z-score), and the patterns were there.
- The correction is not a median subtraction. The median of L of a gene is 0, because most pairs are empty,
  so subtracting it would change nothing. The residual is e = c - t * pi_g on the counts, with pi_g the
  cytoplasmic share of the gene over all tumor cells of the sample. The program score is sum of e / sqrt(sum
  of v), with variance 1 for any number of transcripts.
- For a program this removes layer 1 by construction. The example cell above, with pi = 0.5, scores
  (4 - 3) / sqrt(1.5) = 0.8; a cell without transcripts scores 0. Layer 2 stays, so the substates are bands
  of the lean.
- Single genes (`genes` set). A detected pair is still non-zero, but its size is the surprise of the
  compartment (sqrt((1 - pi) / pi) for one cytoplasmic transcript), not the rarity of the gene, and the genes
  were not rescaled. The variance of a gene is then about its detection rate. Abundant genes lead (EEF1G,
  LDHA), and the outliers are cytoplasmic transcripts of mostly nuclear genes (PABPC1L, NOTCH2NLA, pi 0.07 to
  0.17), which became the single-gene substates. Rare program genes weigh little.
- Other differences from the raw-ratio analysis. One sample at a time, against five samples pooled. The
  clustering was chosen by repeatability between transcript halves (4 to 5 substates); the raw-ratio
  annotation took resolution 1.2 by content, with no cluster repeatable (17 / 16 labels).

### 1.5 Why the remaining part is small

- A ratio or a residual compares the two compartments for the same genes in one cell. It removes the level of
  expression, which is the strong part, and keeps the difference of two small counts. A program has 6 to 12
  transcripts in one cell.
- The program-specific part (layer 3) agrees between transcript halves at 0.04 to 0.07 in single cells (gene
  baseline, lean taken out) and at 0.08 to 0.16 with 10 to 50 pooled neighbours.
- Two kinds of quantity are reliable in a single cell: the level of a program in one compartment (the
  cytoplasmic substates rest on it), and cell-wide quantities (the lean agrees between halves at 0.94 / 0.94 /
  0.89).
- A ratio gives the nucleus a fixed weight of 1. Across cells, the nuclear and the cytoplasmic score of the
  same program correlate only 0.1 to 0.5 (`subtype_exploration.md` 6b), so a weight of 1 mostly subtracts
  noise.

### 1.6 The three hypotheses of the user

| Hypothesis | Verdict |
|---|---|
| 500 target genes in the raw-ratio analysis, the whole panel later | True as a fact, a minor cause. 467 / 477 / 411 of the 500 genes are in the abundant gene sets of BC / OC / CC, so the `genes` set held most of them. Among twelve marker genes checked, below the threshold are CXCL10, GBP1, IFIT2, COL5A1 and EMP1 in BC, MXD1 in OC, and IFIT1, IFIT2 and POSTN in CC. What differs more is the weight of a gene: unit variance per gene there, variance by detection rate here |
| The raw-ratio analysis accounted for cell-wide shifts with a relative ratio | No. The lean was kept there on the advisor's wish: PC1 follows the nuclear share of the transcripts (0.86), and the labels of the lean hold 38 / 48 % of the cells. The `depth` version removes sequencing depth per gene, not the lean. The relative ratio belongs to the pathway analysis |
| The gene baseline is more than a subtraction of each gene's median | Yes (1.4). The decisive parts are the scaling to variance 1 and the summing over the genes of a program, not the centring |

### 1.7 Predictions that would test the diagnosis

State after the diagnostic check of section 2: predictions 1 and 2 hold in OC and CC for the Interferon and
Differentiation / stress genes (2.5 a and c). Predictions 3 and 4 are not tested.

1. A map of the cells with at least k transcripts of the interferon genes, compartment ignored, reproduces
   `tissue_interferon.png`.
2. Among these cells, the cytoplasmic share of the interferon transcripts follows the cytoplasmic share of the
   cell's other transcripts, with little left.
3. The single-gene residual, rescaled to unit variance per gene and pooled over the five samples, gives the
   program clusters back.
4. The raw-ratio procedure on the detection indicator, with one sign per cell (the sign of its lean), gives
   them as well.

Had prediction 2 failed (a program-specific share that repeats), layer 3 would be larger in these cells than
the later analyses found over all cells. It did not fail: beyond the cell baseline the strongly expressing
cells are within 0.15 of zero.

### 1.8 Consequence for a new score

- A score that is a pure ratio or residual keeps layers 2 and 3: the lean, and a part too small to measure in
  one cell.
- A score with a clear signal has to keep a level (layer 1) or be a cell-wide quantity. The nucleus should
  enter as a reference whose weight is estimated from the data, not as a divisor.
- Keeping layer 1 has to be done openly. The raw-ratio score keeps it implicitly, through the rule values and
  the scaling, which is why its clusters look like NCD and are mostly expression.

## 2. Real-data diagnostic check (advisor's plan; run and audited 2026-12-16)

### 2.1 Purpose and scope

Purpose: tissue maps that show at which step the patterns of the raw-ratio analysis fade. The advisor saw
the patterns in the "Interferon" and "Differentiation / stress" labels of that analysis in OC and CC. He
expected patterns under measures 1 and 2 and wanted to see where they diminish from measure 3 on.

- Samples: OC and CC, each on its own; nothing is pooled over samples.
- Cells: the tumor cells with at least one nuclear transcript (155,852 and 212,479), the cell set of the
  raw-ratio and of the module analysis. Unit: the single cell, no pooling of neighbours.
- Categories: "Interferon" and "Differentiation / stress (EMP1, MXD1)" of the raw-ratio annotation (`depth`
  version, the one the advisor looked at).
- The maps are what the advisor asked for. The tables of 2.5 were added in the audit to back the discussion
  (user's approval, 2026-12-16).

Decided by the user (2026-12-16): the genes are those that made the raw-ratio pattern and belong to the
pathway, chosen per sample; measure 3 uses one cytoplasmic share per sample; measure 2 is the log2 ratio L;
the gene-set scores combine the gene-level scores, and both versions of the residual set score are drawn.

### 2.2 Genes (step 0)

A gene qualifies in a sample if:

1. it is a marker shifted to the cytoplasm of the label in the raw-ratio annotation (the 30 such markers of
   `output/1_exploration/ncd/raw_ratio/5_annotation/depth/markers/markers_<label>.csv`);
2. it belongs to the pathway. Interferon: the Interferon response program of the pathway analysis or the
   curated Interferon program of the cytoplasmic analysis. Differentiation / stress: the label has no single
   pathway; a gene counts if it is in the curated Stress response program or in one of the programs p53
   pathway, TNFA signalling via NFKB, Heat shock, Apoptosis, Hypoxia of the pathway analysis;
3. it has at least 0.02 transcripts per tumor cell in the sample.

The qualifying genes are ranked by the strength of the marker in the sample: mean L in the cells of the
label of that sample minus mean L in its other tumor cells. The first eight are the gene set; the first
three are drawn one by one.

Result (genes in the order of their rank; the first three in bold; marker strength in brackets):

| Sample | Category | Cells of the label | Markers: in the pathway, qualifying | Gene set |
|---|---|---|---|---|
| OC | Interferon | 1,144 (0.73 %) | 16, 15 | **IFIT1** (1.26), **MX1** (1.11), **GBP1** (1.08), CXCL10 (0.91), STAT1 (0.70), TNFSF10 (0.68), IFIT2 (0.66), CFB (0.60) |
| OC | Differentiation / stress | 1,672 (1.07 %) | 12, 11 | **EMP1** (0.76), **MXD1** (0.67), **BCL2L1** (0.64), ANXA2 (0.51), GADD45A (0.45), TNIP1 (0.37), SDC4 (0.35), MAPK3 (0.23) |
| CC | Interferon | 2,769 (1.30 %) | 16, 14 | **MX1** (1.18), **GBP1** (1.17), **CXCL10** (1.13), STAT1 (0.85), TNFSF10 (0.82), IRF1 (0.46), TAP1 (0.45), CFB (0.39) |
| CC | Differentiation / stress | 11,295 (5.32 %) | 12, 12 | **EMP1** (1.55), **MXD1** (1.15), **CDKN1A** (1.11), ANXA2 (0.95), BCL2L1 (0.93), TNIP1 (0.56), TNFSF10 (0.49), GADD45A (0.48) |

Notes:

- Left out by the threshold: CXCL9 and HSPB8 in OC; IFIT1 and IFIT2 in CC.
- Qualifying but beyond the first eight: OC Interferon APOL1, TAP1, IRF1, OGFR, ICAM1, CASP7, TRIM25; OC
  Differentiation / stress CDKN1A, ERBB3, TNFSF10; CC Interferon CXCL9, APOL1, CASP7, ICAM1, TRIM25, OGFR; CC
  Differentiation / stress SDC4, HSPB8, ERBB3, MAPK3.
- TMPRSS2 and SH3BGRL2 are leading markers of the Differentiation / stress label but in none of the stress
  programs, so they do not qualify. TNFSF10 is in both gene sets of CC.
- The two categories differ. The interferon genes are detected far more often in the cells of the label than
  elsewhere (IFIT1 in OC: 44 % against 1.2 %; MX1 in CC: 52 % against 16 %). Several Differentiation / stress
  genes are detected about equally often inside and outside the label (OC: BCL2L1 45 % against 41 %, ANXA2
  42 % against 34 %; CC: CDKN1A 74 % against 56 %, ANXA2 70 % against 60 %); their strength as markers comes
  from the direction of the transcripts.

### 2.3 Measures, figures, code and output (steps 1 and 2)

c, n = cytoplasmic and nuclear transcripts of the gene in the cell; t = c + n; d = all cytoplasmic
transcripts of the cell (whole panel); e = c - t * pi and v = t * pi * (1 - pi) for an expected cytoplasmic
share pi.

| # | Measure | One gene (step 1) | Gene set (step 2) |
|---|---|---|---|
| 1 | Cytoplasmic expression | log(1 + 10,000 * c / d), the scale of the cytoplasmic analysis | counts of the genes summed first: log(1 + 10,000 * sum of c / d) |
| 2 | Raw-ratio NCD | L of the raw-ratio analysis: log2(c / n) limited to -3.32 and +3.32; cytoplasm only +3.32; nucleus only -3.32 | plain mean of L over the genes of the set; a gene without transcripts counts as 0 |
| 3 | Residual, no gene baseline | e / sqrt(v) with pi_0, the cytoplasmic share of all transcripts of the tumor cells of the sample (OC 0.4577, CC 0.5452) | weighted by transcripts: sum of e / sqrt(sum of v) (`pooled` score of the module analysis); equal weight: sum of the gene scores over the genes with a transcript / sqrt(their number) (`equal` score) |
| 4 | Residual, gene baseline | the same with pi_g, the cytoplasmic share of the gene in the sample (the score of the gene-baseline task) | as for 3 |
| 5 | Residual, gene and cell baseline | the same with pi_ig = expit(b_g + a_i), b_g = logit(pi_g); a_i = the shift of the cell that makes its residuals sum to zero over the 4972 protein-coding genes (`ncd_module_cell_baseline.md`, section 4) | as for 3 |

- Every measure is 0 in a cell without transcripts of the item. This holds for the residual scores too:
  with t = 0 the observed and the expected count are both 0 and so is the variance, and the score is set
  to 0 under every baseline, also the cell baseline. The residual is more continuous than L only in the
  cells that have transcripts (no fixed +-3.32; under the cell baseline the value of a cell with one
  transcript differs from cell to cell).
- The cell shift of measure 5 is implemented in the map script only (`1_maps.cell_shift`, bisection). It is
  not the cell-baseline task. Median shift -0.08 (OC) and -0.03 (CC); 5 % to 95 % of the cells -0.97 to
  +0.98 and -1.01 to +1.23. 20 and 48 cells have transcripts in one compartment only and no finite shift;
  their score is 0.
- In the text below, 1.1 to 1.5 are the five measures of a gene and 2.1 to 2.5 those of a gene set.

Figures (300 dpi; one point per tumor cell):

- 92 maps: per sample and category 3 genes x 5 measures and the gene set x 8 (2.1, 2.2, and 2.3 to 2.5 in
  the two versions), plus one overview per sample and category with five rows: the three genes, the gene set
  (2.1, 2.2 and the residual scores weighted by transcripts), and the residual scores with equal weight.
- Grey: cells without a transcript of the item (expression map: without a cytoplasmic transcript), drawn
  first. The other cells are drawn on top, the largest absolute value last. The grey cells are the same in
  the four NCD maps of an item. A cell with nuclear transcripts only is grey in the expression map and blue
  in the NCD maps.
- Colours: expression on a sequential scale, 0 to the 0.99 quantile of the non-zero values. NCD measures on a
  diverging scale centred at 0, blue = nuclear, red = cytoplasmic. Limits: L of a gene -3.32 to +3.32; the
  mean of L of a gene set its own symmetric limit (1.2 to 2.1); the residual scores of an item share one
  symmetric limit (genes 1.8 to 2.6, gene sets 2.1 to 2.8; the 0.99 quantile of the absolute values).
- How to read them: because the largest values are drawn last and points overlap, a dense region shows its
  extreme cells. The maps show where an item has transcripts and how strong the colours are. They do not
  show reliably whether the cells of a dense region share a direction; 2.5 gives numbers for that.

Code in `code/1_exploration/2_ncd/diagnostic/`, each script run locally from that folder:

| Script | Step | Time | Output folder |
|---|---|---|---|
| `0_genes.py` | 0: gene lists | 1 min | `0_genes/` |
| `1_maps.py` | 1 and 2: maps | 2 min | `1_maps/` |
| `2_checks.py` | checks of 2.5 (own code, does not import the map script) | 1.5 min | `2_checks/` |

```
output/1_exploration/ncd/diagnostic/
  0_genes/
    candidates.csv           per sample, category and marker gene: marker rank, gene sets of the pathway,
                             transcripts per cell, detection in and outside the label, marker strength in
                             the sample, qualifies, rank, selected, drawn singly
    gene_sets.csv            the selected genes per sample and category
    summary.txt
  1_maps/
    summary.txt              settings, pi_0 and cell shift per sample, the gene sets in the cells
    limits.csv               per item (gene or gene set) and measure: colour limits, mean and SD on the
                             detected cells
    <sample>/                OC, CC
      <category>/            interferon, differentiation_stress
        overview.png
        genes/<GENE>/        the three genes
          1_cytoplasmic_expression.png
          2_raw_ratio.png
          3_residual_no_baseline.png
          4_residual_gene_baseline.png
          5_residual_gene_cell_baseline.png
        gene_set/
          1_cytoplasmic_expression.png
          2_raw_ratio.png
          3_residual_no_baseline_weighted.png
          3_residual_no_baseline_equal.png
          4_residual_gene_baseline_weighted.png
          4_residual_gene_baseline_equal.png
          5_residual_gene_cell_baseline_weighted.png
          5_residual_gene_cell_baseline_equal.png
  2_checks/
    recomputation.csv        every measure recomputed with own code, against limits.csv
    spatial_structure.csv    neighbour correlations per item and measure, data and control
    by_transcripts.csv       gene-set score by the number of transcripts of the set in the cell
    label_inside_outside.csv detection and mean score inside and outside the raw-ratio label
    summary.txt
```

### 2.4 Observations in the maps

Read from the four overviews and two single maps (the single maps are the panels of the overviews at full
size). Means are over the cells with a transcript of the item (`limits.csv`).

**Single genes (1.1 to 1.5).**

- The coloured cells are the same under all five measures: the cells that have the gene. The interferon
  genes of OC mark one compact patch at the left of the section (IFIT1 almost only there; MX1 and GBP1 there
  and, weaker, across the tumor). The interferon genes of CC mark the tumor nests at the upper left (MX1,
  CXCL10; GBP1 less so). EMP1 and MXD1 of CC are expressed in parts of most nests; CDKN1A in 57 % of the
  cells, everywhere.
- The colours change. Under 1.2 a cell is deep red or deep blue (one transcript gives +3.32 or -3.32).
  Under 1.3 to 1.5 the same cells are a mix of moderate red and blue. The mean goes to about zero from 1.4
  on, the SD stays near 1 (CC MX1: +0.44 under 1.2, then +0.06, -0.01, +0.01; CC EMP1: +0.66, then +0.17,
  -0.03, -0.13).
- 1.3 against 1.4: the gene baseline moves all cells of a gene by the same amount. Genes that are more
  cytoplasmic than the sample (CDKN1A, EMP1, MXD1 in CC: pi_g 0.61 to 0.63 against pi_0 0.55) look mostly
  red under 1.3 and balanced under 1.4.
- Regions, and 1.5: in CC, under 1.3 and 1.4, the nests at the far upper left are mostly blue and other
  nests mostly red (MX1, CDKN1A). Under 1.5 the regions look alike.
- OC, Differentiation / stress: no compact patch. EMP1 and MXD1 are sparse (4.3 % and 2.1 % of the cells)
  with a regional pattern; BCL2L1 is in 41 % of the cells, everywhere.

**Gene sets (2.1 to 2.5).** The sets have transcripts in 42 % (OC Interferon), 79 % (OC Differentiation /
stress), 51 % (CC Interferon) and 89 % (CC Differentiation / stress) of the cells; of these cells 61 %,
31 %, 46 % and 17 % have a single transcript of the set.

- 2.1 and 2.2 show the pattern. Under 2.2 the interferon patch of OC and the interferon nests of CC are red
  on a pale background.
- From 2.3 on the contrast between the pattern and the rest is lost: the whole tumor is coloured at full
  strength. The reason is in the scores. Under 2.2 a cell with one transcript of the set has an absolute
  value of 3.32 / 8 = 0.42, and the value grows with the number of genes detected. Under 2.3 one transcript
  already gives an absolute value of about 1 (SD 1.0 in the cells with one transcript). With more
  transcripts the spread grows only moderately: in the cells with ten or more it is 1.3 to 1.9 with the
  gene baseline and 1.1 to 1.2 with gene and cell baseline (2.5 c). The background rises; the patch does
  not get weaker.
- The patterns do not vanish. The interferon patch of OC stays visible under 2.3 to 2.5 as a spot of
  stronger colours; at full size under 2.5 it holds deep red and deep blue cells side by side. The
  interferon nests of CC look mostly red under 2.3 and 2.4 and less so under 2.5.
- 2.3 against 2.4: CC Differentiation / stress is mostly red under 2.3 (mean +0.25) and balanced under 2.4
  (-0.05).
- 2.4 against 2.5: in CC the far upper-left nests are mostly blue and other regions mostly red under 2.3
  and 2.4, for both categories; under 2.5 the regions look alike.
- The two versions of the residual set score give the same picture (means and SDs differ by at most 0.03).
- Differentiation / stress has no bounded pattern at set level: the set is detected almost everywhere, and
  in CC 2.2 is red across the tumor.

### 2.5 Checks behind the reading (`2_checks.py`)

Added in the audit; tables in `2_checks/`.

- **Recomputation.** All 92 item-by-measure rows of `limits.csv` are reproduced by code that shares nothing
  with the map script (the cell shift by Newton steps): largest difference 1e-13.
- **Neighbour correlation**: the correlation over cells between a value and its mean over the 10 nearest
  tumor cells; "among the detected cells" uses the cells with a transcript of the item and their 10 nearest
  such cells. A value without spatial pattern gives 0.
- **Control**: the same cells and transcripts, with the compartment of every transcript of the item drawn at
  random with the share of its gene. Detection is unchanged; any pattern of direction is removed. The
  control is not given for measure 5, whose cell shift is fitted on the data.

**(a) The place of a pattern is the detection of the gene.**

| Gene | Detecting cells with one transcript | Neighbour correlation: detection (yes / no) | Expression 1.1, data | Expression 1.1, control |
|---|---|---|---|---|
| OC IFIT1 | 61 % | 0.60 | 0.67 | 0.62 |
| OC MX1 | 70 % | 0.43 | 0.56 | 0.54 |
| OC GBP1 | 78 % | 0.24 | 0.27 | 0.24 |
| OC EMP1 | 89 % | 0.09 | 0.07 | 0.04 |
| OC MXD1 | 91 % | 0.01 | 0.01 | 0.01 |
| OC BCL2L1 | 64 % | 0.14 | 0.08 | 0.07 |
| CC MX1 | 68 % | 0.42 | 0.36 | 0.36 |
| CC GBP1 | 81 % | 0.18 | 0.14 | 0.13 |
| CC CXCL10 | 57 % | 0.50 | 0.51 | 0.50 |
| CC EMP1 | 59 % | 0.42 | 0.44 | 0.42 |
| CC MXD1 | 64 % | 0.36 | 0.33 | 0.31 |
| CC CDKN1A | 40 % | 0.38 | 0.39 | 0.37 |

The genes with a visible pattern are those whose detection is spatially structured. The expression map is
nearly the same when the compartments are drawn at random.

**(b) The direction has a weak spatial structure, and the cell baseline removes most of it.** Neighbour
correlation of the signed score among the detected cells:

| Item | 1.2 / 2.2 | 1.3 / 2.3 | 1.4 / 2.4 | 1.5 / 2.5 |
|---|---|---|---|---|
| OC IFIT1 | 0.16 | 0.24 | 0.17 | 0.08 |
| OC MX1 | 0.03 | 0.08 | 0.05 | 0.01 |
| OC GBP1 | 0.07 | 0.09 | 0.08 | 0.05 |
| OC EMP1, MXD1, BCL2L1 | 0.05, 0.02, 0.01 | 0.05, 0.03, 0.02 | 0.05, 0.03, 0.02 | 0.04, 0.02, 0.01 |
| CC MX1 | 0.07 | 0.08 | 0.08 | 0.02 |
| CC GBP1 | 0.03 | 0.03 | 0.03 | 0.00 |
| CC CXCL10 | 0.04 | 0.06 | 0.05 | 0.02 |
| CC EMP1 | 0.06 | 0.10 | 0.08 | 0.02 |
| CC MXD1 | 0.05 | 0.07 | 0.06 | 0.02 |
| CC CDKN1A | 0.07 | 0.11 | 0.10 | 0.02 |
| Gene set, OC Interferon | 0.06 | 0.09 | 0.05 | 0.01 |
| Gene set, OC Differentiation / stress | 0.03 | 0.04 | 0.03 | 0.00 |
| Gene set, CC Interferon | 0.10 | 0.10 | 0.09 | 0.02 |
| Gene set, CC Differentiation / stress | 0.19 | 0.19 | 0.16 | 0.02 |

Gene sets: weighted version. Control, measures 2 to 4: -0.03 to +0.04 for every item. For comparison, the
detection of these genes reaches 0.6.

**(c) Cells that express a set strongly lean to the cytoplasm as whole cells.** Cells grouped by the number
of transcripts of the set, compartment ignored; gene-set score weighted by transcripts.

| Sample, category | Transcripts of the set | Cells | Mean score, gene baseline | Mean score, gene + cell baseline | Mean cell shift |
|---|---|---|---|---|---|
| OC Interferon | 1 | 40,026 | -0.03 | -0.01 | -0.04 |
| | 10 or more | 1,398 | +0.31 | +0.02 | +0.10 |
| OC Differentiation / stress | 1 | 37,681 | -0.05 | -0.00 | -0.09 |
| | 10 or more | 1,944 | +0.24 | -0.04 | +0.18 |
| CC Interferon | 1 | 50,088 | +0.01 | +0.02 | +0.01 |
| | 10 or more | 3,099 | +0.19 | +0.09 | +0.09 |
| CC Differentiation / stress | 1 | 31,941 | -0.09 | -0.03 | -0.09 |
| | 10 or more | 25,653 | +0.22 | -0.15 | +0.26 |

With the gene baseline the SD of the score in the cells with 10 or more transcripts is 1.3 to 1.9 (1 under
the model); with gene and cell baseline 1.1 to 1.2. The groups in between are in `by_transcripts.csv`.

**(d) The size of the set score and the number of transcripts.** Correlation of the absolute score with the
number of transcripts of the set, on the detected cells: 2.1 0.27 to 0.39; 2.2 0.20 to 0.32; 2.3 0.06 to
0.32; 2.4 0.03 to 0.24; 2.5 -0.05 to +0.01.

**(e) Inside the raw-ratio label** the gene-set score is positive under every measure (2.5: OC Interferon
+1.05 against -0.05 outside; CC Interferon +0.89 against -0.01; CC Differentiation / stress +0.36 against
-0.12). This is not evidence for a direction: the label was formed from cells in which these genes are
cytoplasmic. The cells of the labels have 3.1 to 11.4 transcripts of the set (outside 0.9 to 4.4) and a mean
cell shift of +0.12 to +0.77 (outside about 0).

### 2.6 Discussion

**Why the per-gene pattern is preserved under every score.**

- Every score is 0 in a cell without a transcript of the gene, and 40 to 91 % of the detecting cells have
  one transcript, for which a score takes one of two values per gene.
- A map with grey for 0 therefore shows, before anything else, which cells have the gene. That is the same
  set of cells under all five measures by construction.
- The baselines change the two values (and so the colours), not the cells. No definition of a per-cell,
  per-gene score that is 0 without transcripts could make this pattern disappear from such a map.
- The numbers agree: the genes with a visible pattern are the genes whose detection is spatially structured
  (2.5 a).

**Why the same scores gave no such pattern in the earlier analyses.** The scores are the same; the way they
were read differs.

- Those analyses did not look at one gene with the empty cells in grey. They used the value of the score, in
  a clustering or a correlation.
- Gene groups: the program score has variance 1 under the model, whatever the number of transcripts. A cell
  with many transcripts of the program gets a score of about the same size as a cell with one (2.5 d: the
  link of the size of the score to the number of transcripts is 0.2 to 0.4 under 2.1 and 2.2, 0.03 to 0.24
  with the gene baseline, and about 0 under 2.5). The gene-set
  maps show this as the loss of contrast from 2.3 on. This is the step asked for by the advisor: the signal
  diminishes between 2.2 and 2.3, before any baseline.
- Single genes as features (`genes` set of the gene-baseline task): "transcript or no transcript" of a gene
  carries no sign, and for a rarely detected gene it is a small part of the variance of the unscaled
  residuals. The raw-ratio analysis rescaled every gene to unit variance, which turns the detection of a
  rare gene into a large value; that is how its clustering found the program cells (section 1.3).
- So the per-gene maps and the earlier results do not contradict each other. A map shows detection to the
  eye. A clustering on the residual scores does not see it, because the scores were built not to carry the
  amount of expression.

**What the colours of the gene-set maps show.** A gene-set map has fewer grey cells than a gene map, and
colour differences remain among the coloured cells. They are not detection alone.

- Grey against coloured still matters: a set has transcripts in 42 % (OC Interferon), 51 % (CC Interferon),
  79 % and 89 % (Differentiation / stress, OC and CC) of the cells, not in almost all.
- Intensity follows the amount of expression. Under 2.2 the absolute score grows with the number of
  transcripts of the set (0.20 to 0.32, 2.5 d). With the gene baseline the spread of the score still grows
  (SD 1.0 at one transcript, 1.3 to 1.9 at ten or more), and the largest values are drawn last, so a region
  that expresses the set strongly looks more saturated.
- Direction (red against blue) is a real pattern of the compartments, not expression: neighbour correlation
  of the signed set score among the detected cells 0.03 to 0.19 under 2.2 to 2.4, about 0 in the control
  (2.5 b); strongest in CC Differentiation / stress.
- That direction is the cell-wide lean (2.5 c): the cells with ten or more transcripts of a set lean to the
  cytoplasm as whole cells, and with the cell baseline their excess and the spatial structure go to about
  zero (neighbour correlation 0.00 to 0.02 under 2.5).
- The link to expression is therefore indirect at set level: the cells that express the program strongly
  are the cells that lean to the cytoplasm. A colour pattern still seen under 2.5 is mostly grey against
  coloured plus the drawing order; the one small remainder is CC Interferon (+0.09).

**Does the preserved per-gene pattern show that the NCD score works?** No. It shows expression.

- The place of every pattern is the detection of the gene, and the expression map is nearly unchanged when
  the compartments are drawn at random (2.5 a). The raw-ratio map 1.2 shows these same cells in two colours.
- What the compartments add is the direction. Its spatial structure is real (above the control) and weak:
  0.01 to 0.24 under measures 2 to 4, against up to 0.6 for detection (2.5 b).
- Most of that structure is the cell-wide lean. Cells that express a set strongly are more cytoplasmic as
  whole cells (2.5 c: mean cell shift +0.09 to +0.26). With the gene baseline alone their set score is +0.19
  to +0.31; with the cell baseline it is +0.02, -0.04, +0.09 and -0.15, and the spatial structure of the
  direction falls to 0.00 to 0.02 in CC and for all gene sets.
- A program-specific direction beyond the lean is therefore small in these genes. The largest remainders:
  IFIT1 in OC (neighbour correlation 0.08 under 1.5), GBP1 in OC (0.05), and the strongly expressing
  interferon cells of CC (+0.09). In CC Differentiation / stress the strongly expressing cells are slightly
  less cytoplasmic than their cell shift predicts (-0.15).
- Feasibility: the maps do not show that any of the four NCD definitions carries a program-specific signal
  in single cells. They show (i) expression, which every definition displays through its zeros, and (ii) the
  cell-wide lean, which is real, spatially organised and removed by the cell baseline. Whether the lean of
  these cells is biology (for example cells with more cytoplasm, or a real shift of all mRNAs) or cell
  geometry is the open question of the module analysis (`ncd_module_gene_baseline.md`, section 14); these
  maps do not answer it.

**Limits.**

- Two samples, two categories, eight genes each, chosen as the strongest markers of the raw-ratio labels.
- The labels come from the pooled five-sample clustering; comparisons inside against outside a label are
  biased (2.5 e) and are not used as evidence.
- The control is not available for measure 5.
- A mean near zero does not exclude shifts of opposite sign in subgroups of cells.
- The maps were read by eye from the four overviews and two single maps; the other single maps are the
  same panels at full size and were not opened one by one. The statements on direction rest on the tables
  of 2.5, not on the maps.

### 2.7 Conclusion for the advisor's question

- At gene level the pattern does not fade under any of the five measures, because it is the pattern of which
  cells express the gene.
- At gene-set level the pattern is clear under expression and under the mean of the raw ratio, and loses
  its contrast with the first residual score (2.2 to 2.3). The cause is the scaling of the residual to
  variance 1, which stops the score from growing with the number of transcripts. It is not the gene
  baseline.
- The gene baseline (3 to 4) recentres each gene and changes little else. The cell baseline (4 to 5) removes
  the regional direction, which is the cell-wide lean.
- This agrees with the diagnosis of section 1: the raw-ratio patterns are expression split by the lean.
  Prediction 2 of 1.7 holds in these data (2.5 c), so the diagnosis is not revised.

## 3. Last diagnostic step: embedding and subtyping on the raw ratio of gene sets

State (2026-12-20): scripts written and tested locally on a subsample; the embedding waits for the run on
HGCC (user); annotation not started. No result yet.

### 3.1 Purpose and decisions

Two analyses used the ratio c / n. The raw-ratio analysis embedded and subtyped it on single genes (500
genes, five samples pooled). The pathway analysis grouped it by gene programs and correlated it with
stress, without embedding or subtyping. This step is the missing combination: embedding and subtyping of
the tumor cells on the ratio grouped by gene programs. It closes the diagnostic work.

Decided by the user (2026-12-20):

- Score: the counts of a program's genes are summed first, then the raw-ratio score of the (cell,
  program) pair. Single cells; no pooling over neighbouring cells.
- The five samples pooled, as in the raw-ratio analysis.
- Both per-sample corrections, `zscore` and `depth`, as parallel approaches.
- No comparison with earlier labels (neither the raw-ratio labels nor the cytoplasmic substates).
- Embedding on HGCC; subtyping and annotation local, with the audit.

### 3.2 Score and procedure

- Cells: the tumor cells with at least one nuclear transcript of BC, OC, CC, LC and Prostate (97,480,
  155,852, 212,479, 43,054 and 87,524; 596,389 in all), the cells of the raw-ratio analysis.
- Features: the 46 primary programs of the pathway analysis (`pathway/0_programs/programs.gmt`; its
  step 0). They come from the whole panel, not from the 500 target genes of the raw-ratio analysis: a
  program is a set of MSigDB gene sets (hallmark, GO, Reactome) or a curated list, restricted to the 4972
  protein-coding panel genes. No gene filter and no selection by NCD is applied.
  - 35 to 187 panel genes per program (median 94); 2251 panel genes are in at least one program, 1115 in
    two or more. A gene in several programs counts in each.
  - 354 of the 500 raw-ratio target genes are in at least one program (5 to 37 per program, median 18);
    the other 146 do not enter this step.
- Score of program p in cell i: C and N = cytoplasmic and nuclear transcripts of the cell summed over the
  genes of p; L = log2(C / N) limited to -3.32 and +3.32; cytoplasm only +3.32; nucleus only -3.32; no
  transcript 0 (`ncd_ratio_utils.raw_log_ratio`, cap 10). The cell-wide lean stays in.
- Share of the (cell, program) pairs by kind:

| Sample | No transcript (L = 0) | One compartment only (L = +-3.32) | Both compartments |
|---|---|---|---|
| BC | 3.2 % | 17.4 % | 79.4 % |
| OC | 0.8 % | 8.9 % | 90.3 % |
| CC | 5.9 % | 23.9 % | 70.1 % |
| LC | 0.3 % | 3.7 % | 96.0 % |
| Prostate | 5.6 % | 19.7 % | 74.7 % |

**Embedding (`3_embedding.py`).** One task per correction and run: 2 x 4 = 8 tasks. The procedure and
the parameters are those of step 4R of the raw-ratio analysis (`ncd_raw_ratio_exploration.md`, 6.1), with
the 46 programs in place of the 500 genes.

1. Counts of the run, per sample, on the (cell, gene) pairs of the 2251 program genes, before the genes
   are summed:
   - `data`: the observed counts.
   - `null`: one draw of the count-preserving null. Every pair keeps its total c + n; the cytoplasmic
     count is drawn as Binomial(c + n, p_g), with p_g the cytoplasmic share of the gene over the cells of
     the sample. It keeps which cells have which transcripts and removes every pattern of the compartment
     beyond the share of the gene, the cell-wide lean included.
   - `half_a`, `half_b`: every transcript goes to half A with probability 0.5 (cytoplasmic and nuclear
     counts of a pair split by Binomial(count, 0.5)), the rest to half B. The two runs use the same split,
     so the halves sum to the data and are independent given the cell.
   - The random draws depend on the sample and the run only, so both corrections see the same null and
     the same halves (seed 0).
2. C and N per cell and program (sum over the genes of the program), then L.
3. Cell covariates, always of the observed cell: depth (all transcripts of the cell over the 4972 coding
   genes), log10(depth + 1), nuclear share of these transcripts, nucleus area / cell area, cell area,
   coordinates. One covariate is of the run: the number of programs with a transcript.
4. Correction within the sample, per program (`ncd_ratio_utils.correct_within_sample`):
   - `zscore`: L minus its mean over the cells of the sample, divided by its SD (ddof 1).
   - `depth`: L minus its mean, then the residual of the least-squares regression on log10(depth + 1),
     then divided by the SD of the residual.
   - Both: clipped at -10 and +10. A cell without a transcript of the program has L = 0 and takes part
     like every other cell.
5. Pooled: the five corrected matrices stacked (596,389 cells x 46 programs).
   - PCA: 45 components (arpack; scanpy centres the columns).
   - Neighbour graph: 30 neighbours on the first 30 PCs.
   - UMAP: scanpy defaults, for `data` and `null` only.
   - Clustering: Louvain on the neighbour graph at resolutions 0.5, 0.8, 1.0, 1.2 and 1.5 (Leiden if the
     louvain package is missing; the method is written to `summary.txt`).
6. Checks written with every task:
   - Spearman of PC1 to PC10 with the five covariates, pooled and per sample.
   - Sample effect: share of the variance of each PC between the samples; share of a cell's graph
     neighbours from its own sample against the sample's share of the cells.
   - The correction after clipping: share of clipped scores, mean, SD and slope on depth per program.
7. Cluster tables at every resolution: cells per sample and median covariates per cluster; per cluster
   and program the mean corrected score, the mean L, the share of cells with a transcript, the share with
   both compartments and the mean number of transcripts.

**Annotation (local, `4_annotation.py`; planned, not written yet).** Both corrections go through the same
steps:

1. Checks of the pulled tasks; description of the embedding (data against null, PCs against the
   covariates, sample effect).
2. Resolution sweep: clusters, ARI of the two halves, best Jaccard of each cluster with the halves and
   with the null, Cramér's V with sample, tissue-neighbour ratio, share of the variance of the nuclear
   share between the clusters. Initial run, audit, resolution written into `CONFIG`.
3. Cluster table: size, samples, covariates; per program the mean corrected score, the mean L, the share
   of cells with a transcript and the mean number of transcripts (amount against direction). General lean
   of a cluster = median over the programs; specific shift = mean minus lean; uniform shift share U.
4. Labels: automatic rule (level of the lean if U is at least 0.4; otherwise the programs with the largest
   specific shift and their direction; otherwise "Unmarked"), then the audit with manual labels in
   `CONFIG`. Lean-driven substates are labelled as such.
5. Figures (300 dpi): UMAP by cluster, label, sample and covariates, UMAP of the null, heat maps label x
   program, sample composition, tissue maps of the labels in the five samples, box plots of the
   covariates. The two corrections side by side: ARI and cross-table of the labels.

### 3.3 Code, commands and output

Code in `code/1_exploration/2_ncd/diagnostic/`:

| Script | Where | Content |
|---|---|---|
| `set_utils.py` | | programs, pooled counts of a sample for a run, score, correction; used by both scripts |
| `3_embedding.py` + `3_embedding.sh` | HGCC, SLURM array 0-7 (16 CPUs, 64 GB) | the embedding tasks; task ids 0 to 3 `zscore`, 4 to 7 `depth`, each data, null, half_a, half_b |
| `4_annotation.py` | local | not written yet |

Commands of the embedding:

| | Where | Command |
|---|---|---|
| 1 | local, repo root | `make push` |
| 2 | HGCC | `cd ~/hulab/projects/AIVC && git pull` |
| 3 | local, repo root | `make ncd-module-push-dry` ; `make ncd-module-push` (sends `programs.gmt`) |
| 4 | HGCC | `cd code/1_exploration/2_ncd/diagnostic && mkdir -p logs && sbatch 3_embedding.sh` |
| 5 | HGCC | `squeue -u $USER` ; `python3 3_embedding.py --status` (after `conda activate preprocessing-env`) |
| 6 | HGCC, a failed task | `sbatch --array=<ids> 3_embedding.sh` (complete tasks are skipped) |
| 7 | local, repo root | `make ncd-diagnostic-pull-dry` ; `make ncd-diagnostic-pull` |

```
output/1_exploration/ncd/diagnostic/
  3_embedding/<correction>/<run>/     zscore, depth x data, null, half_a, half_b
    cells.csv.gz                 per cell: sample, id, coordinates, areas, depth, nuclear share, programs
                                 with a transcript, UMAP, cluster at each resolution
    pca.npy, pca_variance.csv
    program_scaling.csv          per sample and program: mean and SD of L, slope on depth, share of cells
                                 with a transcript and with both compartments, mean transcripts
    cluster_program_means.csv.gz per resolution, cluster and program: mean corrected score, mean L, share
                                 of cells with a transcript and with both compartments, mean transcripts
    cluster_sizes.csv, checks.csv, connectivities.npz (data only), summary.txt
  4_annotation/                  (planned) <correction>/clustering|annotation|spatial|characteristics/,
                                 comparison/, summary.txt
```

### 3.4 Checks of the implementation (local, 2026-12-20)

- All 8 tasks run to the end on a subsample of 4,000 cells per sample (`--all --quick`).
- C and N of BC, OC and CC equal the pooled counts stored by the pathway analysis
  (`pathway/1_coverage/<sample>/program_counts.npz`) for all 46 programs.
- L is 0 exactly where the program has no transcript, +3.32 or -3.32 where it has one compartment only,
  and the limited log2(C / N) otherwise, in all five samples.
- OC: the two halves sum to the data; the null keeps C + N of every pair and changes C. After the
  correction and before clipping every program has mean 0 and SD 1; under `depth` the slope on depth is 0.
- Audit of the scripts (2026-12-20): `set_utils.py`, `3_embedding.py` and `3_embedding.sh` read line by
  line; no error. Two cleanups without effect on the results: the columns of `program_scaling.csv` are
  named `mean_L` and `sd_L`, and a covariate that is constant over the cells gives a missing correlation
  and no warning. For three tasks of the subsample run (`depth` data, `zscore` null, `depth` half B) the
  cluster means of the four quantities were recomputed with separate code from the cell table; they agree
  with the written tables to the precision of the files (relative difference at most 4e-5).

### 3.5 Results

Not available yet.

## 4. Open points

- Section 3: the embedding has to be run on HGCC (user), then the annotation and its audit.
- The diagnostic check of section 2 is complete and audited. What follows from it is the advisor's decision
  (the user reports back).
- Predictions 3 and 4 of 1.7 are not tested.
- Whether the cell-wide lean of the strongly expressing cells is biology or cell geometry is open
  (`ncd_module_gene_baseline.md`, section 14).
- The cell-baseline task of the NCD module analysis and the frameworks F1 to F3 of
  `subcellular_framework_brainstorm.md` are not pursued for now (advisor, 2026-12-16).

## Log

- 2026-12-16: the advisor wants neither a new framework nor the cell-baseline task for now; he asks why the
  patterns of the raw-ratio analysis are not recovered after pooling genes and after the gene baseline. A
  diagnosis was written (explanation from the existing results, the user's three hypotheses, predictions),
  first inside `subcellular_framework_brainstorm.md`; it covers every analysis after the raw ratio (table
  in 1.4).
- 2026-12-16: the advisor's real-data diagnostic check recorded as section 2 (plan only): OC and CC, the
  Interferon and Differentiation / stress categories, five measures per gene and per gene set. User's
  decisions: genes per sample from the raw-ratio markers that belong to the pathway; one cytoplasmic share
  per sample for measure 1.3; L for measure 1.2; set scores from the gene-level scores, both versions of the
  residual set score.
- 2026-12-16: the diagnostic check implemented and run: gene lists (`0_genes.py`), 92 maps and 4 overviews
  (`1_maps.py`).
- 2026-12-16: audit of the diagnostic check. Code: no error; three cleanups without effect (all tables and
  all 96 figures identical after the rerun). `2_checks.py` added: independent recomputation (largest
  difference 1e-13) and the tables behind the discussion. Section 2 rewritten (observations, checks,
  discussion, conclusion). Conclusion: the per-gene pattern is expression; the direction adds a weak
  spatial structure that is mostly the cell-wide lean; the gene-set signal fades with the scaling of the
  residual to variance 1.
- 2026-12-16: two clarifications added after the user's questions: cells without a transcript are 0 (grey)
  under every residual score (2.3); what the colours of the gene-set maps show (2.6: intensity from the
  amount of expression, direction from the cell-wide lean). One statement corrected: the SD of the
  residual set score is 1.0 at one transcript and grows to 1.3 to 1.9 at ten or more with the gene
  baseline (2.4, 2.6).
- 2026-12-16: split from `subcellular_framework_brainstorm.md` into this document (user). Content of
  sections 1 and 2 unchanged; the scripts and their summaries now cite this document.
- 2026-12-20: last diagnostic step added as section 3 (user): embedding and subtyping of the tumor cells
  on the raw ratio grouped by the 46 primary programs (counts summed per program, then L), single cells,
  five samples pooled, both corrections, no comparison with earlier labels. `set_utils.py`,
  `3_embedding.py` and `3_embedding.sh` written and checked locally; Makefile targets
  `ncd-diagnostic-pull(-dry)` added. The run on HGCC and the annotation are pending. Open points are now
  section 4.
- 2026-12-20: scripts of section 3 audited (no error, two cleanups without effect); 3.2 extended to the
  full procedure of the embedding; stated that the 46 programs come from the whole panel (2251 genes), not
  from the 500 target genes (354 of them are in a program).
