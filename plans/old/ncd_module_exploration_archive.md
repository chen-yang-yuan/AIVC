# Nucleocytoplasmic discordance (NCD) of data-driven gene modules, within each sample: plan

**ARCHIVE (2026-12-04): technical record of the first version (steps 0 and 1a); superseded by `ncd_module_gene_baseline.md` and `ncd_module_cell_baseline.md`. Not updated any more.**

Status (2026-12-02): step 0 (gene baselines and gene-level residuals at rung 0) is implemented, run and audited
twice; procedure in 8.1, results in 13.1. Step 1 is split in two (section 5). Step 1a (is there module structure
in the gene-level NCD; procedure in 8.3) is implemented, audited (2026-12-02), run in full on HGCC (job 5098595, nine
tasks; task 6 rerun after a start-up failure of conda, 8.3) and assembled and reviewed locally (2026-12-02; results
in 13.2). Answer: there is shared structure beyond the lean in BC and OC, little in CC; few components are both
reproducible and beyond the nulls (BC 2 to 3, OC 1, CC 0 to 1). Step 1b (the modules) is not started and waits for the review of 1a. No module is found yet and no stress score is read.

Maintenance rule: the sections hold the latest status and decisions only. Text that is superseded is deleted
from the sections; the history is in the Log.

Where to find what: purpose in 1, samples and cells in 2, the NCD score in 3, the adjustment ladder in 4, gene
modules in 5, stress sources in 6, the design of the correlation in 7, steps, code and output in 8, figures in
9, risks in 10, decisions in 11, open points in 12, results in 13, Log at the end.

Relation to the other NCD documents:

- `ncd_pathway_exploration.md` is the analysis this one revises: 50 curated gene programs, the NCD of a program
  from counts pooled over its genes, correlated with stress within BC, OC and CC. It is complete (steps 0 to 3)
  and stays as it is. Its code, output and results are not changed by this analysis. "Old" in this document
  refers to it.
- `ncd_raw_ratio_exploration.md` and `ncd_pseudo_ratio_exploration.md` are final and not used here.
- `ncd_exploration_stale_residual_model.md` is the stale residual model. This analysis uses the same binomial
  model for the split of a gene's transcripts, but not its per-cell scale (section 4).

## 1. Purpose

The advisor's comments on the pathway-level analysis (2026-11-29):

1. Gene expression magnitude. Summing raw counts over a pathway lets one highly expressed gene drive the score.
2. Baseline partitioning. Every gene has its own baseline split between nucleus and cytoplasm; the score should
   be relative to it.
3. Direction. Genes of one pathway can shift in opposite directions, and the sum cancels the signal.

His proposal:

- Points 1 and 2: model the NCD per gene. For each gene compute its overall NCD (baseline) and its residual in
  each cell; aggregate the residuals over the genes of a set.
- Point 3: pathways group genes by function, not by post-transcriptional behaviour. Find modules of genes that
  shift together with a data-driven method such as NMF, then test each module for pathway enrichment.
- Adjustments: define the NCD within a statistical framework, with a rationale for every adjustment. Start with
  a minimal set and add the others one at a time to see how each affects the signal, because too many
  adjustments can remove true signal. "The key is always, see the signal first."

The advisor's comments are a big picture, not a specification (user). The framework of the old analysis stays:
within one sample, an NCD score per gene set and cell is correlated with each stress source, and pairs shared by
the three samples are sought. Two parts change: how the gene sets are defined (data-driven modules) and how the
score is computed (gene-level baseline and residual).

Question: within one sample, do genes form modules whose nucleocytoplasmic balance shifts together, what are
these modules, and does the balance of a module follow a stress source?

## 2. Samples and cells

As in the old analysis:

- Samples: `Xenium_5K_BC`, `Xenium_5K_OC`, `Xenium_5K_CC`. Every step runs per sample. Nothing is pooled or
  standardised across samples.
- Cells: tumor cells with at least one nuclear transcript (`ncd_ratio_utils.load_counts`): BC 97,480, OC
  155,852, CC 212,479.
- Genes: the 4972 protein-coding panel genes. The baselines and the all-gene component use all of them. The
  module search uses a pre-filter by abundance: the genes with at least 0.03 transcripts per cell in the sample
  (2209 / 2512 / 1613 genes in BC / OC / CC; 1319 in all three; user, 2026-11-29), with 0.02 and 0.05 as checks.
  The filter uses the abundance only, not the NCD and not stress. A gene below it cannot be in a module.
- Counts: `data/<sample>/processed_data/{cytoplasmic,nuclear}_expression_matrix.npz`, all decoded transcripts.
- No clustering of cells and no subtyping.

## 3. NCD score

Notation, within one sample: cell i, gene g; c = cytoplasmic count, n = nuclear count, t = c + n.

### 3.1 Model

- c_ig given t_ig is Binomial(t_ig, p_ig). The logit of p_ig is the log of the expected ratio c / n.
- The NCD of a gene in a cell is the log odds ratio: the observed ratio c / n relative to the expected ratio.
  The score therefore remains a ratio score. It is a ratio relative to a baseline, not the plain ratio.
- Depth. The model conditions on t, so the depth of a cell and the abundance of a gene do not move the
  expected score. They set its precision only. No depth term is needed, as for the plain ratio.
- It is a residual score at every rung of section 4, as the advisor proposes: observed minus expected. At rung 0
  the expected split of a gene comes from the gene alone. At rung 1 it is the same residual, and the expected
  split comes from the gene and the cell. The log odds ratio is the residual put on a ratio scale (3.2).
- A pair without transcripts (t = 0) carries no information. It has residual 0 and variance 0, so no rule value
  exists (the earlier analyses needed the values 0, 1 and 10 for such pairs).

### 3.2 Gene-level quantities

With the expected fraction pi_ig = expit of the expected log ratio (section 4):

- residual e_ig = c_ig - t_ig pi_ig (observed minus expected cytoplasmic count);
- variance v_ig = t_ig pi_ig (1 - pi_ig).

Both are additive, so the quantities of a unit (a neighbourhood, or one cell) are sums over its cells. Two forms
of the gene-level NCD of a unit:

| Form | Definition | Property |
|---|---|---|
| Effect size, delta | sum of e / sum of v | one-step estimate of the log odds ratio; ratio-like; its scale does not depend on the number of transcripts, its noise does |
| Test statistic, z | sum of e / sqrt(sum of v) | variance 1 under the model; grows with the number of transcripts for the same shift |

Both are the NCD of one gene in one unit, from the same residual. Their roles (user, 2026-11-29):

- delta is the NCD itself on a ratio scale. It is the reported gene-level quantity, and the module score that is
  correlated with stress is an aggregate of delta (3.3).
- z is the input of the module search only (section 5). It has a value in every unit (0 where the unit has no
  transcript of the gene) and the same noise for every gene and unit, which a factorisation needs. delta has no
  value where the unit has no transcript of the gene: for a typical gene of the search in 16 to 35 % of the
  20-cell units and in more than 90 % of the single cells (13.1 B).

### 3.3 Score of a module

A module is a list of genes with signs (section 5). Its score in a unit is a signed aggregate of the gene-level
effect sizes, so that genes of opposite direction do not cancel (point 3). Two forms are computed and compared
before any stress score is read (step 1):

| Form | Definition | Point 1 (dominating genes) |
|---|---|---|
| Equal weight per gene | mean of the signed delta over the genes with transcripts in the unit | met in full: no gene weighs more than another; noisier, because rare genes count as much as abundant ones |
| Count-weighted | signed sum of e over the genes / sum of v | met in part: the baseline removes the influence a gene has through its own level of the ratio, but a gene weighs in proportion to its transcripts |

For both forms the share of the score variance carried by the top gene is reported, so that a dominating gene
is visible.

Module size:

- Both forms are averages over the genes of the module (a mean, or a ratio of sums), so the scale of the score
  does not grow with the number of genes. A plain sum of the residuals over the genes would grow with it and is
  not used as the module score.
- The score is built from delta, so its scale does not grow with the number of transcripts either.
- The noise of the score does depend on the module: a module with more genes or more transcripts has a less
  noisy score. A noisy score correlates more weakly with stress for the same true link, so rho is not directly
  comparable between a small and a large module. The reliability of every module score is therefore reported
  (step 1), and modules with low reliability are marked in the figures, as in the old analysis.

Reference row: the same score over all genes with sign +1, the all-gene component. It replaces the cell-wide
ratio row of the old analysis.

### 3.4 Unit: neighbourhood or single cell

The model is fitted on single cells and genes. The score is aggregated over the neighbourhood of a cell (the
cell and its 20 nearest tumor cells), as in the old analysis; the single cell and neighbourhoods of 10 and 50
cells are checks. Reasons:

- The new score does not change the sparsity. A gene has a fraction of a transcript in a cell: a typical gene of
  the search has a transcript in 6 to 10 % of the cells and in 65 to 84 % of the 20-cell units (13.1 B).
- Summing e and v over the neighbourhood is the same model under the assumption that the shift is the same in
  the 21 cells. It is not a different score.
- The neighbourhood includes the cell itself, as 1 of 21 cells. The score of a cell is thus a local average
  centred on the cell: it combines all genes of the module over the cell and its neighbours, and is not a score
  of the cell alone. The single-cell score is the check.
- The unit of the correlation stays the single cell (section 7).

What step 0 found on the unit (13.1 B): pooling neighbours raises the reliability of the NCD of a single gene
only slightly (0.062 / 0.069 / 0.077 in BC with 0, 20 and 50 neighbours), so most of the gene-specific signal
belongs to the single cell. The neighbourhood is kept as the unit (user, 2026-11-29): it gives nearly every gene a
value, it is the unit of the stress correlation, and modules gain their strength from summing genes. The module
search is repeated on single cells as a check.

### 3.5 Nulls

| Null | Draw | Shows |
|---|---|---|
| (i) no NCD | c from Binomial(t, pi_g), gene baseline only | what the method gives when every gene keeps its baseline in every cell |
| (ii) lean only | c from Binomial(t, expit(b_g + a_i)): every gene at its baseline, shifted by one value a_i of its cell (maximum-likelihood fit of the model with a shift per cell and no scale, `module_utils.fit_cell_shift`) | what the all-gene component alone gives. At rung 0 it separates the all-gene component from gene-specific or module-specific signal without removing it from the score |

A null data set is scored like the data, with gene baselines estimated from the null counts.

### 3.6 Later option, noted only

The same model can take the stress score as a covariate (log odds ratio of a module per unit of stress). It
would stand next to the Spearman correlation. Not planned.

## 4. Adjustment ladder

Rule (advisor, user): start minimal; one adjustment at a time; every rung is run through to the stress
correlation and reviewed by the user and the advisor before the next rung is started. No rung is declared the
main one before the rungs that were run are reviewed.

| Rung | Expected log ratio of gene g in cell i | Rationale | Concern |
|---|---|---|---|
| 0, gene baseline | b_g = log(sum of c / sum of n) over the cells of the sample | genes differ in their baseline partition (point 2) | the all-gene component stays in the score. In the old analysis the ratio of a program was mostly the cell-wide lean, which follows the geometry of the segmentation and crowding (old 12.2 and 12.5) |
| 1, gene and cell baseline | b_g + a_i, one shift per cell | a factor of the cell that acts on every gene; this is the stale model without its scale, which the advisor kept as a later option | the shift may be biology (advisor); it is the adjustment after which the signal has to be checked again |
| Not planned | geometry covariates, depth, anything else | named only; no design, no rationale claimed | |

- Excluded: the per-cell scale kappa of the stale model and residuals made orthogonal to the gene baselines.
  The advisor judged that this adjustment leaves a residual that is uninformative by construction.
- Sample baseline: the analysis is within a sample and b_g is estimated per sample, so a baseline of the sample
  is part of rung 0 and needs no rung of its own. The agreement of b_g between the three samples is reported as
  a description (step 0).
- Every rung has its own output folder (`R0_gene/`, `R1_cell/`) and its own modules, because the modules are
  found from the residuals of that rung.
- How a_i is estimated (per cell or per neighbourhood; with or without the genes of the module) is designed
  when rung 1 is started.

## 5. Gene modules

Rules:

- Modules are found from the data, per sample, at a given rung. No stress score is read.
- The curated programs of the old analysis are not scored (user, 2026-11-29). They may serve as a reference of
  the enrichment test.

Which matrix the modules are found from (plan approved by the user, 2026-11-30). Rows are units, columns genes.

| Matrix | What a module is | For | Against |
|---|---|---|---|
| Expression (transcripts per unit) | genes expressed together | strong signal, the usual input of NMF, easy to annotate | another question: genes expressed together need not shift together, and the signs are unknown. It would be a data-driven version of the 50 programs, whose program-specific part was small in the old analysis |
| NCD (z per unit and gene), chosen | genes whose split between cytoplasm and nucleus shifts together, with signs | the quantity of interest; a set whose score does not cancel (point 3) | weak signal per gene (13.1 B); the all-gene component is large |
| Counts of both compartments side by side | expression programs with a compartment profile | non-negative without a sign split | dominated by expression |

- The advisor's sentence does not name the matrix. To confirm with the advisor (open, section 12).
- z is not free of expression: z = delta x sqrt(variance), and the variance follows the transcripts of the gene
  in the unit. The lean therefore appears in z multiplied by the expression pattern. Null (ii) keeps the real
  transcript totals and holds exactly this effect, so every result is read against it.
- Fallback, decided only if step 1a finds no structure beyond the nulls: modules from expression, with the signs
  taken from the residuals.

Search (decisions of the user, 2026-11-29, on the results of step 0):

- Input: the matrix z of the units x genes at the rung. Units: the cell and its 20 nearest tumor cells. Genes:
  those with at least 0.03 transcripts per cell in the sample (section 2).
- Checks of the input: gene cut-offs 0.02 and 0.05; single cells as units.
- Method: NMF, as the advisor names it. NMF needs non-negative input, so the matrix is split by sign into
  [z+, z-]: every gene has a column for a shift to the cytoplasm and one for a shift to the nucleus. A module
  can then hold genes of opposite direction.
- Check of the method: clustering of the gene-gene correlation of the residuals. A module that only one method
  finds is marked.
- Number of modules: by stability (modules found on two halves of the transcripts, and on two halves of the
  spatial blocks, must match) and against the nulls.
- All-gene component: at rung 0 it is expected as the first module and is reported as a module. It is not
  removed. The other modules are judged against null (ii), which contains the all-gene component and nothing
  else, and against null (i).
- A module is a list of genes with signs; its score is defined in 3.3.
- Units of the factorisation: the 40,000 anchor cells of step 0 per sample, each with its 20 neighbours.
- Two steps. Step 1a asks whether there is structure and how many components are stable; it fixes no
  module list (procedure in 8.3). Step 1b defines the modules at the number chosen on 1a: NMF on all transcripts;
  a gene belongs to a module if its signed loading exceeds a threshold calibrated on null (i) and its sign agrees
  between the two halves of the transcripts; mirror components are merged into one module with signs; then the
  check method, the checks of the input and the module scores. The details of 1b are fixed after 1a.
- Known property of the sign split (found in the development run of 1a, sharpened in its audit, 2026-12-02):
  [z+, z-] is not centred, and its mean follows the transcripts of a gene in a unit. Every NMF component, also of
  counting noise, therefore carries a common part on both columns of a gene; the full loadings of a real and a
  noise component have a cosine of about 0.97 and cannot be told apart. Components are compared on their signed
  loadings (z+ minus z-), where the common part cancels: counting noise then has a stability near 0. The
  eigenvalues of the gene-gene covariance between two halves of the transcripts (8.3 A) do not have this property
  and remain the reference for the number of modules.

Annotation:

- Enrichment test of each module (Fisher's exact test, Benjamini-Hochberg), background = the genes that entered
  the search. Reference: the 50 gene programs of the old analysis, or standard gene set databases (MSigDB
  Hallmark, Reactome, GO-BP; release 2026.2.Hs is cached by old step 0), or both (user, 2026-11-29; the choice
  is made with step 2).
- Gene properties of each module: baseline b_g, abundance, share of marker genes of stromal and immune cells
  (leakage). A module explained by such a property is marked as technical.

Across samples:

- Modules of two samples are matched by gene overlap (reciprocal best match, signs respected).
- Transfer: the module of one sample is scored in another sample, to see whether its genes shift together
  there as well.
- How well modules recur is a result of its own.

## 6. Stress sources

Unchanged from the old analysis (its section 5): the cached table
`output/3_ncd/expression/stress/stress_axes/stress_scores.csv`, 26 single axes (18 environmental, 8
expression-based) and 10 composites (6 environmental, 4 expression-based), composites from z-scores within the
sample, each source flagged in every figure. The environmental sources are the main interest. Old step 1c
checked the scores on these cells; it is not repeated.

## 7. Design of the correlation

Kept from the old analysis:

- Everything within a sample.
- Rows: the all-gene reference row and the modules of the sample. Columns: the 26 axes and the 10 composites,
  in separate figures.
- NCD of a cell for a module: the module score over its neighbourhood (20 nearest tumor cells; 10, 50 and the
  single cell as checks).
- Stress of a cell: its own score for the environmental sources; the mean over the same neighbourhood for the
  expression-based sources (`pathway_utils.pooled_stress`).
- Unit: the single cell. Statistic: Spearman. Interval: bootstrap over 200 um spatial blocks.
- Nulls (i) and (ii) as rows of their own.
- Shared pairs: same sign in the three samples, interval excludes 0 and |rho| of at least 0.05 in each. Here
  the rule runs on modules matched across the samples.

Open, the cell universe (user, 2026-11-29): the active cells of the old analysis are defined by the expression
of a program, while a module groups genes by their shift and not by their expression. Candidates: all cells;
cells whose neighbourhood has many transcripts of the module; active cells by the old definition applied to the
module. No choice is made yet.

## 8. Steps, code and output

- Code: `code/3_ncd/module/`, a sibling of `pathway/` (path depth `../../../../`). Helper module
  `module_utils.py`: output folders (`step_dir`, which refuses any folder outside `ncd/module/`), `load_sample`,
  the model (`gene_baseline`, `residuals`, `fit_cell_shift`), units (`anchor_cells`, `unit_matrix`, `unit_sums`,
  `unit_ncd`, `z_matrix`), halves and nulls (`thin`, `null_counts`), `match_components`. Conventions as in the old analysis: run from the script's folder,
  `--quick`, `summary.txt` per step, logs in `module/logs/`; file lists in
  `output/3_ncd/module/README.md`.
- Output: `output/3_ncd/module/`, with a folder per rung for the steps that depend on it.
- `pathway/` is not changed and none of its scripts is renamed. Imported unchanged from
  `../pathway/pathway_utils.py`: neighbourhoods (`neighbour_matrix`, `pool_neighbours`), stress
  (`read_stress_table`, `load_stress`, `pooled_stress`, `stress_sources`), `spearman_columns`, `load_programs`,
  figure helpers. Read and never written: `output/3_ncd/pathway/0_programs/` (programs and the
  MSigDB cache). Counts through `ncd_ratio_utils.load_counts`.

### 8.1 Procedure of step 0 (`0_baseline.py`)

Per sample, on its own. No stress score is read; no module is searched.

1. Data. Counts of the tumor cells with at least one nuclear transcript x the 4972 coding genes
   (`module_utils.load_sample`); cell table with coordinates, areas, depth and the cytoplasmic share of the
   cell's transcripts.
2. Baselines (part A). pi_g and b_g of every gene from all cells of the sample (`gene_baseline`). Agreement of
   b_g between two samples on the genes with at least 200 transcripts in both.
3. Residuals at rung 0. e = c - t pi_g and v = t pi_g (1 - pi_g) for every gene-cell pair with a transcript
   (`residuals`).
4. Units. The single cell (0 neighbours) and the cell with its 10, 20 and 50 nearest tumor cells of the
   analysis (`unit_matrix`). e and v are summed over a unit.
5. Anchor cells. The statistics of a unit size are evaluated on the units of 40,000 anchor cells, drawn at
   random once per sample. The anchors only choose where the statistics are evaluated: a unit is built from all
   cells, and the baselines, the cell shifts, the nulls and the tissue maps use all cells. The reason is memory
   and time (a dense matrix units x genes per unit size and data set). The effect is sampling error (13.1,
   audit). Anchors are a device of this step and are not carried into later steps.
6. Three data sets, each scored with its own baselines: the data; null (i) and null (ii) of 3.5, one draw each.
   The cell shifts of null (ii) come from one fit per sample on all cells.
7. Halves. The transcripts of each data set are split once into two halves at random (probability 0.5 per
   transcript, within its compartment; `thin`). A half is scored with the baselines of its data set.
8. Statistics per gene, unit size and data set (part B; `gene_units.csv`):
   - `share_units`: share of the units with a transcript of the gene (where delta has a value);
   - `exvar`, excess variance: mean of z squared over these units; 1 = counting noise;
   - `rel_z_all`: Spearman of z between the two halves over all units, z = 0 for a half without the gene. It is
     comparable between unit sizes and describes the matrix that the module search reads;
   - `rel_delta`, `rel_z`: Spearman of delta and of z between the halves over the units in which both halves
     have the gene (`share_both_halves`). This set of units changes with the unit size;
   - `lean_rho`: Spearman of delta of the gene with delta over all other genes of the unit.
   A Spearman value needs at least 50 units.
9. Gene cut-off (part C). For each candidate cut-off on the abundance (mean transcripts of the gene per cell):
   genes kept in the sample and in all three samples, median `rel_z_all` of the data and the nulls at 20
   neighbours, and the genes whose `rel_z_all` is 0.05 or 0.10 above that of null (ii).
10. All-gene component (part D). delta over all genes of a unit, per unit size and data set: split-half
    reliability, and Spearman with the nucleus share of the cell area, the log depth and the cytoplasmic share
    of the transcripts of the anchor cell.
11. Tissue maps, on all cells with 20 neighbours: the all-gene component, the nucleus share of the cell area, and
    delta of the six genes with the largest `rel_z_all` among the genes with at least 0.1 transcripts per cell.

Random numbers: one stream per sample (seed 0, index of the sample), used in this order: anchors, null (i), null
(ii), the three splits. Nothing is cached for later steps: a later step recomputes baselines and residuals from
the counts with the functions of `module_utils.py` (seconds per sample). A quick run (`--quick`) uses 20,000
cells and 5000 anchor cells per sample and writes to `0_baseline_quick/`.

Output in `output/3_ncd/module/0_baseline/` (columns in the `README.md` of the output folder):
`gene_table.csv` (baselines), `gene_units.csv` (statistics of point 8), `reliability_summary.csv` (their medians
by abundance class), `baseline_agreement.csv`, `cutoff_curve.csv`, `allgene.csv`, `samples.csv`, `summary.txt`,
and the figures of section 9.

### 8.2 Steps

Rule of work (user): one step at a time. A step is implemented, run and audited; its results are shown to the
user; the next step is implemented only after the explicit go-ahead of the user. All steps are meant to run
locally; if one proves heavy, the user is asked where it runs.

| Step | Script | Content | Stress read | State |
|---|---|---|---|---|
| 0 | `0_baseline.py` (30 min; `--quick` 4 min) | procedure in 8.1: gene baselines and their agreement between the samples; gene-level NCD at rung 0 in single cells and in neighbourhoods of 10, 20 and 50 cells against two nulls (excess variance, reliability); gene cut-off table; the all-gene component. Output `0_baseline/` | no | run and audited 2026-11-29 |
| 1a | `1a_structure.py` + `1a_structure.sh` (HGCC, array of 9 tasks, one per sample and data set; assembly local; `--quick` 24 min local) | procedure in 8.3: eigenvalues of the gene-gene covariance of z between two halves of the transcripts; NMF of [z+, z-] for K = 2 to 15, stability between halves of the transcripts and of the tissue, both nulls. Output `1a_structure/R0_gene/` | no | implemented, audited (2026-12-02); full run on HGCC pending |
| 1b | `1b_modules.py` | modules at the number chosen on 1a (section 5): gene lists with signs, the check method, checks of the input (cut-offs 0.02 and 0.05, single cells); the two score forms, the weight of the top gene and the reliability of each module score | no | not started |
| 2 | `2_enrichment.py` | enrichment test, gene properties, matching and transfer across samples | no | not started |
| 3 | `3_correlation.py` | modules x stress sources per sample, reference row, checks, nulls | yes | not started |
| 4 | `4_cross_sample.py` | shared pairs on matched modules, chance | yes | not started |
| later | steps 1 to 4 at rung 1 | only after the review of rung 0; comparison of the two rungs | | not started |

### 8.3 Procedure of step 1a (`1a_structure.py`)

Per sample, rung 0. No stress score is read and no module list is fixed.

1. Genes: at least 0.03 transcripts per cell in the sample. Units: the anchor cells of step 0 (same draw,
   `module_utils.anchor_cells`), each with its 20 nearest tumor cells.
2. Data sets as in step 0: data, null (i), null (ii), each scored with its own gene baselines and each with two
   halves of its transcripts (the halves use the baselines of the data set). Random streams: SEED, index of the
   sample, 1, index of the data set (null draw and halves).
3. Matrix Z (units x genes) of z, 0 where a unit has no transcript of the gene (`module_utils.z_matrix`), for all
   transcripts and for each half.
4. Part A, no factorisation. C = Z1' Z2 / units between the halves, made symmetric. The counting noise of the
   halves is independent, so C holds shared signal only. Its eigenvalues are written (the first 50) with the
   noise floor of the data set, the size of the most negative eigenvalue (noise alone gives a spectrum symmetric
   around 0). The first 10 eigenvectors of the data are written. Gene-gene correlation of Z of all transcripts
   for the data and null (ii), genes ordered by hierarchical clustering of the data.
5. Part B, NMF of [Z+, Z-] (scikit-learn, Frobenius loss, initialisation nndsvda, at most 2000 iterations; the
   iterations of every fit are written and fits at the limit are counted) for K = 2, 3, 4, 5, 6, 8, 10, 12, 15.
   Five fits per data set and K: all transcripts (the reference), each half of the transcripts, each half of the
   units in space (200 um blocks, assigned alternately).
6. Components are compared by the cosine of their signed loadings (loading on z+ minus loading on z-; section 5).
   Per reference component, the computation writes:
   - its partner in each of the four other fits (one-to-one matching, `module_utils.match_components`) and the
     four cosines; the stability of a split = cosine between its two partners, which share no transcript
     (transcripts) or no unit (space); stability = the smaller of the two;
   - data only: the largest absolute cosine with any reference component of null (ii) and of null (i), over
     all K;
   - mirror: the other component with the most opposite signed loadings (the other end of one axis);
   - Spearman of its usage with the all-gene component and with the transcripts of the unit; its 10 top genes
     per direction.
7. Classes, set in the assembly (`classify`), so a threshold changes without a new computation:
   - above the noise level: stability above the largest stability of any component of null (i) of the sample;
   - beyond the nulls (data): above the noise level and both null cosines below 0.7;
   - stability of at least 0.7: a strict fixed limit, for reference; mirror pair: two components that name each
     other at 0.7 or more.
8. Two stages. The computation writes one part per sample and data set, `parts/<sample>/<data set>/` (nine
   parts); the assembly reads them (it refuses missing parts and parts of different runs), compares the data
   components with the null components and writes the tables and figures. The parts are independent: each data
   set has its own random stream, so they run as separate jobs. Within a part the 45 fits run side by side as
   threads, the long ones first (the solver releases the interpreter lock and is single-threaded: one core per
   fit). Full run: HGCC, `mkdir -p logs && sbatch 1a_structure.sh` (array of 9 tasks, 16 cores and 16 fits side
   by side each, 6 h limit), then `make ncd-module-pull` and `python 1a_structure.py --assemble` locally.
   Measured locally at full size (BC, K = 8): 0.28 s per iteration for one fit alone, 0.43 s with 8 side by
   side (5.2 times the throughput of one). A fit needs up to 2000 iterations, so 4 to 14 min; the run time of a
   task on HGCC is estimated at 15 to 45 min and is not measured.

Audit before the HGCC run (2026-12-02; code read line by line, scratch scripts on a subsample of BC and one
full-size check). Corrected:

- Stability was measured against the reference fit, which contains both halves; it is now half against half.
- Components were compared on their full loadings, which do not separate a real module from noise (section 5);
  they are now compared on the signed loadings. The null comparison used the one-to-one partner at the same K; it
  is now the largest cosine over every null component.
- 300 iterations were too few: 149 of 180 fits of the quick run and the full-size fit of BC at K = 15 (843
  iterations needed) stopped at the limit unseen. Limit 2000, iterations written.
- The thresholds moved from the computation to the assembly.
- `logs/` is not in git and SLURM needs it before the job starts (`mkdir -p logs` in the submission command).
  The filter of `make ncd-module-pull` transferred nothing with the rsync of macOS; pattern corrected and tested.
- Smaller: mirror pairs counted exactly; guard against a gene with constant z; dead code removed.

First HGCC run (job 5098595, 2026-12-02): task 6 (CC data) stopped after 4 seconds, with conda's crash report,
while the wrapper activated `preprocessing-env`; Python did not start. The analysis code, the data and the memory
are not involved. Error in the log: conda's own Python could not open one of its library files
(`lib-dynload/_socket...so`, "cannot open shared object file") in the shared installation on BeeGFS, on node12.
The file exists (the other eight tasks used the same installation), so it was a momentary failure of the file
system at the start of the task. The eight other parts are confirmed complete (`done.txt`). Repair: rerun of the task alone (`sbatch --array=6 1a_structure.sh`);
the other parts stay valid, as the parts are independent and the code that computes is unchanged. The wrapper
now tries the activation up to three times with a random wait between the tries. If the task fails again on
node12: `sbatch --array=6 --exclude=node12 1a_structure.sh`.

Checked and kept: part A without centring the genes (centring changes the first five eigenvalues of BC at full
size by at most 0.5 %, eigenvectors identical to 0.9998); random streams, baselines, z, the matching.

Checks passed on the final code: a module planted in counts without NCD (30 genes, log odds +1 and -1, a third
of the tissue) run through `analyse()` is recovered by the first eigenvector (29 of 30 genes among the 30
largest loadings, all signs right) and by an NMF component at K = 2 and 3 (29 of 30) that is above the noise
level (stability 0.38 and 0.36 against -0.02) and beyond the nulls (cosines 0.03 to 0.04); z of all genes, the
eigenvalues, the matching (brute force), the stabilities, the null cosines and the mirror cosines recomputed
with own arithmetic agree with the tables (differences below 1e-4); the assembly alone reproduces the summary
and refuses missing or mixed parts; the old folders are unchanged. Not verified: the environment on HGCC.

## 9. Figures

Rules of the old analysis: every step ships its figures with its tables, also for a negative result; at least
300 dpi; every figure with stress sources carries the environmental / expression bar.

| Step | Figures |
|---|---|
| 0 | `baseline_distribution.png` (pi_g per sample: histogram over genes and weighted by transcripts; pi_g against abundance); `baseline_extremes.png` (the 25 most nuclear and the 25 most cytoplasmic genes per sample, among genes with at least 2000 transcripts); `baseline_agreement.png` (b_g of one sample against another); `excess_variance.png` and `reliability_vs_abundance.png` (per gene against its abundance, data and the two nulls, 20 neighbours); `reliability_by_unit.png` (median reliability by unit size and abundance class, data and nulls); `cutoff_curve.png` (genes kept and median reliability by cut-off); `allgene_component.png` (all-gene component against the nucleus share of the cell area; its reliability by unit size); per sample `tissue_maps.png` (all-gene component, nucleus share of the cell area, NCD of six genes) |
| 1a | `spectrum.png` (eigenvalues between the halves, data and nulls, with the noise floors); `stability.png` (components above the noise level by K, data and null (ii), and those beyond the nulls; stability of every component); per sample `gene_correlation.png` (data, null (ii), difference), `loadings_K5.png`, `loadings_K10.png` (signed loadings genes x components), `usage_maps_K5.png`, `usage_maps_K10.png` (usage of each component on the anchor cells) |
| 1b to 4 | planned, fixed with each step: module loadings as a heat map genes x modules, module scores on the tissue (step 1b); enrichment dot plot, module matching between samples (step 2); heat maps modules x stress sources, as in old step 2 (step 3); matched modules side by side with shared pairs outlined (step 4) |

## 10. Risks

- The all-gene component at rung 0. For a single gene it explains the smaller part of what is above counting
  noise (16 to 56 %, 13.1 B), but it is nearly noise-free (reliability 0.96 to 0.97 at 20 neighbours) and common
  to all genes, so it will dominate any sum of many genes with one sign, as in the old analysis. The stress
  pattern of such a module may repeat the reference row. Null (ii) measures this.
- Sparse counts. The NCD of one gene is mostly counting noise also in a neighbourhood (reliability 0.04 to 0.12),
  and skewed for genes with a baseline near 0 or 1. Modules of few genes will be noisy.
- The gene-specific signal sits mostly within the cell (transcripts of one gene in one cell share a compartment),
  and step 0 cannot tell whether this is biology or a technical effect of detection or segmentation. Modules
  built on it would inherit the doubt.
- OC has about half the gene-specific signal of BC and CC; its modules may be fewer or weaker.
- Modules may collect technical gene properties (leakage of transcripts from neighbouring stromal or immune
  cells, abundance) instead of post-transcriptional behaviour. The gene properties of step 2 address this.
- Modules found per sample may not recur. Old step 2 found patterns that are stable within a sample and differ
  between the samples.
- Modules are found and scored on the same cells. Stability across halves guards against over-fitting; stress
  is never used to find modules.
- The risks of the old analysis on geometry, circularity of expression-based sources, redundant axes and
  dependent neighbouring cells apply unchanged (its section 9).

## 11. Decisions and their rationale

| Decision | Value | Why | Alternatives considered |
|---|---|---|---|
| Separate analysis | own plan document, code folder `module/`, output folder `ncd/module/` | user, 2026-11-29: the old analysis and its output stay unaffected | same folder with the old scripts renamed as stale |
| Framework | as the old analysis: per sample, NCD of a gene set correlated with stress, no clustering or subtyping | user | |
| Score | gene baseline and residual in a binomial model of the split; the NCD is a log odds ratio | advisor: points 1 and 2; it stays a ratio score and needs no depth term (3.1) | counts pooled over a set (old) |
| Gene sets | data-driven modules only; the new score is not applied to the 50 curated programs | user, 2026-11-29 | first the new score on the 50 programs, then modules (Claude's proposal) |
| Modules across samples | found per sample, then matched | user, 2026-11-29: nothing is pooled; recurrence is a result | one consensus list |
| Ladder | rung 0 gene baseline, rung 1 cell baseline, review after each; anything else not planned; kappa excluded | advisor: minimal first, see the signal; user, 2026-11-29: not the stale model again | further rungs for geometry and depth (Claude's proposal) |
| Unit | neighbourhood of 20 cells for the score and for the module search; a search on single cells as a check | user, 2026-11-29, on step 0: the unit hardly changes the reliability of a gene (0.062 / 0.069 / 0.077 in BC at 0 / 20 / 50 neighbours); 20 cells give most genes a value and match the stress correlation; most gene-specific signal is within the cell, hence the check | single cells as the main unit; 50 neighbours |
| Gene cut-off of the module search | at least 0.03 transcripts per cell in the sample (2209 / 2512 / 1613 genes); checks 0.02 and 0.05 | user, 2026-11-29, on step 0: the reliability rises slowly with the cut-off without a step, so the cut is a trade between genes and noise; below 0.01 the numbers are noise; 0.1 (956 / 1339 / 499 genes) is too strict | 0.1 as the check (Claude's proposal); no filter |
| Roles of z and delta | z is the input of the module search; delta is the reported gene-level NCD and the basis of the module score | user, 2026-11-29: z has a value in every unit and equal noise; delta is the NCD on a ratio scale but has no value where a unit lacks the gene | delta for the search |
| All-gene component at rung 0 | kept; reported as a module; the other modules are judged against null (ii) | user, 2026-11-29: rung 0 as planned, see the signal first | removing it before the search (that is rung 1) |
| Enrichment reference | the 50 gene programs or standard databases, or both | user, 2026-11-29 | |
| Way of work | one step at a time, explicit go-ahead after each reviewed step | user | |

## 12. Open points

Next: the full run of step 1a on HGCC, its assembly and review. Decided on its results: the number of modules
per sample, whether NMF or the eigenvectors define them, or the fallback of section 5.

Open:

- Which matrix the advisor means for the module search (section 5); to confirm with the advisor.

- Cell universe of the correlation (section 7). Kept open by the user (2026-11-29).
- Enrichment reference: programs, databases or both (with step 2).
- Score form of a module: equal weight per gene or count-weighted (with step 1b, before stress is read).
- Estimation of the cell baseline a_i (when rung 1 is started).
- Whether the within-cell agreement of a gene's transcripts (13.1 B) is technical. A check needs the positions of
  the single transcripts; proposed by Claude as a side check, not planned.

## 13. Results

What is known after step 0:

- Every gene has its own baseline split, and the three samples agree on it (Spearman 0.82 to 0.84). The baseline
  rises with the abundance of the gene: rare genes are found mostly in the nucleus.
- The all-gene component is large and reliable, and in single cells it follows the nucleus share of the cell area
  at -0.78 to -0.83.
- Gene-level NCD beyond counting noise exists but is small (variance 2 to 25 % above counting noise). The larger
  part of it is specific to the gene and is not explained by the all-gene component (for the most abundant genes
  about half).
- Pooling neighbours adds little reliability at gene level. Most of the gene-specific signal sits within the
  cell: two transcripts of one gene in one cell share a compartment far more often than the gene baseline and the
  cell-wide lean predict.
- OC carries much less gene-specific signal than BC and CC.

### 13.1 Step 0: gene baselines and gene-level residuals at rung 0 (2026-11-29)

What was run: `0_baseline.py` on all cells (BC 97,480, OC 155,852, CC 212,479; 34.4 / 77.1 / 42.3 million
transcripts), 30 min, seed 0. Procedure in 8.1. No stress score is read and no module is found. Output in
`output/3_ncd/module/0_baseline/`. Values in the order BC / OC / CC. Unit statistics on 40,000 random
anchor cells per sample (their neighbourhoods use all cells); one split of the transcripts into halves and one
draw of each null. Abundance of a gene = its mean number of transcripts per cell in the sample.

A. Baselines (`gene_table.csv`, `baseline_agreement.csv`, `baseline_distribution.png`, `baseline_extremes.png`,
`baseline_agreement.png`):

| | BC | OC | CC |
|---|---|---|---|
| Cytoplasmic share of all transcripts | 0.454 | 0.458 | 0.545 |
| SD of b_g over the genes (at least 200 transcripts) | 0.80 | 0.71 | 0.67 |
| SD of the cell shift a_i (fit of null (ii)) | 0.84 | 0.61 | 0.70 |
| Genes with at least 0.03 / 0.1 / 0.3 transcripts per cell | 2209 / 956 / 210 | 2512 / 1339 / 356 | 1613 / 499 / 81 |

- Agreement of b_g between two samples (genes with at least 200 transcripts in both): Spearman 0.84 (BC-OC), 0.82
  (BC-CC), 0.84 (OC-CC); 0.82 to 0.87 for the genes with at least 0.3 transcripts per cell, 0.62 to 0.64 below
  0.01.
- CC as a whole leans to the cytoplasm: b_g is higher by 0.47 (against BC) and 0.38 (against OC) on average; BC
  and OC differ by 0.09. Within a sample this shift has no effect.
- The cells differ in their lean about as much as the genes differ in their baseline (SD 0.6 to 0.8 on the log
  ratio scale for both).
- The baseline follows the abundance of the gene (Spearman of pi_g with the transcripts of the gene +0.69 / +0.73
  / +0.76; `baseline_distribution.png`). The genes below 0.01 transcripts per cell have a median pi_g of 0.18 /
  0.19 / 0.29, the genes with at least 0.1 a median of 0.49 / 0.48 / 0.58. Step 0 does not say why rare genes are
  found mostly in the nucleus (genes hardly expressed in tumor cells whose few transcripts are nascent, or
  falsely decoded signal over the nucleus, are two possibilities). These genes are below the cut-off of the
  module search.

B. Gene-level NCD at rung 0, units of a cell and its 20 nearest tumor cells (`gene_units.csv`,
`reliability_summary.csv`, `excess_variance.png`, `reliability_vs_abundance.png`, `reliability_by_unit.png`).
Medians over the genes of an abundance class. Excess variance: mean of z squared over the units, 1 = counting
noise. Reliability: Spearman of z between two halves of the transcripts over all units (z = 0 for a half without
the gene).

| Abundance class | Excess variance: data / null (ii) | Reliability: data / null (ii) |
|---|---|---|
| 0.03 to 0.1 | BC 1.080 / 1.016, OC 1.042 / 1.007, CC 1.078 / 1.020 | BC 0.059 / 0.015, OC 0.033 / 0.008, CC 0.056 / 0.016 |
| 0.1 to 0.3 | BC 1.129 / 1.038, OC 1.065 / 1.020, CC 1.130 / 1.047 | BC 0.076 / 0.024, OC 0.040 / 0.014, CC 0.076 / 0.030 |
| 0.3 and more | BC 1.254 / 1.104, OC 1.125 / 1.063, CC 1.251 / 1.140 | BC 0.115 / 0.054, OC 0.065 / 0.033, CC 0.117 / 0.067 |

- Null (i) behaves as it must: excess variance 0.999 to 1.001, reliability 0.00 for the genes above 0.03.
- The gene-level NCD is mostly counting noise: for a typical gene the variance is 4 to 13 % above it, for the
  most abundant genes 13 to 25 %.
- The all-gene component explains the smaller part of what is above counting noise: 16 to 36 % for genes of 0.03
  to 0.3 transcripts per cell, 41 to 56 % for the most abundant genes. The rest is specific to the gene. This
  differs from the program level of the old analysis, where the lean reproduced nearly all of the reliability:
  summing a hundred genes adds up their common lean and averages out what is specific to each.
- Every gene follows the all-gene component as the lean-only null predicts (Spearman of the gene with the rest of
  the unit: 0.09 to 0.28 by class, data and null (ii) equal within 0.02).
- OC has about half the gene-specific signal of BC and CC.

By unit size, genes with at least 0.03 transcripts per cell (medians):

| Unit | Reliability of z, all units: data / null (ii) | Units with the gene in both halves | Reliability of delta on these units: data / null (ii) |
|---|---|---|---|
| Single cell | BC 0.062 / 0.017, OC 0.036 / 0.010, CC 0.055 / 0.013 | 0.005 / 0.006 / 0.004 | BC 0.44 / 0.09, OC 0.27 / 0.07, CC 0.43 / 0.08 |
| + 10 cells | BC 0.066 / 0.019, OC 0.037 / 0.012, CC 0.059 / 0.016 | 0.16 / 0.20 / 0.11 | BC 0.14 / 0.03, OC 0.07 / 0.02, CC 0.14 / 0.04 |
| + 20 cells | BC 0.069 / 0.021, OC 0.039 / 0.013, CC 0.063 / 0.020 | 0.35 / 0.42 / 0.24 | BC 0.10 / 0.03, OC 0.05 / 0.02, CC 0.11 / 0.03 |
| + 50 cells | BC 0.077 / 0.025, OC 0.044 / 0.016, CC 0.074 / 0.029 | 0.74 / 0.81 / 0.58 | BC 0.09 / 0.03, OC 0.05 / 0.02, CC 0.09 / 0.03 |

- Pooling neighbours hardly raises the reliability of a gene (0.062 to 0.077 in BC from one cell to 51 cells),
  although it multiplies the transcripts. A signal shared by neighbouring cells would grow with the unit; this
  one does not, so most of it belongs to the single cell.
- In single cells with two or more transcripts of a gene (about 0.5 % of the cells for a typical gene), the two
  halves agree at 0.27 to 0.44 (lean-only null 0.07 to 0.09): transcripts of one gene in one cell tend to lie in the same compartment. Step 0 cannot tell
  whether this is biology (a state of the gene in that cell) or a technical effect (for example one molecule
  detected twice, or transcripts clustered at the nuclear border). It is the largest gene-specific signal found.
- delta of a gene has a value only where the unit has a transcript of the gene: for the median gene with at least
  0.03 transcripts per cell in 8 / 10 / 6 % of the single cells and in 78 / 84 / 65 % of the 20-cell units. z with
  0 for no information has a value everywhere.

C. Gene cut-off (`cutoff_curve.csv`, `cutoff_curve.png`); reliability of z over all units at 20 neighbours:

| Cut-off (transcripts per cell, at least) | Genes kept | Kept in all three samples | Median reliability: data / null (ii) | Genes 0.05 or more above null (ii) | Genes 0.10 or more above |
|---|---|---|---|---|---|
| none | 4972 / 4972 / 4972 | 4972 | BC 0.055 / 0.020, OC 0.036 / 0.014, CC 0.051 / 0.015 | 1639 / 437 / 1493 | 123 / 17 / 89 |
| 0.01 | 3049 / 3288 / 2617 | 2337 | BC 0.064 / 0.020, OC 0.038 / 0.013, CC 0.058 / 0.017 | 1337 / 310 / 943 | 100 / 15 / 37 |
| 0.02 (check) | 2506 / 2803 / 2017 | 1711 | BC 0.067 / 0.020, OC 0.038 / 0.013, CC 0.061 / 0.018 | 1156 / 267 / 742 | 90 / 14 / 25 |
| **0.03 (chosen)** | 2209 / 2512 / 1613 | 1319 | BC 0.069 / 0.021, OC 0.039 / 0.013, CC 0.063 / 0.020 | 1047 / 247 / 605 | 81 / 14 / 20 |
| 0.05 (check) | 1713 / 2054 / 1073 | 826 | BC 0.073 / 0.023, OC 0.041 / 0.015, CC 0.069 / 0.024 | 848 / 206 / 427 | 62 / 13 / 14 |
| 0.1 | 956 / 1339 / 499 | 345 | BC 0.083 / 0.028, OC 0.045 / 0.018, CC 0.084 / 0.033 | 526 / 164 / 222 | 48 / 11 / 8 |
| 0.3 | 210 / 356 / 81 | 43 | BC 0.115 / 0.054, OC 0.065 / 0.033, CC 0.117 / 0.067 | 130 / 68 / 40 | 20 / 8 / 3 |

- The reliability rises slowly with the cut-off and there is no step in the curve. No cut-off separates genes
  with signal from genes without; the choice is a trade between the number of genes and noise.
- Below 0.01 the counts of genes above the null are not trustworthy: a rare gene has few units with a value, and
  the difference of two noisy numbers passes 0.05 by chance.
- The genes kept differ between the samples: 1319 genes pass 0.03 in all three, which is what the matching of
  modules across samples can rest on.

D. All-gene component (`allgene.csv`, `allgene_component.png`, `<sample>/tissue_maps.png`):

| Unit | Reliability (data; null (ii) equal within 0.01; null (i) 0.00) | Spearman with the nucleus share of the cell area | Spearman with log depth |
|---|---|---|---|
| Single cell | 0.92 / 0.92 / 0.85 | -0.83 / -0.78 / -0.83 | -0.13 / +0.14 / 0.00 |
| + 20 cells | 0.97 / 0.96 / 0.96 | -0.27 / -0.24 / -0.46 | -0.04 / +0.06 / -0.16 |
| + 50 cells | 0.98 / 0.97 / 0.98 | -0.21 / -0.18 / -0.42 | -0.03 / +0.03 / -0.22 |

- The all-gene component of a cell is the cytoplasmic share of its transcripts (Spearman 0.99) and is fixed
  mostly by the size of the segmented nucleus relative to the cell.
- Over a neighbourhood it is nearly noise-free and forms regions on the tissue (`tissue_maps.png`); the link to
  the nucleus share of the single cell drops to -0.24 to -0.46, because the share of one cell says little about
  its 20 neighbours.
- Genes with the most reliable NCD at 20 neighbours (at least 0.1 transcripts per cell): BC XBP1 0.45, CA12 0.34,
  EEF1G 0.30, NOTCH2NLA 0.29, H3F3B 0.28, YWHAZ 0.25; OC EEF1G 0.60, HNRNPD 0.36, SRSF1 0.29, CD47 0.26, H3F3B
  0.24, ADAMTS1 0.21; CC EEF1G 0.33, H3F3B 0.28, CDKN1A 0.28, NDRG1 0.27, LDHA 0.26, RAC1 0.25. In BC and CC their
  tissue maps resemble the map of the all-gene component in large parts. In OC some differ from it: HNRNPD and
  SRSF1 (two RNA-binding proteins) share a pattern of their own, and H3F3B runs against EEF1G.

Answers to the questions of the step:

- Is the gene baseline worth modelling? Yes: baselines spread widely (SD 0.7 to 0.8) and are reproducible between
  samples.
- Is there gene-level NCD to build modules from? Yes, but little per gene (reliability 0.04 to 0.12). Modules
  have to gain their strength from summing many genes.
- Does the all-gene component dominate? At gene level no (16 to 56 % of the excess variance); in any sum over
  many genes of one sign it will, as in the old analysis.
- Does the neighbourhood help? For the reliability of a single gene only slightly.

Audit (two passes, 2026-11-29; the second is the comprehensive audit asked for by the user):

- Separate check with its own loading and neighbour search, in BC and CC: pi_g, b_g, the excess variance and the
  share of units of five genes (EEF1G, XBP1, CDKN1A, HIF1A, MKI67) at 0 and 20 neighbours, and the Spearman of
  the all-gene component with the nucleus share at 0 and 20 neighbours (largest difference 0.000005).
- Extended check in BC: `lean_rho` of eight genes recomputed (identical to four decimals); `rel_z_all` and
  `rel_delta` with an own split of the transcripts (differences of 0.00 to 0.02 for abundant genes, up to 0.06
  for a rare gene, as expected between two random splits); the cut-off table recomputed from `gene_units.csv`
  with plain pandas (identical); the fit of the cell shifts (score equations of the genes 0 within 0.00000001,
  of the cells within 0.002 transcripts; 30 of 97,480 cells at the limit, cells without a cytoplasmic
  transcript).
- Null (i) gives excess variance 1.00 and reliability 0.00.
- Anchor cells: a second random draw of 40,000 anchors in BC (16,298 shared with the first) moves the medians
  over the genes by at most 0.001 (excess variance 1.103 to 1.101, `rel_z_all` 0.069 to 0.068 at 20 neighbours).
  A single gene moves by 0.005 (excess variance) to 0.009 (`rel_z_all`, with a second split) in the median. The
  statements of this section rest on medians and are not affected by the draw.
- Defect found and fixed in the second pass: the residuals were stored in single precision. Sums over a unit
  then differed in the seventh digit between units that are exactly equal, so tied values were ranked at random.
  Residuals are now in double precision and delta and z are rounded to 9 decimals before ranking
  (`module_utils.TIE_DECIMALS`). Effect: `rel_z_all` changed by at most 0.004 for a gene; `rel_delta` and
  `lean_rho` changed by up to 0.16 and 0.08 for single genes of the search (more for rarer genes), their medians
  by at most 0.02. No statement of this section changed; all numbers here are from the corrected run.
- All 11 figures were read and are at 300 dpi. Two were corrected (a legend over the bars; empty space in the
  tissue maps of wide sections).
- The folders `code/3_ncd/pathway/` and `output/3_ncd/pathway/` were listed before the
  first run and after the last (700 files, sizes and modification times): identical.

Limits: one split and one draw of each null; per-gene values are noisy, the medians are stable. `rel_z_all` mixes
how often a unit has the gene with how well the halves agree. The lean-only null uses one maximum-likelihood
shift per cell, estimated from the same counts. Whether the within-cell agreement is technical is not examined.
The numbers of genes above null (ii) depend on one draw of the null and one split, and are a rough guide only.

### 13.2 Step 1a: module structure at rung 0

Full run (HGCC job 5098595, assembled 2026-12-02; `1a_structure/R0_gene/`). Values in the order BC / OC / CC.
Genes of the search 2209 / 2512 / 1613; 40,000 units per sample; K = 2 to 15. No stress score is read and no
module list is fixed.

A. Eigenvalues between the transcript halves (`spectrum.png`, `spectrum_summary.csv`):

| | BC | OC | CC |
|---|---|---|---|
| Eigenvalue 1, data / null (ii) | 24.5 / 24.5 | 23.2 / 23.6 | 18.1 / 17.2 |
| Eigenvalues 2 to 5, data | 3.43, 1.47, 1.07, 0.96 | 3.00, 2.17, 1.04, 0.91 | 1.20, 0.74, 0.55, 0.52 |
| Eigenvalues 2 to 5, null (ii) | 0.62, 0.61, 0.58, 0.58 | 0.68, 0.51, 0.51, 0.50 | 0.87, 0.52, 0.35, 0.30 |
| Noise floor, data | 0.53 | 0.49 | 0.25 |
| Eigenvalues above 1.5 times the floor, data / null (ii) | 6 / 1 | 6 / 1 | 7 / 3 |

- The first eigenvalue is the lean and equals that of null (ii). Null (i) lies on its noise floor throughout.
- BC and OC have shared structure beyond the lean: about five eigenvalues stand clearly above null (ii), which
  is at its floor from rank 2 (BC) or 3 (OC).
- CC has little: its eigenvalues 2 to 5 are 1.4 to 1.7 times those of null (ii), and null (ii) itself has
  three eigenvalues above the floor (the lean multiplied by the expression pattern, section 5).
- In the gene-gene correlation (`<sample>/gene_correlation.png`) data and null (ii) look alike; the difference
  shows small blocks in BC and OC and almost nothing in CC.

B. NMF, signed loadings (`stability.png`, `components.csv`, `<sample>/loadings_K*.png`, `usage_maps_K*.png`):

| K | Data components with stability of 0.7 or more | Beyond the nulls | Both |
|---|---|---|---|
| 2 | 2 / 2 / 2 | 0 / 0 / 0 | 0 / 0 / 0 |
| 3 | 2 / 2 / 3 | 1 / 0 / 0 | 0 / 0 / 0 |
| 4 | 4 / 4 / 4 | 2 / 1 / 0 | 2 / 1 / 0 |
| 5 | 5 / 5 / 5 | 3 / 1 / 0 | 3 / 1 / 0 |
| 6 | 3 / 5 / 6 | 4 / 2 / 0 | 1 / 1 / 0 |
| 8 | 3 / 5 / 7 | 5 / 4 / 2 | 1 / 1 / 1 |
| 10 | 4 / 4 / 4 | 8 / 5 / 1 | 2 / 1 / 0 |
| 12 | 4 / 5 / 4 | 8 / 7 / 4 | 2 / 1 / 0 |
| 15 | 4 / 4 / 5 | 8 / 8 / 5 | 2 / 1 / 0 |

- Null (i): no component has a stability above 0.09 (noise level 0.06 / 0.05 / 0.09). Null (ii) has up to 7 / 7
  / 11 components above the noise level, several with a stability above 0.9: the lean alone, multiplied by the
  expression pattern, gives stable components. A stable component is therefore not evidence of a module; the
  comparison with null (ii) is needed.
- The most stable data components (0.9 to 0.99) are the two ends of the lean at every K (a mirror pair, cosine
  0.9 or more with null (ii), Spearman of the usage with the all-gene component of 0.6 to 0.9 in size).
- Components that are reproducible and beyond the nulls:
  - BC, K = 4 to 5: three. (1) ESR1, PDZK1, NR4A1, MDM2 to the cytoplasm against CDH1, MPP7, ITGA3 (stability
    0.73 to 0.74); (2) PABPC1L, LENG8, HNRNPH1, SRSF2, DDX39B, MLPH against EEF1G, SOD1, HSPB8, RTN4 (0.88); (3)
    CDH1, APP, GRB2, SDC4 against PDZK1, ESR1, MYOF, MDM2 (0.81). At K = 10 to 15: two, SLC2A1, DAXX, CDKN1A,
    TUBB against TRPS1, PDCD4, FASN, MLPH (0.76) and ESR1, PDZK1, GRHL2, ERBB3 against CTTN, MYH9, ANXA2 (0.70 to
    0.72). The gene sets overlap across K but the components are not the same ones: (1) and (3) at K = 5 are
    partly mirror images (ESR1 and PDZK1 on opposite sides).
  - OC, K = 4 to 15: one, the same at every K. BCL6, CCN2, CCN1, DIS3L2, TFPI2, ADAMTS1 to the cytoplasm against
    SRSF1, HNRNPD, HNRNPM, HNRNPH1, CD47, EWSR1 (stability 0.82 to 0.88, cosine with null (ii) 0.20 to 0.23,
    usage unrelated to the all-gene component, rho -0.17 to 0.00). On the tissue it is confined to parts of the
    left lobes. This is the clearest module of the step; it contains the pattern of HNRNPD and SRSF1 seen in step 0.
  - CC: none, except one at K = 8 (DDX3X, STAT1, MX1, TARDBP against SDC4, PLAU, TFRC; 0.74) that is not
    reproducible at other K (0.68 at K = 10, 0.49 at K = 15).
- With larger K more components are beyond the nulls (8 / 8 / 5 at K = 15) but most are not reproducible: of all
  79 such components the median stability is 0.48, a quarter are below 0.30, and 14 lie between 0.5 and 0.7 (BC
  7, OC 3, CC 4). Among them are recognisable sets, for example proliferation genes (BIRC5, TOP2A, CDK1, MYBL2;
  BC stability 0.43 to 0.48, OC 0.43 to 0.56).
- The usage maps of the components form regions on the tissue, also for components matched in null (ii).
- The reconstruction error is 0.82 to 0.84 for data and nulls alike, and falls by 0.008 from K = 2 to 15: most
  of the matrix is counting noise.
- Not converged (2000 iterations): 13 / 4 / 2 of 135 fits per sample, most of them fits of null (i) at K = 2 to
  4; in the data only fits of BC at K = 3.

Checks of the review: the counts of the summary recomputed from `components.csv` (equal); the cosine with the
nulls of three components recomputed from `signed.npz` (equal to four decimals); all 17 figures read.

Reading:

- The structure of z at rung 0 is mostly the lean. Beyond it, BC and OC hold a small number of reproducible
  components and CC nearly none. The count of modules that the data support at rung 0 is about 3, 1 and 0, not
  10 to 15.
- The limit of 0.7 on the stability is strict but the lower components do not form a clear second group; the
  stabilities are continuous from 0.05 to 0.88.
- Many genes of the reproducible components are known for a strongly nuclear or cytoplasmic baseline (splicing
  factors, EEF1G). Whether a component is biology or a property of the segmentation in a tissue region is not
  answered by this step.

## Log

- 2026-11-29 (document created; no code, no results): comments of the advisor on the pathway-level analysis
  (no pooling of raw counts; gene baseline and residual; data-driven modules with an enrichment test; minimal
  adjustments, one at a time, see the signal first). Decisions of the user: a separate, parallel analysis in a
  new folder with the old one untouched; the new score goes to data-driven modules only, not to the 50 curated
  programs; modules per sample, then matched; ladder of two rungs (gene baseline, then cell baseline) with a
  review after each, everything else not planned, kappa excluded; the enrichment test may use the gene programs
  or standard databases; the cell universe stays open. Claude's proposals in the document: the binomial
  framework with the log odds ratio as the score, the two score forms, the two nulls, NMF on the sign-split
  matrix with a check method, the steps.
- 2026-11-29 (clarifications after the user's questions, no change of design): stated in section 3 that the
  score is a residual score at both rungs, that the neighbourhood includes the target cell (local average, not
  a score of the cell alone), and that the module score is an average whose scale does not depend on the number
  of genes while its noise does; the reliability of each module score added to step 1.
- 2026-11-29 (step 0 implemented, run and audited): go-ahead of the user for step 0. Code: `2_ncd/module/`
  with `module_utils.py` and `0_baseline.py`; output `ncd/module/0_baseline/`. Added to the plan of the step: a
  reliability of z over all units (comparable between unit sizes; the reliability of delta is taken over a set
  of units that changes with the size), and the tissue-map genes are taken among genes with at least 0.1
  transcripts per cell. Findings: baselines reproducible between samples (0.82 to 0.84); gene-level NCD 2 to 25 %
  above counting noise, more than half of it specific to the gene; the all-gene component follows the nucleus
  share of the cell area at -0.8 in single cells; pooling neighbours adds little reliability per gene, and
  transcripts of one gene in one cell agree in their compartment well beyond the lean. Results in 13.1; four
  decisions before step 1 with recommendations in 12. The old analysis is untouched (folders listed before and
  after: identical; importing `pathway_utils` had written a bytecode cache into `pathway/`, which was removed and
  is now prevented). Step 1 is not started.
- 2026-11-29 (decisions for step 1, and comprehensive audit of step 0): the user asked what the anchor cells are,
  whether the gene cut-off is a pre-filter, and what the effect size and z are (answers in 8.1, section 2 and
  3.2). Decided by the user: gene cut-off 0.03 transcripts per cell with 0.02 and 0.05 as checks (0.1 is too
  strict); z for the module search and delta for the reported score; units of 20 neighbours with a search on
  single cells as a check; the all-gene component kept at rung 0 and reported as a module. Audit: code cleaned
  (statistics of a unit through one function, tissue-map values computed right after the data set, wide tables
  built once); one defect fixed (single precision of the residuals broke ties in the rank statistics; effect on
  the medians at most 0.02, no statement changed); `cutoff_curve.csv` got the genes kept in all three samples,
  `samples.csv` the Spearman of the baseline with the abundance; two figures corrected. Step 0 rerun in full
  three times in the course of the audit; the tables of the first rerun were identical to those before. New in
  the results: the baseline rises with the abundance of a gene; a second draw of the anchor cells moves the
  medians by at most 0.001. Sections 2, 3, 5, 8 (new 8.1, the procedure of step 0), 9, 10, 11, 12 and 13
  rewritten to the current state. Step 1 is not started.
- 2026-11-30: step 1 designed and split into 1a and 1b (plan approved by the user). Matrix of the module search
  discussed: z (NCD), not expression; the advisor's intent on the matrix is to be confirmed. Step 1a implemented
  (`1a_structure.py`, helpers `anchor_cells`, `z_matrix`, `match_components` in `module_utils.py`), run on a
  subsample and checked (planted module recovered, independent recomputation). Found in development: the sign
  split gives reproducible NMF components from counting noise alone, so data components are matched against
  both nulls and the eigenvalues between halves are the reference. Full run estimated at 2 hours; the user chose
  HGCC: `1a_structure.sh` (3 tasks), `make ncd-module-pull`, local `--assemble`. Results pending.
- 2026-12-02: audit of step 1a before the HGCC run, at the user's request. Corrected: stability half against
  half; components compared on signed loadings (the full loadings do not separate a real module from noise);
  null comparison over every null component; iteration limit 300 to 2000 with the iterations written; thresholds
  applied in the assembly; `logs/` created before `sbatch`; rsync filter of `make ncd-module-pull`. Part A is
  unchanged. Planted module and independent recomputation pass on the final code (8.3). The full run has not been
  submitted.
- 2026-12-02: parallel layout of step 1a revised at the user's question. Before: 3 tasks (one per sample), the
  three data sets one after the other, 8 fits side by side with 2 BLAS threads each (about half of the cores
  idle). Now: 9 independent tasks (sample x data set, own random streams), 16 fits side by side with one thread
  each, long fits first; the comparison with the nulls moved to the assembly. Thread scaling measured locally
  (8.3, item 8).
- 2026-12-02: first HGCC run of step 1a (job 5098595). Task 6 (CC data) failed after 4 seconds in the activation
  of the conda environment (conda's Python could not open a library file of the shared installation on node12:
  a momentary failure of the file system); no failure of the analysis. Eight parts confirmed complete. To be rerun alone by the user. `1a_structure.sh` retries the activation (three tries).
- 2026-12-02: step 1a complete. Task 6 rerun by the user, parts pulled, assembly and review local. Structure
  beyond the lean in BC and OC, little in CC; components both reproducible (0.7) and beyond the nulls: BC 2 to
  3, OC 1 (stable from K = 4 to 15), CC 0 to 1. Results in 13.2. Step 1b waits for the user's decisions.
- 2026-12-25: project folder reorganised around NCD (user). `code/1_exploration/` is now `code/3_ncd/` and `output/1_exploration/` is now `output/3_ncd/`, one subfolder per analysis; the paths in this document are updated, the earlier Log entries keep the paths of their time. Old-to-new path map: `plans/README.md`. This document moved to `plans/old/`.
