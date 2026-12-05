# NCD substates of tumor cells and their link to stress, gene baseline: plan

Status (2026-12-04): step 0 (gene baselines) and step 1 (scores of the curated programs and of single genes,
with the comparison to the plain ratio) are run and audited; results in 13.1 and 13.2. Step 2 (substates) is
split (user, 2026-12-04) into 2a, embedding and clustering on three feature sets (HGCC; implemented and tested
on a subsample, waiting for the user's run), and 2b, review and annotation (local; planned after 2a is back). The analysis was reframed on 2026-12-04 after the talk with the advisor; the
first version (run and audited by 2026-12-02) is the technical record in `ncd_module_exploration_archive.md`,
summarised in section 7. Every script of this task is new and every step is run from the start, one step at a
time, each after the user's go-ahead.

Maintenance rule: the sections hold the latest status and decisions only; superseded text is deleted and the
history is in the Log.

Principle of this document (user, 2026-12-04): every step is specified in full (definitions, parameters,
outputs, how a result is read). The analysis itself is kept lean: no sophisticated checks or side analyses
beyond what a result needs to be trusted.

Companion document: `ncd_module_cell_baseline.md`, the same analysis with a baseline per cell added. The two
tasks are parallel and self-contained. This one comes first. A comparison of the two is added when both are
complete (section 11).

## 1. Question

The advisor wants to see clear signals, as in the earlier subtyping by cytoplasmic expression
(`subtype_exploration.md`, `stress_substate_exploration.md`); which correction is used matters less to him.
For each sample on its own:

1. Do tumor cells fall into substates by their nucleocytoplasmic discordance (NCD)?
2. Do the substates form patterns on the tissue?
3. Do the substates, and the NCD scores behind them, differ with tumor stress?

Which baseline is right is left open; this document uses the simplest one.

## 2. Samples and cells

- Samples: `Xenium_5K_BC`, `Xenium_5K_OC`, `Xenium_5K_CC`. Every step runs per sample; nothing is pooled or
  standardised across samples.
- Cells: all tumor cells with at least one nuclear transcript: BC 97,480, OC 155,852, CC 212,479. This is the
  cell universe of every step. The "active cells" of the pathway analysis are not used: the substates now
  define the groups of cells, and the link to stress is read between substates and over all cells.
- Unit: the single cell. One row of every table and one point of every map is one cell. Genes are grouped;
  cells are never pooled with their neighbours, also not in a check (reason in section 7).
- Genes: the 4972 protein-coding panel genes. Counts: the compartment matrices in
  `data/<sample>/processed_data/` (all decoded transcripts). Gene-level work (the single-gene check) uses the
  abundant genes: at least 0.03 transcripts per cell in the sample.

## 3. The NCD score

For cell i and gene g: c = cytoplasmic transcripts, n = nuclear transcripts, t = c + n.

- Model: c given t is Binomial(t, pi). The model conditions on t, so the depth of a cell and the abundance of
  a gene do not move the expected score; they set its precision only.
- Baseline of a gene: b_g = log(sum of c / sum of n) over all tumor cells of the sample; pi_g = expit(b_g),
  the usual cytoplasmic share of the gene.
- Residual and variance of a gene in a cell:

```
e_ig = c_ig - t_ig * pi_g          v_ig = t_ig * pi_g * (1 - pi_g)
```

  A pair without transcripts has e = 0 and v = 0 and adds nothing. No value is set by hand (the ratio analyses
  needed the fixed values 0, 1 and 10).
- Score of a gene group G in a cell, two forms from the same sums over the genes of G:

```
z     = sum of e / sqrt(sum of v)   variance 1 under the model, the same noise in every cell
delta = sum of e / sum of v         one-step estimate of the shift of the log ratio c / n against the baseline
```

  Positive: the group is more cytoplasmic in this cell than usual; negative: more nuclear. z has the value 0
  where the cell has no transcript of the group; delta has no value there.
- How the score sums across genes. It is not an average of gene-level scores: the residuals and the variances
  are summed over the genes first. In terms of the gene-level scores z_g = e_g / sqrt(v_g) and delta_g = e_g /
  v_g this is a weighted combination, z = sum of sqrt(v_g) z_g / sqrt(sum of v_g) and delta = sum of v_g delta_g
  / sum of v_g. Since v_g = t_g pi_g (1 - pi_g), the weight of a gene follows its transcripts in the cell: a
  gene without transcripts adds nothing, a gene with many dominates. This is the most precise weighting if all
  genes of the group shift by the same amount. All genes enter with sign +1.
- Equal weight per gene (second way of summing, used as a feature set of step 2): sum of z_g over the genes of
  the group with a transcript in the cell / sqrt(their number m); 0 where m = 0. Variance 1 under the model;
  every detected gene counts the same. A gene seen in one compartment only in the sample (v = 0) is not counted.
- Roles: z is the input of the clustering; delta is the reported size of the shift and the quantity
  correlated with stress. Step 1 supports these roles (13.2).
- The lean: the same score over all genes. It is the cell-wide tendency to the cytoplasm or to the nucleus.

## 4. Gene groups (features)

Both tasks use the same features (user, 2026-12-04):

- The 46 primary curated programs of the pathway analysis (`output/1_exploration/ncd/pathway/0_programs/`, read
  only). The 4 compact programs are dropped; they are nested in primary ones. All genes of a program enter its
  score with sign +1.
- Reference: the lean is reported beside every result and is not a clustering feature.
- Data-driven modules are not used. Their identification is a later exploratory step (section 9).

How to read the features: programs share genes, and every program contains the lean, so the program scores are
correlated with each other. Every figure of substates states what a substate shows beyond the lean.

## 5. Steps

All scripts are new. Each step is implemented, run, audited and reviewed before the next.

| Step | Script | Where | State |
|---|---|---|---|
| 0 Baseline | `gene_baseline/0_baseline.py` | local, 13 s | run and audited 2026-12-04 |
| 1 Scores | `gene_baseline/1_scores.py` | local, 5 min | run and audited 2026-12-04 |
| 2a Embedding and clustering | `gene_baseline/2a_embedding.py` + `.sh` | HGCC, array of 9 tasks | implemented, tested on a subsample; to be run by the user |
| 2b Review and annotation | planned after 2a | local | to do |
| 3 Stress | `gene_baseline/3_stress.py` (planned) | asked then | to do |
| 4 Summary | `gene_baseline/4_summary.py` (planned) | local | to do |

### 5.0 Step 0: gene baselines

Per sample, over all tumor cells:

1. Per gene: sums of c, n and t; cells with the gene; transcripts per cell; b_g and pi_g (section 3); flag
   `abundant` for at least 0.03 transcripts per cell.
2. Agreement between samples: Spearman and mean difference of b_g on the genes with at least 200 transcripts
   in both samples.
3. Figures: distribution of pi_g per sample; the 25 most nuclear and the 25 most cytoplasmic genes (among
   genes with at least 2000 transcripts); b_g of one sample against another.

Output: `gene_table.csv`, `baseline_agreement.csv`, `samples.csv`, `summary.txt`, three figures.

### 5.1 Step 1: scores

Per sample, every tumor cell, baselines as in step 0. Single cells only.

1. Features: the 46 programs (counts C, N and the sums of e and v over the genes of a program; primary
   analysis); the abundant single genes (check); the lean (all genes).
2. Scores of a feature in a cell: z and delta (section 3), and for comparison the plain ratio with the rules
   of the raw-ratio analysis: C / N, limited to 10; a cell with cytoplasmic transcripts only gets 10, with
   nuclear transcripts only 0, an empty cell 1; used as log2 with the floor 1 / 10 (rule values -3.32, 0,
   +3.32).
3. Class of every cell for a feature: empty, nucleus only, cytoplasm only, two-sided. The plain ratio has a
   real value in the two-sided cells only; z has no information in the empty cells only.
4. Per feature (one row per program, one row per gene): shares of the four classes; share of the cells where
   the plain ratio is set by a rule (all but the two-sided cells); median transcripts per cell; for a program
   the number of its genes on the panel; agreement between two halves of the transcripts (every transcript to half 1 with probability 0.5,
   both halves scored against the baselines of all transcripts; Spearman over all cells), for z and for the
   log2 ratio. Programs also: Spearman of z with the lean and with the transcripts of the program in the cell.
5. A program with an agreement of z below 0.1 is marked weak for the later figures, not dropped.

Output: `<sample>_scores.npz` (cells x programs: z and delta; lean; transcripts of the cell),
`program_table.csv`, `gene_table.csv`, `level_summary.csv` (programs against single genes, medians),
`summary.txt`. Figures: `classes.png` (classes per program and for the typical gene), `ratio_vs_residual.png`
(distribution of the log2 ratio and of z by class, programs and genes), `agreement.png` (agreement of z
against that of the ratio), `program_scores.png` (agreement, relation to the lean and to the transcripts per
program).

### 5.2 Step 2: substates

Split into 2a (computation, HGCC) and 2b (review and annotation, local).

**Feature sets** (user, 2026-12-04), each per sample:

| Set | Features | Value in a cell | Preparation |
|---|---|---|---|
| `pooled` (main) | 46 programs | z from the sums of e and v over the genes of the program (section 3) | each program standardised over the cells |
| `equal` | 46 programs | the equal-weight score (section 3) | each program standardised over the cells |
| `genes` (standing check) | the abundant genes (2209 / 2512 / 1613) | gene-level z; 0 where the gene has no transcript | not rescaled (the noise is already the same for every gene; rescaling would inflate rare genes), kept sparse |

**Step 2a: embedding and clustering** (`2a_embedding.py --sample i --features <set>`; `2a_embedding.sh`).

Grid of settings per sample and feature set (user's go-ahead for more settings, 2026-12-04):

| | Program sets (`pooled`, `equal`) | `genes` |
|---|---|---|
| Components used for the graph | 2, 5, 10, 15, 30 | 5, 10, 30, 50 |
| Neighbours | 15, 30 | 15, 30 |
| Resolutions | 0.1, 0.2, 0.3, 0.4, 0.6, 0.8, 1.0, 1.5, 2.0 | the same |

Reason for the grid: on the subsamples the first component of the program sets holds 36 to 48 % of the variance
(the lean) and components 2 to 20 fall smoothly from about 3 % to 1.3 % (a feature without structure would hold
1 / 46 = 2.2 %); for the single genes the first holds 2 to 3 % and the others under 0.6 %. How many components
enter the graph decides how much noise the clustering sees, so it is not fixed in advance.

1. Counts and baselines as in steps 0 and 1. Three versions of the data: all transcripts, and the two halves
   of the transcripts (every transcript to half 1 with probability 0.5; both halves scored against the
   baselines of all transcripts). The feature matrix of the set for each version. For `pooled` the matrix of
   all transcripts is asserted equal to the stored scores of step 1 when that file is present.
2. Stage 1, per version: PCA of the feature matrix (a sparse matrix is centred implicitly, not densified) with
   the largest number of components of the grid (30 or 50); the share of every component in the total variance
   is saved. Every setting uses the leading components of this one PCA.
3. Stage 2, per setting (components x neighbours: 10 for the program sets, 8 for `genes`) and version:
   neighbour graph, Leiden clustering at the nine resolutions (Louvain if leidenalg is missing in the
   environment; the method is written to `done.txt`); UMAP for all transcripts.
4. Parallelisation: SLURM array of 9 independent tasks (task id = 3 x sample + set; 16 cores, 64 G, limit 8 h).
   Within a task, stage 1 runs as three processes; stage 2 runs its 30 (24) jobs in a pool of cores / 2
   processes with 2 threads each (the clustering uses one thread). The threads per job are fixed: the
   approximate neighbour search gives a slightly different graph with another number of threads (2 of 437,000
   edges on a subsample), and the clustering then differs (13.3). Random streams: cells of a quick run from
   `[SEED, sample]` (the same cells for every set), halves from `[SEED, sample, set]`.
5. Output `2a_embedding/parts/<sample>/<set>/`: `cells.csv.gz` (cell ids), `labels.npz` (per setting and
   version, cells x resolutions), `umap.npz` (per setting), `pca.npy` (all transcripts), `pca_variance.csv`,
   `clusters.csv` (sizes), `done.txt`. A run empties its own part only. Nothing else is computed in 2a.

Tested 2026-12-04 on 20,000 cells per sample (all 9 tasks) and with the largest task at full size locally (13.3).

**Step 2b: review and annotation** (local; implemented after the results of 2a are back).

Review of the resolutions, per sample and set: number and sizes of the substates; agreement of the labels
between the two halves; how much the lean alone reproduces (agreement with a split of the cells by the lean
into the same number of groups); agreement between the three sets. One resolution per sample and set is then
fixed in the configuration of the script.

Annotation of a substate, by NCD and not by expression:

1. Lean level: cytoplasm-leaning, nucleus-leaning or neutral, from the mean lean of the substate against the
   sample.
2. Programs beyond the lean: over all cells, each program score is fitted on the lean (straight line); the
   mean of what is left in the substate is the program's shift beyond the lean. The label names the one or
   two programs with the largest such shift, with direction (to the cytoplasm, to the nucleus). The substates
   of all three sets are described with the same pooled program scores, so the sets can be compared.
3. The thresholds are fixed in the configuration of the script after the review by Claude; the user does not
   label by hand.
4. Shown beside each substate as context, not used for the label: expression of the programs, depth, nucleus
   share of the cell area, position on the tissue. For the `genes` set also the leading genes of each substate
   (a gene-level z is non-zero only where the gene has a transcript, so such substates can follow expression;
   the context shows it).

Figures: UMAP coloured by substate and by the lean; tissue map of the substates; heat map substates x programs
(mean z, and the shift beyond the lean); cell characteristics per substate; sizes of the substates.

### 5.3 Step 3: stress

Stress sources (unchanged): the cached table `output/1_exploration/stress/stress_axes/stress_scores.csv`, 26
single axes (18 environmental, 8 expression-based) and 10 composites (6 environmental, 4 expression-based),
z-scored within the sample; the environmental sources are the main interest and every source is flagged.

1. Substates x stress: mean of each source per substate, and the effect size of the substates on the source
   (epsilon squared).
2. Programs x stress: Spearman of delta of each program with each source, over all tumor cells with a value.
   The lean as reference row.
3. Intervals: resampling of tissue blocks.
4. Single-gene check: for each program with a link to a source, the same correlation for its genes one by
   one, to see whether several genes carry it or one.

Figures: heat map substates x stress; heat map programs x stress; tissue maps of the substates beside the
leading sources.

Dropped against the pathway analysis: the correlation in data redrawn without NCD, cell universes other than
all tumor cells, the relative ratio, neighbourhood sizes.

### 5.4 Step 4: summary

One figure per sample for the advisor (tissue map of the substates, heat map substates x programs, stress
profile of the substates) and a short text on what the three samples share.

### 5.5 Checks kept

| Result | Check |
|---|---|
| Scores (step 1), substates (step 2) | agreement between two halves of the transcripts |
| Substates (step 2) | how much the lean alone reproduces |
| Stress links (step 3) | intervals from resampling tissue blocks |
| Substates and stress links (steps 2 and 3) | single genes as features (standing check of both tasks) |

## 6. Figures

Every step ships its figures at 300 dpi, also for negative results, in the style of the earlier subtyping. The
figures of each step are listed with the step (section 5).

## 7. What is known from the first version

Numbers and procedures are in `ncd_module_exploration_archive.md` (its 13.1 and 13.2). Values in the order BC /
OC / CC.

- Gene baselines differ widely between genes and agree between the samples (Spearman 0.82 to 0.84).
- One gene in one cell carries little: a typical gene has a transcript in 8 / 10 / 6 % of the cells.
- The lean is reliable in single cells (agreement between two halves of the transcripts 0.92 / 0.92 / 0.85)
  and follows the nucleus share of the cell area (Spearman -0.83 / -0.78 / -0.83).
- Pooling neighbours adds little for a single gene (agreement 0.062 in one cell, 0.077 in 51 cells, BC). This
  is why genes are grouped and cells are not pooled.
- Data-driven modules were searched on units of 20 neighbours; few held up (section 9).

## 8. Limits, stated up front

- With the gene baseline alone, a score that sums many genes contains the lean. The substates will largely
  order the cells by the lean, and the lean follows the nucleus share of the cell area. How much of this is
  biology is open; it is the reason for the companion task.
- A link between substates and stress can pass through cell geometry (for example crowded regions with small
  cells). Step 2 reports lean and nucleus share per substate so that this is visible.
- A score of one program in one cell rests on few transcripts (median 5 to 10.5 for the median program, 2 for
  the smallest in CC), so its agreement between two halves of the transcripts is moderate (0.14 to 0.62; 13.2).
- z grows with the number of transcripts for the same shift, so substates found from z could follow the
  expression of the programs. Step 1 found no such relation (Spearman of z with the transcripts of the program
  between -0.15 and +0.13).
- The correlations of the pathway analysis were weak (0.1 to 0.4 in size); weak correlations here are not a
  failure by themselves (user, 2026-11-28).

## 9. Later exploratory step: data-driven modules (not part of the sequence)

Idea: find, from the NCD score matrix itself, sets of genes whose NCD moves together across cells, and use them
as features beside or in place of the curated programs. In the advisor's words it is a co-expression analysis
of the NCD scores, so the method is open. It is taken up only after the sequence above has been run, on the
user's decision, in either task.

What was tried:

- First version, units of a cell with its 20 nearest tumor cells, NMF of [z+, z-] for 2 to 15 components,
  judged against data redrawn without NCD and with the lean only: reproducible and in neither redrawn data
  set were BC 2 to 3, OC 1, CC 0 components. The clearest was in OC: BCL6, CCN2, CCN1, DIS3L2 to the cytoplasm
  against SRSF1, HNRNPD, HNRNPM, HNRNPH1. A planted module was recovered (29 of 30 genes). Record: the archive
  document, 13.2.
- This task, single cells (2026-12-04; 20,000 cells per sample, K = 3, 5, 8). The same factorisation fails:

  | Test | Expected | Found |
  |---|---|---|
  | Stability between two halves of the transcripts alone | few components pass | at K = 8, 5 of 8 (BC) and 8 of 8 (CC) pass; in data redrawn without NCD 7 of 8 and 8 of 8 |
  | With the two redrawn data sets as filter and tag: modules in the data at K = 3 / 5 / 8 | | BC 3 / 3 / 4, OC 3 / 5 / 7, CC 1 / 4 / 2, all but two (OC) found in the lean-only data |
  | Specificity: data redrawn without NCD treated as the data | no module | BC 1 / 4 / 4; CC 3 / 1 (K = 5 / 8) |
  | Power: 30 genes shifted by 1 on the log ratio scale in a third of the cells (BC) | the planted genes form a module | at most 2 of the 30 genes among the 30 largest loadings of a component (7 of 30 at a shift of 2) |

  Reason: in single cells most gene-cell pairs hold one transcript, so z takes one of two fixed values per
  gene and [z+, z-] is close to the matrix of cytoplasmic and nuclear counts; the factorisation finds the
  expression programs of the cells.

What a future attempt has to pass before its result is read: no module in data redrawn without NCD, and a
planted module is found. Since one gene in one cell carries little, an attempt in single cells is unlikely to
pass without some pooling.

Archived code: `code/1_exploration/2_ncd/module/old/module_search_single_cells/` (step script, test script,
the helper version they used); first version in `module/old/`.

## 10. Decisions

| Date | Decision | By |
|---|---|---|
| 2026-12-04 | Two separate tasks for the two baselines; the gene baseline first; comparison after both | user and advisor |
| 2026-12-04 | The criterion is clear signals: substates with a spatial pattern and their link to stress | advisor |
| 2026-12-04 | Steps and results are described in full technical detail; unnecessary sophisticated checks and analysis steps are left out | user |
| 2026-12-04 | Unsupervised clustering of tumor cells is back | user |
| 2026-12-04 | Features of both tasks: the 46 primary curated programs. The identification of data-driven modules is removed from the sequence and kept as a later exploratory step (section 9); steps renumbered 0 to 4 | user |
| 2026-12-04 | The 4 compact programs are dropped (nested in primary ones) | user |
| 2026-12-04 | Group in one direction only: gene groups in single cells; no pooling of cells, also not in a check | user |
| 2026-12-04 | Single genes always run as a check, in single cells | user |
| 2026-12-04 | All tumor cells are the universe; no active cells | user |
| 2026-12-04 | Every script rewritten, every step rerun; parts of the first version may be borrowed; the first version is archived | user |
| 2026-12-04 | Step 2 clusters on three feature sets: the pooled program score (main), the program score with equal weight per gene, and the single-gene scores; all as z. Step 2 is split into 2a (embedding and clustering, HGCC, 9 parallel tasks) and 2b (review and annotation, local, implemented after 2a is back) | user |
| 2026-11-29 | Genes with at least 0.03 transcripts per cell for gene-level work | user |

## 11. Open points

- z is the clustering input (user, 2026-12-04, three feature sets); delta as the reported score and the
  quantity correlated with stress: confirmed with step 3.
- Number of substates (resolution): set at the review in step 2b.
- Comparison with the cell-baseline task: a step of its own once both are complete.
- A pooled analysis across samples is not planned.

## 12. Code and output

- Code: `code/1_exploration/2_ncd/module/gene_baseline/` (steps) and `code/1_exploration/2_ncd/module/shared/`
  (helper `residual_utils.py`, shared with the companion task). Scripts run from their own folder. Output:
  `output/1_exploration/ncd/module/gene_baseline/`, one numbered folder per step; the helper refuses to write
  outside `ncd/module/gene_baseline/` and `ncd/module/cell_baseline/`.
- Archive (not in git, not run again): the first version, scripts in `code/1_exploration/2_ncd/module/old/` and
  outputs in `output/1_exploration/ncd/module/old/`; the module search in single cells, scripts in
  `module/old/module_search_single_cells/` (no outputs kept).
- The pathway analysis, the two ratio analyses and their outputs are not touched; the program list and the
  stress table are read only.

## 13. Results

### 13.1 Step 0: gene baselines (2026-12-04)

Run: `0_baseline.py`, local, 13 s, all tumor cells. Output `gene_baseline/0_baseline/`. Values in the order BC /
OC / CC.

| | BC | OC | CC |
|---|---|---|---|
| Tumor cells | 97,480 | 155,852 | 212,479 |
| Transcripts (4972 coding genes) | 34,388,719 | 77,140,751 | 42,303,029 |
| Cytoplasmic share of all transcripts | 0.454 | 0.458 | 0.545 |
| Abundant genes (at least 0.03 transcripts per cell) | 2209 | 2512 | 1613 |
| SD of b over the genes with at least 200 transcripts | 0.80 | 0.71 | 0.67 |

- 1319 genes are abundant in all three samples.
- The baselines differ widely between genes (SD of b 0.7 to 0.8), so a gene baseline is needed.
- Agreement of b between samples (genes with at least 200 transcripts in both): Spearman 0.84 (BC-OC, 4842
  genes), 0.82 (BC-CC, 4656), 0.84 (OC-CC, 4691).
- CC leans to the cytoplasm as a whole: b is higher by 0.47 (against BC) and 0.38 (against OC) on average. BC
  and OC differ by 0.09. Within a sample this has no effect, because each sample has its own baselines.
- `baseline_distribution.png`: over the genes with at least 200 transcripts, pi has two modes (near 0.15 and
  near 0.5; 0.55 in CC); the abundant genes have one mode.
- `baseline_extremes.png` (genes with at least 2000 transcripts): among the 25 most nuclear genes of every
  sample are LENG8, LTB4R2, PABPC1L, TOMM40 and U2AF1; among the 25 most cytoplasmic of every sample is YWHAZ
  only (POSTN, LDHA, PEG10, SOD1, RAN, RAB8A and DNAJA1 in BC and OC).

Audit (2026-12-04): c, n and b of all genes of OC recomputed from the count matrices without the helper (equal;
b to 4e-16); counts, pi and b of all 14,916 sample-gene rows identical to the first version
(`old/0_baseline/gene_table.csv`); every number and gene name above recomputed from the output tables; the
three figures read. The step holds only the procedure of 5.0.

### 13.2 Step 1: scores (2026-12-04)

Run: `1_scores.py`, local, 5 min, all tumor cells, 46 programs (35 to 187 genes on the panel, median 94.5) and
2209 / 2512 / 1613 single genes. Output `gene_baseline/1_scores/`. Values in the order BC / OC / CC.

A. Empty and one-sided cells (`classes.png`, `level_summary.csv`; median over the features):

| | Programs | Single genes |
|---|---|---|
| Empty | 2.2 / 0.3 / 4.2 % | 92.4 / 90.5 / 94.2 % |
| Nucleus only | 8.2 / 4.5 / 9.2 % | 4.1 / 5.1 / 2.6 % |
| Cytoplasm only | 8.8 / 2.7 / 14.1 % | 3.0 / 3.9 / 3.1 % |
| Two-sided (the plain ratio has a real value) | 80.7 / 92.4 / 72.4 % | 0.3 / 0.4 / 0.2 % |
| Plain ratio set by a rule | 19.3 / 7.6 / 27.6 % | 99.7 / 99.6 / 99.8 % |
| Median transcripts per cell | 7.5 / 10.5 / 5.0 | 0 |

- For a single gene the plain ratio is a rule value in practically every cell. Grouping genes into programs
  gives a real ratio in 72 to 92 % of the cells for the median program (41 % for the weakest program, DNA
  repair in CC; 99.8 % for the best in OC).
- The one-sided cells remain for the programs: 17 / 7 / 24 % of the cells of the median program (nucleus only
  plus cytoplasm only), at most 33 / 29 / 41 %. With the empty cells, the plain ratio is set by a rule in 19 /
  8 / 28 % of the cells of the median program and in up to 59 % (DNA repair, CC).

B. Residual-based score against the plain ratio (`ratio_vs_residual.png`, `agreement.png`):

- What changes. The plain ratio puts every one-sided cell on one of two fixed values and every empty cell on
  a third, whatever the number of transcripts: three spikes holding 19 / 8 / 28 % of the cells of the median
  program. z spreads the one-sided cells by their evidence (a cell with one nuclear transcript near -1, a cell
  with many further out), so they join the distribution of the two-sided cells; only the empty cells stay at
  one value (0). For the programs the distribution of z is smooth and close to a bell shape.
- What does not change. For a single gene z is still nearly discrete: 90 to 94 % of the cells are empty, and a
  cell with one transcript takes one of two values fixed by the gene. The residual-based score removes the
  hand-set values; it does not create information.
- Agreement between two halves of the transcripts (Spearman over the cells; median over the features):

  | | Programs | Single genes |
  |---|---|---|
  | z | 0.317 / 0.272 / 0.223 | 0.062 / 0.035 / 0.054 |
  | log2 plain ratio | 0.292 / 0.246 / 0.188 | 0.063 / 0.036 / 0.055 |

  z agrees better than the ratio for all 46 programs in every sample, by a small margin (median gain 0.02 /
  0.02 / 0.03, largest 0.06 in CC). For single genes there is no gain: the plain ratio agrees marginally better
  (median difference 0.001; z is the better one for 22 % of the genes in every sample). The large step is from genes to programs (0.04 to 0.06 against 0.22 to 0.32), not from the ratio to the residual.

C. The program scores (`program_scores.png`, `program_table.csv`):

- Agreement of z between the halves: 0.20 to 0.61 (BC), 0.14 to 0.62 (OC), 0.14 to 0.39 (CC). Best: Estrogen
  response, ER stress, Translation (BC); Translation, MYC targets, E2F targets (OC); Translation, E2F targets,
  MYC targets (CC). Lowest: Fatty acid metabolism, DNA repair (BC); KRAS signalling up, IL6/JAK/STAT3
  signalling (OC); Cholesterol homeostasis, DNA repair, TGF-beta signalling (CC). No program is below 0.1, so
  none is marked weak.
- The lean itself agrees at 0.935 / 0.921 / 0.865.
- Every program follows the lean: Spearman of z with the lean 0.49 to 0.85 (BC), 0.43 to 0.86 (OC), 0.38 to
  0.72 (CC); medians 0.64 / 0.62 / 0.54. The programs with the best agreement are those closest to the lean
  (Spearman 0.99 between the two columns over the programs, in every sample).
- z hardly follows the expression of the program: Spearman with its transcripts in the cell between -0.15 and
  +0.13 (medians -0.03 / +0.06 / 0.00).

Reading:

- Programs in single cells give a usable score: a real ratio in most cells, a smooth residual-based score, and
  a moderate agreement between halves (the median program has 5 to 10.5 transcripts in the median cell).
- Against the plain ratio the residual-based score is cleaner (no fixed values) and slightly more
  reproducible; it is not a large gain in reproducibility.
- The program scores are to a large part the lean. Substates from these scores will first of all order the
  cells by the lean (limit stated in section 8); what a substate shows beyond the lean has to be read from the
  shift beyond the lean (5.2).
- z as the clustering input is supported: it has a value in every cell, the same noise everywhere, and it does
  not follow expression. delta has no value in the empty cells (0.3 to 4.2 % of the cells of the median
  program) and is noisy where transcripts are few.

Audit (2026-12-04): the script and the helper read line by line (every helper function is used by step 0 or
1; every output column and figure belongs to 5.1; no side analysis). Recomputed from the count matrices without
the helper: z, delta, class shares and median transcripts of one program (Hypoxia in OC; DNA repair in CC, there
also the Spearman with the lean and with the transcripts), the class shares of one gene (HNRNPD, OC and CC), the
lean and the depth: equal (z and delta to 1e-6, stored in single precision). Agreement between halves recomputed with
the step's halves (Hypoxia, BC: 0.3636 for z, 0.3322 for the ratio, equal) and with other random halves (DNA
repair and HNRNPD, CC: within 0.001). The step rerun after the clean-up of the script gives the same tables and
score matrices. Every number above recomputed from the output tables; four statements corrected (Log). The
share of two-sided cells agrees with the pathway analysis (72 to 92 %). The four figures read.

### 13.3 Step 2a: embedding and clustering (not run at full size on HGCC yet)

Tests and audit before the hand-over (2026-12-04), no result of the analysis:

- The gene-level z, the equal-weight score and the pooled score recomputed in plain numpy (OC subsample):
  equal to 1e-14. The PCA against scikit-learn (dense and sparse input): variance shares and scores equal to
  1e-12. The `pooled` features equal the stored scores of step 1.
- All 9 tasks on 20,000 cells per sample run through with the grid. The largest task (CC, `genes`,
  212,479 cells, 24 jobs) at full size locally on 8 cores (4 processes): 89 min; memory about 4 G for the main
  process and up to 5 G per worker, so about 45 G for a task with 8 workers. Expected on HGCC with 16 cores:
  under 1 h per task. The local output was removed, so that `2a_embedding/` holds the HGCC run only.
- Reproducibility. Two runs with the same number of threads give identical graphs and labels. With 2 against 4
  threads the neighbour graph differs in 2 of 437,000 edges (BC subsample, `pooled`, 15 components) and the
  labels agree only partly (adjusted Rand index 0.77 at resolution 0.4, 0.67 at 1.0). The threads per job are
  therefore fixed in the script. It also shows that on a subsample the partition at these resolutions is
  sensitive to a minimal change of the graph, as expected when cells form a continuum along the lean; the
  agreement between the two halves in 2b is the measure that decides which settings give stable substates.
- Seen on the subsample (OC), to be checked on all cells in 2b: the pooled and the equal-weight score of a
  program are close (Pearson 0.99, median over the programs).

## Log

- 2026-12-04: analysis reframed after the talk with the advisor. The single plan document
  (`ncd_module_exploration.md`) is archived; this document and `ncd_module_cell_baseline.md` replace it.
  Dropped from the plan: the adjustment ladder as one sequence, the search for 10 to 15 modules with enrichment
  and matching across samples, units of 20 neighbours.
- 2026-12-04: document revised after the user's questions. Modules are not filtered by the lean; no pooling of
  cells anywhere; clustering settings by feature set; annotation by NCD; procedures written out per step;
  the simulated nulls and other side analyses dropped. The first version's scripts and outputs moved to
  `old/`. Step 0 started.
- 2026-12-04: step 0 run with new code (`shared/residual_utils.py`, `gene_baseline/0_baseline.py`); baselines
  identical to the first version.
- 2026-12-04: audit of step 0. Removed from the step: a second gene set in the agreement, the SD of the
  difference, the median pi, and helper functions not used yet (residuals, scores, halving, cell table).
  Corrected in the results of step 0: the genes named as shared extremes (CYTH2 is not among the most nuclear
  in BC); numbers that did not come from the step's output removed. Column `in_search` renamed `abundant`.
- 2026-12-04: module search (then step 1) implemented and tested on a subsample; not submitted. Stability between transcript halves
  is reached by data without NCD as well, so the criterion is invalid in single cells (now section 9). Decision
  of the user pending.
- 2026-12-04: second test of the module search with the two redrawn data sets (user's go-ahead). The search fails
  specificity (modules in data without NCD) and power (planted module not found) in single cells. Not run on
  HGCC. The advisor's fallbacks recorded.
- 2026-12-04: the module search is removed from both tasks (user): features are the 46 primary curated programs;
  steps renumbered (scores 1, substates 2, stress 3, summary 4); the tests of the search and their numbers
  moved to section 9 as a later exploratory step; scripts archived; the helper module back to what step 0 needs.
- 2026-12-04: step 1 (scores) run with the two comparisons asked by the user (residual-based score against the
  plain ratio; single genes against programs). Results in 13.2.
- 2026-12-04: audit of step 1. No error in the code; clean-up without effect on a number (an axis limit set
  twice, the ordering of the level table). Corrected in 13.2: the share of one-sided cells of the programs (17 /
  7 / 24 %, not 8 to 28 %, which is the share with the empty cells); the best program in OC (99.8 %, not 100 %);
  the best and lowest programs by agreement, now per sample; single genes (the plain ratio agrees marginally
  better, not equally). Sections 3, 5.1, 8 brought in line with the results.
- 2026-12-04: step 2 specified with the user: the summation across genes written out (section 3); three feature
  sets (pooled, equal weight per gene, single genes); split into 2a (HGCC) and 2b (local, later). Step 2a
  implemented (`2a_embedding.py`, `2a_embedding.sh`, `make ncd-module-push` for the program list) and tested on
  a subsample; handed to the user for the run on HGCC.
- 2026-12-04: second audit of step 2a before the HGCC run. Fixed: the clustering package is checked at the start
  of a run; memory and time request raised (16 cores, 64 G, 8 h). Extended with the user's go-ahead to a grid
  (components used, neighbours, nine resolutions), computed in two stages inside each of the 9 array tasks;
  labels and UMAPs stored per setting (`labels.npz`, `umap.npz`). Found: the labels depend on the number of
  threads of the neighbour search; threads per job fixed at 2.
