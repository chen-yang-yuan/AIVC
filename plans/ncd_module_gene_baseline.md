# NCD substates of tumor cells and their link to stress, gene baseline: plan

Status (2026-12-05): concluded. All steps are run and audited: step 0 (gene baselines; 13.1), step 1 (scores of
the curated programs and of single genes; 13.2), step 2a (embedding and clustering on three feature sets, HGCC;
13.3), step 2b (selection of the clustering and annotation of the substates; 13.4, 13.5), step 3 (substates
against tumor stress; 13.6) and step 4 (summary; 13.7). Conclusions in section 14. The cell-baseline task and
the comparison of the two tasks are separate and wait for the user's go-ahead. The analysis was reframed on 2026-12-04 after the talk with the advisor; the
first version (run and audited by 2026-12-02) is the technical record in `old/ncd_module_exploration_archive.md`,
summarised in section 7. Every script of this task is new and every step is run from the start, one step at a
time, each after the user's go-ahead.

Maintenance rule: the sections hold the latest status and decisions only; superseded text is deleted and the
history is in the Log.

Principle of this document (user, 2026-12-04): every step is specified in full (definitions, parameters,
outputs, how a result is read). The analysis itself is kept lean: no sophisticated checks or side analyses
beyond what a result needs to be trusted.

Companion document: `old/ncd_module_cell_baseline.md`, the same analysis with a baseline per cell added. The two
tasks are parallel and self-contained. This one comes first. A comparison of the two is added when both are
complete (section 11).

## 1. Question

The advisor wants to see clear signals; which correction is used matters less to him. For each sample on its
own:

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

- The 46 primary curated programs of the pathway analysis (`output/3_ncd/pathway/0_programs/`, read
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
| 2a Embedding and clustering | `gene_baseline/2a_embedding.py` + `.sh` | HGCC, array of 9 tasks, 0.5 to 3.2 h each | run and checked 2026-12-05 |
| 2b Selection of the clustering | `gene_baseline/2b_selection.py` | local, 2 min | run 2026-12-05; proposal confirmed by the user |
| 2b Annotation (initial run, audit, final run) | `gene_baseline/2b_annotation.py` | local, 2.5 min | audited, final run 2026-12-05 |
| 3 Stress | `gene_baseline/3_stress.py` | local, 2 min | run and audited 2026-12-05 |
| 4 Summary | `gene_baseline/4_summary.py` | local, 25 s | run 2026-12-05 |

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

Split into 2a (computation, HGCC) and 2b (selection of the clustering and annotation, local).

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

**Step 2b: selection of the clustering and annotation** (local). Three runs: selection, initial annotation,
final annotation after an audit. Substates driven by the cell-wide lean are the expected result of correcting
the gene baseline only; they are reported as they are and labelled as lean-driven (user, 2026-12-05).

Run 1, selection (`2b_selection.py`). Per sample and feature set, for every setting and resolution of the grid:

| Quantity | How | Read as |
|---|---|---|
| Number of substates, smallest share | labels on all transcripts | size of the partition |
| Agreement between halves | adjusted Rand index of the half-1 and half-2 labels | does the partition repeat |
| Repeatability of a substate | Jaccard overlap of the substate (all transcripts) with its best match in each half; it repeats when both are at least 0.3 (the threshold of the earlier NCD reviews) | does this substate repeat |
| Lean, held out | share of the variation of the lean of half 2 that lies between the clusters of half 1, and the reverse; mean | how much of the partition is the lean |
| Programs beyond the lean, held out | the same for each program score after the lean is taken out (straight-line fit within the half); median and largest over the 46 programs; the value on the clusters' own half beside it | does the partition hold anything beyond the lean |

Beside the grid, per sample and set: the correlation over the cells of the scores of half 1 with those of half
2, for the lean, the program z and the program z beyond the lean (`halves_correlation.csv`); it shows how much
of a score of one cell repeats.

The held-out quantities use the pooled program z and the lean of the halves for all three feature sets. The
halves are redrawn with the random streams of 2a; the script checks that they are the same halves (the clusters
of a half fit the lean of their own half better than that of the other half) and that the scores of all
transcripts equal those of step 1. Why held out: the clusters of a half are formed on the noise of that half,
so a program profile read on the same half is partly an effect of the partition itself.

Rule of the proposal:
- Setting: all components computed in 2a (30 for the program sets, 50 for `genes`) and 30 neighbours, the same
  for the three samples. Among the settings with 5 or more components, what repeats shows no order by the
  number of components or neighbours (13.4); this one has a clustering in which every substate repeats in
  every sample and set, and needs no choice of the number of components. (The first rule, the setting with the best agreement between halves at 3
  to 6 substates, was dropped: the differences between settings were smaller than the scatter between
  neighbouring resolutions, and it gave a different setting for every sample.)
- Resolution: within the setting, the largest number of substates at which no substate is under 1 % of the
  cells and every substate repeats; ties to the higher smallest overlap.

Output `2b_selection/`: `grid.csv` (one row per sample, set, setting, resolution), `substates.csv` (overlap of
every substate with the halves), `settings.csv` (per setting, the largest number of substates that all
repeat), `proposal.csv`, `halves_correlation.csv`, `summary.txt`; figures `substates.png`, `agreement.png`, `repeatable.png`, `lean.png`,
`programs.png` (panels sample x set, one line per setting, the proposal marked).

Runs 2 and 3, annotation (`2b_annotation.py`). The clustering confirmed by the user is fixed in the `CONFIG`
of the script (per sample and set: setting and resolution); the labelling thresholds are constants beside it,
with the date and reason of the changes of the audit. No substates are merged and no label is overridden.
Substates are numbered S1, S2, ... by increasing mean lean.

Label of a substate, by NCD and not by expression; the user does not label by hand:

1. Lean level, from the mean lean of the substate in SD of the sample: strongly nucleus-leaning (below -1.5),
   nucleus-leaning (-1.5 to -0.5), slightly nucleus-leaning (-0.5 to -0.25), neutral, slightly
   cytoplasm-leaning (0.25 to 0.5), cytoplasm-leaning (0.5 to 1.5), strongly cytoplasm-leaning (above 1.5).
   The mean lean is written into the label ("S2 Slightly nucleus-leaning (-0.42 SD)"), so two substates of the
   same level stay distinct and a value at a cut is visible.
2. Programs beyond the lean, only if confirmed. Each program score is fitted on the lean over all cells
   (straight line); the mean of what is left in a substate is its shift (in SD). A program enters the label
   (at most two, with direction) only if the held-out shift agrees: the best match of the substate among the
   clusters of half 1 shows the shift in the scores of half 2 and the reverse, same sign. Thresholds: 0.2 SD
   on all transcripts and 0.1 SD held out (kept at the audit). Unconfirmed shifts are shown in the heat map,
   without a mark.
3. Single gene (`genes` only). Leading genes of a substate: among the cells with a transcript of the gene, the
   mean gene-level z in the substate minus that in the other cells; 10 per substate and direction (only genes
   whose difference has the sign of the direction), genes with a transcript in at least 50 cells of the
   substate. A substate is a single-gene substate when its leading gene has a difference of at least 2 in size
   and at least 3 times that of the next gene; the ratio is the criterion that separates (4.1 to 6.6 in the
   seven such substates, at most 2.5 in the others). Label: "S3 PABPC1L to the cytoplasm (single gene; lean
   +0.57 SD)", followed by any confirmed program. The single-gene substates stay as their own substates (user,
   2026-12-05).
4. Type: "single gene"; "lean and program" or "program" (a confirmed program); "lean-driven" (no confirmed
   program, and the lean level is not neutral, or the substate is a narrow band of the lean: interquartile
   range of the lean inside it under 1.0 SD, against 1.35 for a whole sample); "unmarked" (none of these).
5. Flag: "low repeat" (overlap with a half below 0.3).
6. The substates of all three sets are described with the same pooled program scores and the same lean.

Context beside each substate, not used for the label: transcripts of the cell, cell area, nucleus share of the
cell area, expression of the programs, and for `genes` the leading genes (in a large substate their
differences follow its lean). Spatial pattern: tissue map, and per substate the share of its 10 nearest tumor
cells with the same substate over the share expected by chance (labels are compared; no score is pooled).

Colours: a substate of the lean is coloured by its mean lean (blue at -1.5 SD, mid grey at 0, red at +1.5 SD),
the same in every sample and set; a single-gene substate has the colour of its gene. Tissue maps show the 0.1
to 99.9 % range of the coordinates.

Output `2b_annotation/<sample>/<set>/`: `clustering/` (sizes, repeatability; UMAP by cluster at every
resolution of the setting), `annotation/` (`substates.csv`, `program_shifts.csv`, `cell_substates.csv.gz`;
UMAP by substate, lean, transcripts, nucleus share; heat maps substates x programs: mean z, shift beyond the
lean with the confirmed ones marked, held-out shift), `spatial/` (neighbour ratio; tissue maps),
`characteristics/` (medians and distributions per substate; program expression; leading genes for `genes`).
`2b_annotation/comparison/`: the three sets side by side per sample and the agreement between their labels; no
set is dropped.

Audit (2026-12-05, between the initial and the final run): both scripts and the helper functions read line by
line; numbers recomputed with independent code (BC, all three sets: sizes, mean lean, shifts, held-out shifts,
overlaps, neighbour ratio, agreement between sets; one row of the selection grid; the single genes of all
three samples); every figure opened. Results in 13.5.

Left out: null data sets, silhouette and other internal indices, differential-expression tests, comparison
with the earlier expression substates.

### 5.3 Step 3: stress

`3_stress.py`: per sample and feature set, the substates of step 2b against the pre-defined stress of the tumor
cells. Single cells only. The substates found earlier from cytoplasmic expression are not used anywhere in this
analysis (user, 2026-12-05); "stress subtypes" below are derived from the stress scores alone.

Stress (cached tables of the stress analysis, read only; `residual_utils.load_stress`):

- Sources: 36 scores per cell from `stress/stress_axes/stress_scores.csv`: 26 axes (18 environmental, 8
  expression-based) and 10 composites (6 environmental, 4 expression-based). Environmental = positions, labels
  and expression of the cells around the tumor cell (the main interest); expression-based = the tumor cell's
  own transcripts. Cell area and nucleus ratio are cell geometry, not stress. Every source is standardised
  within the sample (the cached z-scores are standardised over five samples); an environmental composite is
  the mean of its sign-aligned members, each standardised within the sample, standardised again (identical to
  the composites of the pathway analysis).
- Stress subtypes: `stress_env` and `stress_expr` of `stress_subtypes.csv`, the leading composite of a cell or
  "Unstressed". Used as cached; they were defined on scores standardised over five samples, so their shares
  differ between the samples (the subtype "Crowding" has 0.3 % of the BC cells).
- Tissue blocks: the 200 um tiles of the stress table (1,718 / 792 / 1,472 blocks).

Per sample and feature set:

1. Substates x sources. Mean of each source per substate; difference = mean in the substate minus mean of the
   other cells (SD of the sample; the quantity of the heat maps and of the links); effect size of the
   partition = share of the variation of the source between the substates (the quantity of step 2b).
   Difference and share also after cell geometry is taken out of the source
   (least-squares fit on the nucleus share of the cell area and the log cell area): the lean follows the
   nucleus share, so this shows how much of a link is more than cell shape.
2. Substates x stress subtypes. Contingency with each of the two labellings: log2 of observed over expected
   (0.5 added to both), Cramér's V of the table.
3. Intervals: 95 % percentile intervals over 200 resamples of the tissue blocks of the sample.
4. Links (thresholds confirmed by the user, 2026-12-05): a substate differs in a source at |difference| of 0.2 SD or more with an
   interval that excludes 0; it is enriched in or depleted of a stress subtype at |log2| of 0.5 or more with
   an interval that excludes 0.

Per sample (reference for the three sets): Spearman correlation over all cells of the lean and of the 46
program scores (pooled z, the clustering input) with every source; for the programs also with the lean taken
out (partial correlation on ranks). Block intervals for the lean.

Across samples: a link is "in all samples" when the matching substate has it with the same sign in BC, OC and
CC. Substates are matched by kind: the same single gene, or among the other substates the most
nucleus-leaning, the most cytoplasm-leaning, and in between the same lean level.

Output `3_stress/`: per sample and set `scores/` (`profile.csv`, `effect_sizes.csv`; heat map sources x
substates with the effect sizes, box plots of the 10 composites, forest of the largest differences),
`subtypes/` (`enrichment_env.csv`, `enrichment_expr.csv`, `summary.csv`; enrichment heat maps, composition
bars, flow figure environmental subtype - substate - expression subtype), `spatial/` (tissue maps: substates
beside the two stress subtypes, and beside the environmental and the expression-based source with the largest
effect size); per sample
`scores_vs_stress/` (`lean.csv`, `programs.csv`, heat map); `comparison/` (`effect_sizes.csv`, `links.csv`,
`subtype_summary.csv`; per sample the effect sizes of the three sets, per set the profiles of the three
samples); `summary.txt`.

Left out: the one-by-one single-gene check of a program link (the `genes` set is the single-gene check here),
delta as the correlated score (z is used, as in step 2), prediction of stress from scores, High / Low stress
groups and odds ratios, null data sets, and everything listed as dropped against the pathway analysis (the
correlation in data redrawn without NCD, cell universes other than all tumor cells, the relative ratio,
neighbourhood sizes).

### 5.4 Step 4: summary

`4_summary.py` computes nothing: it reads the outputs of step 2b and step 3 and puts them side by side.

- One figure per sample and feature set (`<sample>_<set>.png`; `pooled` is the main set and the figure for the
  advisor), six panels: A tissue map of the substates; B UMAP by substate; C the substates (share of the
  cells, mean lean, nucleus share of the cell area, neighbour ratio); D substates x programs (mean program
  score; confirmed programs starred); E substates x the 10 stress composites (difference of the substate,
  links starred; and with cell geometry taken out); F the two stress subtypes within each substate. A caption
  gives the share of the lean between the substates, the number of confirmed programs and the largest share of
  an environmental source with and without cell geometry.
- `overview.png`: the three samples and feature sets side by side for four quantities (share of the lean
  between the substates; neighbour ratio of the two end substates; largest share of an environmental source
  between the substates, with and without cell geometry; Cramér's V with the two stress subtypes).
- `substates.csv` (one row per sample, set and substate) and `key_numbers.csv` (one row per sample and set),
  both read from the tables of steps 2b and 3; `summary.txt` answers the three questions of section 1 with
  these numbers.

Output `4_summary/`.

### 5.5 Checks kept

| Result | Check |
|---|---|
| Scores (step 1), substates (step 2) | agreement between two halves of the transcripts |
| Substates (step 2) | how much of the partition is the lean; program shifts read on the half that did not form the clusters |
| Stress links (step 3) | intervals from resampling tissue blocks |
| Substates and stress links (steps 2 and 3) | single genes as features (standing check of both tasks) |

## 6. Figures

Every step ships its figures at 300 dpi, also for negative results. The figures of each step are listed with
the step (section 5); the summary figures of step 4 are the ones to show first.

## 7. What is known from the first version

Numbers and procedures are in `old/ncd_module_exploration_archive.md` (its 13.1 and 13.2). Values in the order BC /
OC / CC.

- Gene baselines differ widely between genes and agree between the samples (Spearman 0.82 to 0.84).
- One gene in one cell carries little: a typical gene has a transcript in 8 / 10 / 6 % of the cells.
- The lean is reliable in single cells (agreement between two halves of the transcripts 0.92 / 0.92 / 0.85)
  and follows the nucleus share of the cell area (Spearman -0.83 / -0.78 / -0.83).
- Pooling neighbours adds little for a single gene (agreement 0.062 in one cell, 0.077 in 51 cells, BC). This
  is why genes are grouped and cells are not pooled.
- Data-driven modules were searched on units of 20 neighbours; few held up (section 9).

## 8. Limits, stated up front

- With the gene baseline alone, a score that sums many genes contains the lean. The substates order the cells
  by the lean (13.4: 78 to 88 % of the variation of the lean lies between the substates of the program sets),
  and the lean follows the nucleus share of the cell area. This is the expected result of this task and is
  reported as it is (user, 2026-12-05). How much of it is biology is open; it is the reason for the companion
  task.
- Beyond the lean, a program score of one cell is almost all noise (correlation between the two halves of the
  transcripts 0.02 to 0.14 over the programs after the lean is taken out, median 0.04 to 0.07, against 0.89
  to 0.94 for the lean; 13.4, `2b_selection/halves_correlation.csv`). Clusters
  with a program profile appear at higher resolution and do not repeat. The companion task removes the lean
  and works with what is left.
- A link between substates and stress can pass through cell geometry (for example crowded regions with small
  cells). Step 2 reports lean and nucleus share per substate, and step 3 gives every link also with cell
  geometry taken out of the stress source; the links to crowding do not remain (13.6).
- The two granule axes of the stress table (granules per cell, stress-granule transcripts in granules) are
  counted from cytoplasmic transcripts of the cell, so they rise with the lean by construction; their link to
  the substates is not read as stress (13.6).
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

Archived code: `code/3_ncd/module/old/module_search_single_cells/` (step script, test script,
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
| 2026-12-05 | Substates driven by the cell-wide lean are the expected result of this task: reported as they are, not penalised in the selection, labelled as lean-driven | user |
| 2026-12-05 | Clustering of step 2b: all computed components (30 for the program sets, 50 for `genes`), 30 neighbours; resolution per sample and set as proposed by the selection (table in 13.4) | user |
| 2026-12-05 | Labels: the level of the lean first; a program is named only when its shift beyond the lean is confirmed on the half of the transcripts that did not form the cluster | user |
| 2026-12-05 | The single-gene substates of the `genes` set stay as their own substates (not merged into the lean bands) | user |
| 2026-12-05 | Step 3 compares the NCD substates with the pre-defined stress scores and the two stress subtypes (environmental, expression). The substates found earlier from cytoplasmic expression are not used anywhere in this analysis | user |
| 2026-12-05 | Step 3: the two granule axes stay among the stress sources, with the caveat that they follow the lean by construction; the thresholds of a link are 0.2 SD and \|log2\| 0.5 | user |
| 2026-11-29 | Genes with at least 0.03 transcripts per cell for gene-level work | user |

## 11. Open points

- The cell-baseline task (`old/ncd_module_cell_baseline.md`): not started; after the user's go-ahead.
- Comparison with the cell-baseline task: a step of its own once both are complete.
- A pooled analysis across samples is not planned.

## 12. Code and output

- Code: `code/3_ncd/module/gene_baseline/` (steps) and `code/3_ncd/module/shared/`
  (helper `residual_utils.py`, shared with the companion task). Scripts run from their own folder. Output:
  `output/3_ncd/module/gene_baseline/`, one numbered folder per step; the helper refuses to write
  outside `ncd/module/gene_baseline/` and `ncd/module/cell_baseline/`.
- Archive (not in git, not run again): the first version, scripts in `code/3_ncd/module/old/` and
  outputs in `output/3_ncd/module/old/`; the module search in single cells, scripts in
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

### 13.3 Step 2a: embedding and clustering (HGCC, 2026-12-05)

Run: 9 tasks, all on all tumor cells (97,480 / 155,852 / 212,479), Leiden, 16 cores each. Run time `pooled` /
`equal` / `genes`: BC 47 / 46 / 30 min, OC 101 / 104 / 104 min, CC 183 / 193 / 65 min.

Check of the pulled parts: all files present; cells identical to step 1 and in the same order; every label
array complete (30 per program set, 24 for `genes`; cells x 9 resolutions, no empty label); cluster sizes sum
to the cell count; UMAPs and components finite. The components of the `pooled` set from HGCC equal a local
decomposition of the step 1 scores (all 30 components, three samples), which replaces the built-in comparison
that could not run on HGCC.

Variance: the first component holds 48 / 46 / 35 % in the program sets and the second 3 to 4 %; in `genes` the
first holds 2 to 3 % and the second about 0.5 %.

Tests and audit before the run (2026-12-04):

- The gene-level z, the equal-weight score and the pooled score recomputed in plain numpy (OC subsample):
  equal to 1e-14. The PCA against scikit-learn (dense and sparse input): variance shares and scores equal to
  1e-12.
- Reproducibility. Two runs with the same number of threads give identical graphs and labels. With 2 against 4
  threads the neighbour graph differs in 2 of 437,000 edges (BC subsample, `pooled`, 15 components) and the
  labels agree only partly (adjusted Rand index 0.77 at resolution 0.4, 0.67 at 1.0). The threads per job are
  therefore fixed in the script.

### 13.4 Step 2b, run 1: selection of the clustering (2026-12-05)

Values in the order BC / OC / CC unless stated.

Proposal (all computed components, 30 neighbours; the most substates that all repeat):

| Sample | Set | Resolution | Substates | Shares of the cells (%) | Smallest overlap with a half | Agreement between halves | Lean between substates |
|---|---|---|---|---|---|---|---|
| BC | `pooled` | 0.6 | 4 | 31, 28, 21, 20 | 0.38 | 0.26 | 0.83 |
| BC | `equal` | 0.8 | 5 | 27, 24, 22, 17, 11 | 0.39 | 0.36 | 0.88 |
| BC | `genes` | 0.4 | 5 | 44, 43, 8, 3, 2 | 0.32 | 0.10 | 0.53 |
| OC | `pooled` | 0.6 | 4 | 34, 32, 18, 15 | 0.42 | 0.34 | 0.82 |
| OC | `equal` | 0.6 | 4 | 34, 33, 18, 15 | 0.36 | 0.33 | 0.81 |
| OC | `genes` | 0.8 | 5 | 37, 35, 19, 6, 3 | 0.37 | 0.17 | 0.69 |
| CC | `pooled` | 0.8 | 4 | 34, 29, 24, 13 | 0.50 | 0.14 | 0.78 |
| CC | `equal` | 0.8 | 4 | 34, 29, 25, 12 | 0.33 | 0.15 | 0.78 |
| CC | `genes` | 0.3 | 4 | 62, 30, 5, 3 | 0.35 | 0.04 | 0.19 |

"Lean between substates": share of the variation of the lean that lies between the substates.

Findings:

- The substates of the program sets are bands of the lean: 78 to 88 % of the variation of the lean lies between
  the 4 to 5 substates. Held out (clusters of one half, lean of the other) it is 58 to 69 %.
- Settings (`settings.csv`: per setting, the largest number of substates at which none is small and all
  repeat). With 2 components there is no such clustering (14 or more clusters at every resolution). Program
  sets: with 15 or 30 components every setting has one in every sample (3 to 6 substates); with 5 or 10
  components 19 of the 24 cases have one with 3 to 5 substates, 3 have only 2 substates and 2 have none (all
  five in `equal`, or in CC with 5 components); there is no order by the number of components or neighbours.
  `genes`: only 50 components with 30 neighbours give 4 to 5 such substates in all three samples (30
  components with 30 neighbours: 5 / 2 / 2).
- Beyond the lean the clusters hold nothing that repeats. Over the whole grid, the clusters of a half account
  for up to 7 to 8 % of a program's variation beyond the lean on their own half (median program, program
  sets) and for at most 0.23 % on the other half; the largest single program held out is under 1 %. At the
  proposed clusterings the held-out values are under 0.1 % (largest program under 0.4 %).
- Reason (`halves_correlation.csv`): correlation of the scores of the two halves over the cells: lean 0.94 /
  0.94 / 0.89; program z, median program 0.34 / 0.30 / 0.24; program z after the lean of the same half is
  taken out, median program 0.07 / 0.04 / 0.06 (over the programs 0.05 to 0.14 / 0.02 to 0.12 / 0.05 to 0.10;
  largest: E2F targets in BC and OC, EMT in CC). The three feature sets have their own halves and give the
  same values to 0.01.
- `genes`: the partition follows the lean less (0.53 / 0.69 / 0.19), agrees less between halves (0.10 / 0.17 /
  0.04) and has two to three large and two to three small substates (2 to 8 % of the cells); the small ones
  are each set apart by one gene (13.5).

### 13.5 Step 2b, runs 2 and 3: annotation (audited, final run 2026-12-05)

Output `2b_annotation/`; every number below is in `summary.txt` or in the tables named. Lean in SD of the
sample; neighbour ratio = share of the 10 nearest tumor cells with the same substate over the share expected.

**Labels.** No program is confirmed in any substate of any sample and set.

| Sample | Set | Substates: label (mean lean), share of the cells, neighbour ratio |
|---|---|---|
| BC | `pooled` | S1 Nucleus-leaning (-1.27), 21 %, 1.20; S2 Slightly nucleus-leaning (-0.42), 31 %, 1.05; S3 Slightly cytoplasm-leaning (+0.36), 28 %, 1.06; S4 Cytoplasm-leaning (+1.41), 20 %, 1.15 |
| BC | `equal` | S1 Nucleus-leaning (-1.37), 17 %, 1.24; S2 Nucleus-leaning (-0.61), 24 %, 1.08; S3 Neutral (+0.05), 27 %, 1.05; S4 Cytoplasm-leaning (+0.79), 22 %, 1.07; S5 Strongly cytoplasm-leaning (+1.80), 11 %, 1.29 |
| BC | `genes` | S1 Nucleus-leaning (-0.82), 44 %, 1.08; S2 ANKRD30A to the cytoplasm (single gene; +0.47), 2 %, 1.40; S3 PABPC1L to the cytoplasm (single gene; +0.57), 3 %, 1.21; S4 NOTCH2NLA to the cytoplasm (single gene; +0.59), 8 %, 1.12; S5 Cytoplasm-leaning (+0.68), 43 %, 1.05 |
| OC | `pooled` | S1 Nucleus-leaning (-1.25), 18 %, 1.16; S2 Slightly nucleus-leaning (-0.41), 34 %, 1.04; S3 Slightly cytoplasm-leaning (+0.38), 32 %, 1.03; S4 Strongly cytoplasm-leaning (+1.67), 15 %, 1.21 |
| OC | `equal` | S1 Nucleus-leaning (-1.33), 15 %, 1.18; S2 Nucleus-leaning (-0.50), 33 %, 1.05; S3 Slightly cytoplasm-leaning (+0.27), 34 %, 1.03; S4 Strongly cytoplasm-leaning (+1.55), 18 %, 1.17 |
| OC | `genes` | S1 Nucleus-leaning (-0.88), 37 %, 1.07; S2 Neutral (+0.09), 35 %, 1.05; S3 NOTCH2NLA to the cytoplasm (single gene; +0.24), 6 %, 1.08; S4 PABPC1L to the cytoplasm (single gene; +0.29), 3 %, 1.14; S5 Cytoplasm-leaning (+1.45), 19 %, 1.17 |
| CC | `pooled` | S1 Strongly nucleus-leaning (-1.51), 13 %, 1.62; S2 Nucleus-leaning (-0.60), 29 %, 1.09; S3 Neutral (+0.18), 34 %, 1.05; S4 Cytoplasm-leaning (+1.26), 24 %, 1.24 |
| CC | `equal` | S1 Strongly nucleus-leaning (-1.55), 12 %, 1.68; S2 Nucleus-leaning (-0.62), 29 %, 1.09; S3 Neutral (+0.16), 34 %, 1.05; S4 Cytoplasm-leaning (+1.24), 25 %, 1.24 |
| CC | `genes` | S1 Nucleus-leaning (-0.66), 30 %, 1.17; S2 Neutral (+0.24), 62 %, 1.03; S3 NOTCH2NLA to the cytoplasm (single gene; +0.46), 3 %, 1.24; S4 DDX3X to the cytoplasm (single gene; +0.59), 5 %, 1.14 |

**Types.** Every substate of the program sets is lean-driven; the three neutral ones are narrow bands of the
lean (interquartile range 0.42 to 0.53 SD). `genes`: 7 single-gene substates; the others lean-driven, except
CC S2 (neutral, interquartile range 1.23 SD, unmarked). No substate has a low repeat (smallest overlap with a
half per set 0.32 to 0.50). OC `equal` S2 lies on the cut between two levels (-0.5003).

**Substates of the program sets.**

- They are bands of the lean in every sample: 78 to 88 % of the variation of the lean lies between them
  (`comparison/sets.csv`), and the UMAP is one cloud ordered by the lean.
- The largest shifts beyond the lean are 0.1 to 0.2 SD, at the two ends of the lean, and are under 0.1 SD held
  out, so none is confirmed.
- The nucleus share of the cell area falls with the lean (BC `pooled`, median per substate: 0.68, 0.56, 0.43,
  0.29).
- `pooled` and `equal` agree (adjusted Rand index 0.47 / 0.71 / 0.81, BC / OC / CC; BC lower because the two
  sets have 4 and 5 substates).

**Spatial pattern.** The substates at the two ends of the lean sit together more often than chance (neighbour
ratio 1.15 to 1.68), the middle ones barely (1.03 to 1.09). On the tissue maps this is a difference of density
between regions, not bounded patches. CC: the strongly nucleus-leaning substate (1.62) is dense in the
lower-left tumour region and sparse in the large right one; the cytoplasm-leaning substate is its complement
(1.24). BC: the nucleus-leaning substate is dense in the upper-left block and nearly absent from the round
nest at the left edge. OC: mild gradients only.

**Substates of the `genes` set.** It agrees less with the program sets (adjusted Rand index 0.22 to 0.31; CC
0.06).

- Single-gene substates (2 to 8 % of the cells): each is the group of cells with a cytoplasmic transcript of
  one mostly nuclear gene.

  | Gene | Substates | Baseline share in the cytoplasm | z difference | Times the next gene | Detection fold |
  |---|---|---|---|---|---|
  | PABPC1L | BC S3, OC S4 | 0.07, 0.09 | +3.86, +3.38 | 4.1, 6.4 | 2.4, 2.1 |
  | NOTCH2NLA | BC S4, OC S3, CC S3 | 0.15, 0.17, 0.15 | +2.90, +2.57, +2.89 | 6.4, 6.6, 5.7 | 1.6, 1.9, 4.6 |
  | ANKRD30A | BC S2 | 0.14 | +2.87 | 5.0 | 2.9 |
  | DDX3X | CC S4 | 0.23 | +2.25 | 6.1 | 3.5 |

  99.9 to 100 % of the cells of such a substate have a cytoplasmic transcript of the gene (`substates.csv`).
  Their lean is wide (interquartile range 0.95 to 1.48 SD): they are not levels of the lean. On the tissue
  maps their cells are scattered through all tumour regions, with a regional enrichment for ANKRD30A in BC
  (1.40). Their program shifts on all transcripts (CC S4: ribosome biogenesis +0.94, ER stress +0.51,
  translation +0.46) are not confirmed held out (+0.09, +0.03, +0.03).
- Large substates: they differ in the lean and, beside it, in a few abundant genes present in nearly all
  cells: EEF1G in OC (S1 -1.96, S5 +1.99; next gene 0.8 to 0.9) and EEF1G with LDHA in CC (S1 -1.47 and -1.28,
  S2 +1.27 and +1.11). These miss the single-gene rule by the ratio to the next gene (2.5 at most), and the
  labels do not name them (column `leading_genes` of `substates.csv`). In CC `genes` the lean separates the
  substates least (19 % of its variation between them, against 53 % in BC and 69 % in OC), so "lean-driven"
  describes CC S1 only in part.

**Audits (2026-12-05).** Two audits, the first with the final run, the second of code and documentation.

- Code: both scripts and the helper functions read line by line twice; no error that changes a result. An
  independent recomputation (own code; only the loading of the counts and the thinning are shared) agrees with
  the tables of all three samples and nine clusterings to the rounding of the files: substate sizes exact;
  mean lean, its interquartile range, shifts, held-out shifts, overlaps, neighbour ratios and the agreement
  between sets within 5e-4; the selection rows and the correlations between halves within 5e-5. Separately
  for the seven single genes: the z difference, the share of the substate with a cytoplasmic transcript
  (against 2 to 13 % of the other cells) and the share of all such cells that lie in the substate (26 to
  68 %); these two shares are not in an output table.
- Corrected in `2b_annotation.py`, without effect on a number of the initial run: the leading genes of a
  direction were filled with genes of the other sign when few had the right one; figure defects (overlapping
  titles and middle substates invisible on the per-substate tissue maps, single-gene substates coloured as
  levels of the lean, a few far cells shrinking the tissue maps, colour limits of two heat maps, numbers
  unreadable on dark cells, two wordings); a confirmed program would have been dropped from the label of a
  single-gene substate (does not occur).
- Added to `2b_selection.py` at the second audit: `halves_correlation.csv`, so that the correlations quoted in
  section 8 and 13.4 come from an output file. All other tables of both scripts are identical before and after
  the second audit, and repeated runs give identical tables.
- Changes to the labels at the first audit: the two "slightly" levels; the mean lean in the label; a neutral
  narrow band typed lean-driven; the single-gene rule in place of a flag "follows expression" of the initial
  run, which had missed all seven substates. The thresholds of a confirmed program were kept.
- Corrected in this document at the second audit: the statement on the settings in 13.4 (not every setting
  with 5 or 10 components has a clustering that repeats); the shares of OC `pooled` S1 and S2 (18 and 34 %,
  not 19 and 35 %); a statement in 13.4 on program shifts at 10 to 15 clusters that no output file supports
  (removed).
- Figures: all 69 were opened before the figure corrections (one check per sample). Of the corrected final
  figures, 11 were opened, at least one of every kind; the other 58 final figures were not opened again.

### 13.6 Step 3: substates against tumor stress (run and audited 2026-12-05)

Output `3_stress/`; numbers from `summary.txt` and `comparison/`. Values in the order BC / OC / CC unless
stated. Differences in SD of the sample; intervals are 95 % block intervals.

**Result in short.** The substates differ little in tumor stress. The environmental links are links to
crowding, and they are explained by cell geometry. The strongest links are to the two granule axes, which
follow the lean by construction. The substates are close to independent of the two stress subtypes.

**Substates x sources, program sets** (`pooled`; `equal` agrees to 0.01).

| | BC | OC | CC |
|---|---|---|---|
| Environmental source with the largest share between the substates | crowding 2.4 % | crowding 1.4 % | crowding 6.0 % |
| The same with cell geometry taken out | 0.4 % | 0.3 % | 0.4 % |
| Largest share of any environmental source with geometry taken out | 0.5 % | 0.3 % | 0.5 % |
| Most cytoplasm-leaning substate, difference in crowding | -0.37 [-0.39, -0.35] | -0.31 [-0.33, -0.29] | -0.52 [-0.54, -0.50] |
| The same with cell geometry taken out | +0.05 | +0.03 | +0.11 |
| Environmental links (substate x source pairs of 0.2 SD or more) | 4 | 2 | 11 |
| Of these, also with cell geometry taken out | 0 | 0 | 0 |
| Granule count: share between the substates | 15.7 % | 15.8 % | 8.3 % |
| The same with cell geometry taken out | 2.8 % | 1.7 % | 2.3 % |
| Other expression-based source with the largest share | SG markers 0.9 % | Heat shock 0.8 % | Hypoxia 1.7 % |
| The same with cell geometry taken out | 0.2 % | 0.1 % | 0.1 % |

- Crowding: cytoplasm-leaning cells sit in less crowded places (BC, OC, CC), and in CC the most
  nucleus-leaning substate also in more crowded ones (+0.32 to +0.36 for crowding, the composite and the cells
  within 30 um). With the nucleus share and the cell area taken out of the source nothing of 0.2 SD remains.
  CC has further environmental links of the most nucleus-leaning substate (cytotoxic kernel +0.29, Immune
  attack +0.24), also gone with geometry taken out.
- Granule axes: the largest differences of the analysis (most cytoplasm-leaning substate +0.63 to +0.94, most
  nucleus-leaning -0.37 to -0.62). Granules are counted from cytoplasmic transcripts, so this is the lean
  itself; about 0.2 to 0.3 SD remains with cell geometry taken out, which does not remove the lean.
- Other expression-based sources: one link per sample at the cytoplasm-leaning end or the nucleus-leaning end
  (BC S1 SG markers +0.21; OC S4 heat shock +0.22; CC S4 hypoxia +0.29), none with cell geometry taken out.

**`genes` set.** The two to three lean substates show the same crowding and granule links, weaker (share of
crowding between the substates 1.2 / 1.3 / 3.1 %). Single-gene substates: no environmental link, with two
kinds of exception. BC S3 (PABPC1L) has more immune cells within 50 um (+0.21 [+0.15, +0.26]; +0.22 with
geometry taken out), the only environmental link of the analysis that remains without cell geometry; and with
geometry taken out the two single-gene substates of CC reach 0.2 SD for the cells within 30 um (S3 +0.22, S4
+0.20). The single-gene substates of BC and CC have more granules (+0.29 to +0.34), in part with geometry
taken out.

**Substates x stress subtypes.** Cramér's V 0.03 to 0.05 in BC and OC and 0.04 to 0.09 in CC, for both
labellings and all sets (an association of 1 would be 1). Enriched or depleted pairs: none with the expression
stress subtype in any sample and set; none in OC; in BC the subtype "Crowding", which has 295 cells, and in `equal` S1 depleted of "Vascular
deprivation" (-0.54 [-0.65, -0.42]); in
CC, program sets, the most nucleus-leaning substate is enriched in "Immune attack" (log2 +0.68 [+0.56, +0.78])
and depleted of "Unstressed" (-0.58), and the cytoplasm-leaning one is depleted of "Crowding" (-0.72); in CC
`genes`, S1 and S4 are depleted of "Myeloid contact" (-0.64, -0.52).

**Links in all three samples** (`comparison/links.csv`): the most cytoplasm-leaning substate has lower
crowding (axis and composite) and more granules; the most nucleus-leaning one has fewer granules. Nothing
else is shared.

**Scores x stress** (`scores_vs_stress/`). The lean correlates with the granule count (Spearman +0.39 / +0.39
/ +0.29) and negatively with crowding (-0.14 / -0.08 / -0.27); beside the crowding sources (axis, composite, cells
within 30 um) every environmental source is under 0.1 in BC and OC. With the lean taken out the programs hold almost nothing: of 1,656 program x source pairs, 15 /
2 / 4 reach 0.05 and 2 / 1 / 2 reach 0.1; the largest is Stress-granule markers with the stress-granule
transcripts in granules (+0.26 / +0.15 / +0.24), a pair that shares genes. Among the environmental sources the
largest is 0.06 (BC, mTORC1 signalling with crowding). The substates, as bands of the lean, lose nothing that
the continuous scores hold.

**Tissue.** No substate follows the map of a stress subtype. In CC the nucleus-leaning substates and high
crowding share the lower-left region of the section.

**Checks and audit (2026-12-05).** The script asserts that cells and substates equal step 2b and that every
cell is found in the stress tables. An independent recomputation (own code) for BC `pooled`, OC `equal` and CC
`genes` agrees with the tables to the rounding of the files (means, differences, shares, the same without
geometry, enrichments, Cramér's V, a sample of the correlations), and an own block bootstrap gives the same
intervals; the environmental composites equal those of the pathway analysis. Repeated runs give identical
tables. Audit of the code: no error; two unused table columns removed; the tissue figure of the top sources now
shows the leading environmental and the leading expression-based source (before: the two leading sources,
which were always the two granule axes); every number of the table above was checked against the output
tables (one corrected: the last row). Figures: all 81 were opened before the layout corrections and none
disagreed with a table; of the corrected figures, 8 were opened, at least one of every corrected kind.

### 13.7 Step 4: summary (2026-12-05)

Output `4_summary/`: nine sample figures, `overview.png`, `substates.csv`, `key_numbers.csv`, `summary.txt`.
Nothing is computed in this step. Every number of the two tables equals the tables of steps 2b and 3 it is
read from (checked by a script); two runs give identical tables; all ten figures were opened. The numbers are
those of 13.4 to 13.6; section 14 draws them together. One value is printed differently in two steps: the
neighbour ratio of CC `pooled` S4 is 1.245 in the table and appears as 1.24 in the figures of step 2b and as
1.25 in those of step 4.

## 14. Conclusions

Values in the order BC / OC / CC; main feature set `pooled` unless stated. Source: `4_summary/key_numbers.csv`.

**1. Do tumor cells fall into substates by their NCD?** With the gene baseline, the substates are levels of
the cell-wide lean and nothing else that repeats.

- The program sets give 4 to 5 substates per sample. 83 / 82 / 78 % of the variation of the lean lies between
  them, and the UMAP is one cloud ordered by the lean. No gene program is confirmed beyond the lean in any
  substate of any sample and feature set.
- The reason is in the scores: the lean of a cell repeats between two halves of its transcripts (correlation
  0.94 / 0.94 / 0.89), a program score beyond the lean hardly does (median program 0.07 / 0.04 / 0.06).
- The lean follows cell geometry: the median nucleus share of the cell area falls from the most
  nucleus-leaning to the most cytoplasm-leaning substate (BC 0.68 to 0.29, OC 0.76 to 0.42, CC 0.68 to 0.31).
- Single genes as features (`genes`) add small substates (2 to 8 % of the cells; 3 / 2 / 2 per sample), each
  the cells with a cytoplasmic transcript of one mostly nuclear gene (PABPC1L, NOTCH2NLA, ANKRD30A, DDX3X).
  They are not levels of the lean and carry no confirmed program.
- The partition is a cut through a continuum: it repeats between the transcript halves only in part (adjusted
  Rand index 0.26 / 0.34 / 0.14), although every substate has a counterpart in both halves.

**2. Do the substates form patterns on the tissue?** Weakly, at the two ends of the lean.

- Neighbour ratio of the most nucleus-leaning substate 1.20 / 1.16 / 1.62 and of the most cytoplasm-leaning
  1.15 / 1.21 / 1.25; the middle substates 1.03 to 1.09 (1 = no grouping).
- On the tissue this is a difference of density between regions, not bounded patches. It is clearest in CC,
  where the nucleus-leaning substates fill the lower-left tumour region.

**3. Do the substates differ with tumor stress?** Hardly, and where they do it is cell geometry.

- The environmental source with the largest share between the substates is crowding in every sample: 2.4 /
  1.4 / 6.0 % of its variation, and at most 0.5 / 0.3 / 0.5 % for any environmental source once the nucleus
  share and the cell area are taken out. Of the 4 / 2 / 11 substate-source differences of 0.2 SD or more, none
  remains without cell geometry.
- The largest differences are in the two granule axes, which are counted from cytoplasmic transcripts and
  follow the lean by construction.
- The substates are close to independent of the two stress subtypes (Cramér's V 0.04 / 0.04 / 0.09 for the
  environmental and 0.05 / 0.05 / 0.06 for the expression stress subtype).
- Shared by the three samples: the most cytoplasm-leaning substate lies in less crowded places and has more
  granules; the most nucleus-leaning one has fewer granules. Nothing else is shared.
- The continuous scores hold no more than the substates: with the lean taken out, the largest correlation of a
  program with an environmental source is 0.06.

**What this means.** With the gene baseline alone, the NCD of a gene group in a single cell is the cell-wide
lean, and the lean is tied to the nucleus share of the cell area. The analysis gives stable levels of the lean
with a mild spatial pattern, but no substate marked by a gene program and no link to tumor stress beyond cell
geometry. This is the expected result of correcting the gene baseline only (user, 2026-12-05) and is reported
as it is. Whether the lean is biology or geometry cannot be decided within this task.

**What it leaves for the cell-baseline task.** That task removes the lean from the score. What it will work
with is small: beyond the lean, a program score of one cell repeats with a correlation of 0.02 to 0.14 between
transcript halves. It inherits the steps, the three feature sets, the helper functions and the stress
comparison of this task; the single-gene substates found here are the one structure that does not come from
the lean.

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
- 2026-12-05: step 2a run on HGCC by the user (9 tasks, 0.5 to 3.2 h) and checked (13.3).
- 2026-12-05: step 2b planned with the user: selection of the clustering, initial annotation, audit, final
  annotation, on all three feature sets. Lean-driven substates are the expected result and are labelled as such
  (user). Program names enter a label only when the shift is seen on the half of the transcripts that did not
  form the cluster. Selection run (`2b_selection.py`, 13.4). The setting rule of the plan (best agreement between
  halves at 3 to 6 substates) was replaced by a fixed setting (all components, 30 neighbours) after the first
  run, because the settings do not differ beyond chance. Proposal reported to the user for confirmation.
- 2026-12-05: the user confirmed the proposal of the selection. Initial annotation run (`2b_annotation.py`; 13.5):
  every substate is a lean level, no program is confirmed; the small substates of the `genes` set are each set
  apart by one gene. Checks: sizes and overlaps equal those of 2a and of the selection; two runs give identical
  tables. Audit and final run wait for the user's go-ahead.
- 2026-12-05: step 2b audited and final annotation run (13.5). No error in the code; independent recomputation
  agrees. Labels: seven lean levels with the mean lean in the label; neutral narrow bands typed lean-driven; a
  single-gene rule for `genes` (seven substates, each the cells with a cytoplasmic transcript of one mostly
  nuclear gene) in place of the flag "follows expression"; thresholds of a confirmed program kept; no merges;
  the single-gene substates stay as their own substates (user). Figure defects corrected. No program is
  confirmed in any substate.
- 2026-12-05: second audit of step 2b (code and documentation). No error that changes a result; the independent
  recomputation extended to all three samples and nine clusterings. `2b_selection.py` now writes
  `halves_correlation.csv`. Corrected in 13.4 and 13.5: the statement on the settings, two shares of OC
  `pooled`, one unsupported statement removed; decisions of 2026-12-05 added to section 10.
- 2026-12-05: step 3 run (`3_stress.py`, 13.6): NCD substates of the three feature sets against the pre-defined
  stress scores and the two stress subtypes; the substates from cytoplasmic expression are not used anywhere
  (user). The substates differ little in stress; the environmental links are to crowding and are explained by
  cell geometry; the granule axes follow the lean by construction. `residual_utils` gained the stress loader
  and the substate colours (shared with `2b_annotation.py`, whose tables are unchanged). Audit to do.
- 2026-12-05: step 3 audited (code and documentation). The user keeps the granule axes among the sources and
  confirms the thresholds of a link. No error in the code; clean-up only (two unused columns, the choice of the
  sources on the tissue figure). Against the first plan of the step: the heat maps show the difference of a
  substate, not its mean, and `comparison/` holds one profile figure per feature set.
- 2026-12-05: step 4 run (`4_summary.py`, 13.7): one summary figure per sample and feature set, an overview
  across the samples, two tables and a text, all read from steps 2b and 3. Conclusions written (section 14).
  The gene-baseline task is concluded; the cell-baseline task and the comparison wait for the user's go-ahead.
- 2026-12-25: project folder reorganised around NCD (user). `code/1_exploration/` is now `code/3_ncd/` and `output/1_exploration/` is now `output/3_ncd/`, one subfolder per analysis; the paths in this document are updated, the earlier Log entries keep the paths of their time. Old-to-new path map: `plans/README.md`.
