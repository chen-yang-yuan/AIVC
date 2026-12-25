# code/3_ncd

The main stage of the project: nucleocytoplasmic discordance (NCD) of the tumor cells of the five carcinoma
samples (BC, OC, CC, LC, Prostate), in the exploration phase. One subfolder per analysis; the outputs of an
analysis are in the folder of the same name in `output/3_ncd/`. Upstream: `code/1_preprocessing/` and
`code/2_outcome/` (compartment matrices, stress scores). This folder was `code/1_exploration/` until 2026-12-25;
the old-to-new path map is in `plans/README.md`.

Order of work: `fig1/` and `expression/` (reference analyses on expression), then the NCD scores `pseudo_ratio/`
and `raw_ratio/` (with `shared/`), `pathway/`, `module/`, `diagnostic/`, `conditional/`.

| Folder | Analysis | Plan document |
|---|---|---|
| `fig1/` | Reference analysis: nuclear against cytoplasmic expression of the tumor cells in the six samples, artifact controls, first per-gene candidates (was `code/2_exploration/`; its own `README.md`) | `plans/fig1_exploration.md` |
| `expression/` | Reference analysis (was `1_cytoplasmic/`): cytoplasmic expression, the 634 target genes, tumor-cell substates, stress. The NCD scripts import its `stress_utils.py` and `stress_figures.py` and read its stress table, gene set and pooled objects | `plans/subtype_exploration.md`, `plans/stress_substate_exploration.md` |
| `shared/` | Nucleocytoplasmic discordance (NCD): the steps that do not depend on the score (counts check, gene filter, audit of the input matrices, gene biotypes) and the helper modules of both NCD analyses | both NCD documents |
| `pseudo_ratio/` | NCD as the pseudo-count log ratio log2((c + 1) / (n + 1)), steps 2 to 6 | `plans/ncd_pseudo_ratio_exploration.md` |
| `raw_ratio/` | NCD as the raw ratio c / n with rule-based values, analysed on its log2 scale; the same steps 2 to 6 with scripts that mirror `pseudo_ratio/`: `2_selection.py` (step 2R, local, 8 min) and `3_audit.py` (step 3R, local, 5 min), `4_embedding.py` + `.sh` (step 4R, HGCC, 8 tasks, 24 to 52 min each) and `4_review.py` (local, 40 s), `5_annotation.py` (step 5R, local, about 3 min), `6_stress.py` (step 6R, local, 19 min); all run; chosen list V-null 500 | `plans/ncd_raw_ratio_exploration.md` |
| `pathway/` | NCD at pathway level within each of BC, OC and CC (no pooling, no clustering): gene programs with pooled counts, to be correlated with the stress sources. Steps 0, 1, 1b, 1c and 2 and 3 are run (section "Pathway steps" at the end of this file) | `plans/ncd_pathway_exploration.md` |
| `module/` | Residual-based NCD (binomial model, residual against a baseline) of gene groups in single tumor cells; substates by clustering and their link to stress, per sample. Two tasks: `gene_baseline/` (steps 0 and 1 run; step 2a to be run on HGCC) and `cell_baseline/` (not started), helper in `shared/`; first version in `old/` | `plans/ncd_module_gene_baseline.md`, `plans/old/ncd_module_cell_baseline.md` |
| `diagnostic/` | Real-data diagnostic check of the NCD framework asked for by the advisor (OC and CC; Interferon and Differentiation / stress genes of the raw-ratio annotation under five measures); run and audited 2026-12-16. Each script is run from `diagnostic/`: `python 0_genes.py` (step 0, 1 min: gene lists per sample and category, output `diagnostic/0_genes/`), `python 1_maps.py` (steps 1 and 2, 2 min: tissue maps of three genes and of the gene set per sample and category, output `diagnostic/1_maps/`), `python 2_checks.py` (1.5 min: independent recomputation of the map numbers and the tables behind the discussion, output `diagnostic/2_checks/`; own code, does not import `1_maps.py`) . Last step (section 3, run and audited 2026-12-20): embedding and subtyping on the raw ratio grouped by the 46 primary programs, five samples pooled. `3_embedding.py` + `3_embedding.sh` on HGCC (array of 8 tasks: `make push`, `git pull` on HGCC, `make ncd-module-push`, then on HGCC `cd code/3_ncd/diagnostic && mkdir -p logs && sbatch 3_embedding.sh`, `python3 3_embedding.py --status`; locally `make ncd-diagnostic-pull`; output `diagnostic/3_embedding/`); helper `set_utils.py`; then locally `python 4_annotation.py` (2 min: resolution, annotation and figures under both corrections; reviewed `CONFIG`; output `diagnostic/4_annotation/`). Direct test of the program scores against the cell-wide lean (section 3.7): `python 5_lean_evidence.py` (2 min; BC, OC, CC; three panels per sample for the ratio-based and the gene-baseline residual score; output `diagnostic/5_lean_evidence/`) | `plans/ncd_diagnosis.md`, sections 2 and 3 |
| `conditional/` | Cytoplasmic activity given the nucleus (framework F1): cytoplasmic value of the 634 target genes minus its prediction from the nuclear state of the same cell. Closed by the user 2026-12-25 after step 0 (no gain over cytoplasmic expression for subtyping). Step 0: `python 0_score.py` from `conditional/` (local, 5.5 min; `--quick` for a development run; helper `conditional_utils.py`, which resolves the paths from its own location); output `output/3_ncd/conditional/0_score/` (`tables/`, `cells/`, `figures/`, `summary.txt`). No later step exists | `plans/ncd_conditional_exploration.md` |
| `old/` | Archive (first exploration design, first NCD analysis); gitignored, do not run | |

`subtype_utils.py` is shared by the analyses (gene programs, substate labels and colours, GMT reader). The
scripts and notebooks of the subfolders add it to the import path (`..`).

## expression

Run order: `1_enrichment.ipynb` -> `2_embedding.py` -> `3_clustering.ipynb` -> `4_pooled_embedding.py` (three
variants) -> `4_pooled.ipynb`, `4_pooled_sample_corrected.ipynb`, `4_pooled_sample_corrected_nuclear.ipynb` ->
`5_target_gene_sensitivity.ipynb` (independent) -> `6_stress_substates.ipynb` (with `stress_utils.py` and
`stress_figures.py`). Notebooks run locally in `AIVC-env`; `.py` + `.sh` on HGCC.

## shared, pseudo_ratio, raw_ratio, pathway

| Subfolder | Files | Output in `output/3_ncd/` |
|---|---|---|
| `shared/` | `0_counts.py`, `1_filter.py` (steps 0 and 1), `check_upstream.py`, `gene_biotype.py`; helper modules `ncd_ratio_utils.py`, `review_utils.py` (step 4 review), `annotation_utils.py` (step 5), `stress_link_utils.py` (step 6) | `shared/0_counts/`, `shared/1_filter/`, `shared/upstream_check/` |
| `pseudo_ratio/` | `2_selection.py`, `3_audit.py`, `4_embedding.py` + `.sh`, `4_review.py`, `5_annotation.py`, `6_stress.py` | `pseudo_ratio/2_selection/` to `pseudo_ratio/6_stress/` |
| `raw_ratio/` | the same file names as `pseudo_ratio/`: `2_selection.py`, `3_audit.py`, `4_embedding.py` (each with `.sh`), `4_review.py`, `5_annotation.py` and `6_stress.py`. Each script calls `ncd_ratio_utils.use_score("raw_ratio")` right after importing `ncd_ratio_utils` and before the other helper modules | `raw_ratio/2_selection/`, `raw_ratio/3_audit/`, `raw_ratio/4_embedding/`, `raw_ratio/5_annotation/`, `raw_ratio/6_stress/` (all run) |
| `pathway/` | `0_programs.py`, `1_coverage.py`, `1b_relative.py`, `1c_stress_check.py`, `2_correlation.py`, `3_cross_sample.py`; helper module `pathway_utils.py` (imports the modules of `shared/` without changing them) | `pathway/0_programs/`, `pathway/1_coverage/`, `pathway/1b_relative/`, `pathway/1c_stress/`, `pathway/2_correlation/`, `pathway/3_cross_sample/` |

Run every script from its own folder. The scripts of `pseudo_ratio/` and `raw_ratio/` add `../shared` to the import path. Relative
paths to `data/` and `output/` start with `../../../`; the output folder of a step comes from
`ncd_ratio_utils.step_dir` (`shared/` for the steps without a score, else the folder of the score).

Scripts are numbered by the step of the plan document and write to the output folder of the same number. Each step reads the
output of the step before, so run them in order: steps 0 and 1 in `shared/`, then steps 2 to 6 in `pseudo_ratio/`. `ncd_ratio_utils.py` is shared by the steps (constants, score, null, selection statistics, ranking rules).
`check_upstream.py` is not a step: it audits the compartment matrices the steps read against the raw 10x transcripts
(`upstream_check/`).
`gene_biotype.py` is run once before the steps (it needs the network) and writes `data/_utils/gene_biotype.csv`.
The steps load the counts through `ncd_ratio_utils.load_counts`, which keeps the tumor cells with at least one nuclear
transcript and the protein-coding genes. Steps 0 to 3 fix the genes: 2967 filtered genes; primary target list = the
first 500 genes of the V-abs ranking (`ncd_ratio_utils.load_target_genes`). Step 4 fixes the list for the
later steps (decided 2026-11-19): V-abs 500 (`ncd_ratio_utils.CHOSEN_LIST`). The
correction is open (reopened 2026-11-20); steps 5 and 6 run under both corrections, and the user keeps
the choice open and both sets of results (2026-11-21).

Step 4 (pooled embedding and clustering) is the only heavy step and runs on HGCC as a SLURM array of 24 tasks
(three gene lists x two corrections x data, null and two transcript halves; run 2026-11-19, 20 to 43 min per task):

| # | Where | Command |
|---|---|---|
| 1 | Local, repo root | `make push` |
| 2 | HGCC | `cd ~/hulab/projects/AIVC && git pull` |
| 3 | Local, repo root | `make ncd-push-dry`, then `make ncd-push` (the gene lists of steps 1 and 3) |
| 4 | HGCC | `cd ~/hulab/projects/AIVC/code/3_ncd/pseudo_ratio && sbatch 4_embedding.sh` |
| 5 | HGCC | `squeue -u $USER`; `python3 4_embedding.py --status` (in `preprocessing-env`) |
| 6 | HGCC, if a task failed | `sbatch --array=<ids> 4_embedding.sh` (complete tasks are skipped) |
| 7 | Local, repo root | `make ncd-pull-dry`, then `make ncd-pull` (4.8 GB into `output/3_ncd/pseudo_ratio/4_embedding/`) |
| 8 | Local, `pseudo_ratio/` | `python 4_review.py` (2 min; helpers in `review_utils.py`; tables and diagnostic figures in `4_embedding/review/comparison/`, `sample_effect/`, `biology/`) |

`python 4_embedding.py --all --quick --quick-cells 4000` and `python 4_review.py --quick` are the local
development check (subsample; folder `4_embedding_quick/`, delete afterwards).

Step 5 (resolution, annotation and figures of V-abs 500 under both corrections, and their comparison) is local:
`python 5_annotation.py` (2.5 min; helpers in `annotation_utils.py`; output `5_annotation/<correction>/` and
`5_annotation/comparison/`). The reviewed resolution and the label of every cluster are in `CONFIG` at the top of
the script, with the reasons; `res: None` and empty `manual_labels` give the initial run (suggested resolution,
automatic labels: every cluster named by the gene class of its enriched genes, flagged where the enrichment follows
the expression level of the genes). It reads the task folders of step 4 and the local count matrices.

Step 6 (link of the labels of step 5 to tumor stress under both corrections) is local: `python 6_stress.py`
(17 min; helpers in `stress_link_utils.py`; output `6_stress/<correction>/`, `reference/`, `comparison/`). It imports
the statistics and figure helpers of `../expression/stress_utils.py` and `stress_figures.py` without changing
them, and reads the per-cell stress table of `6_stress_substates.ipynb` (`output/3_ncd/expression/stress/stress_axes/`),
the labels of step 5, the PCs and graph of step 4 and the pooled expression objects. `--quick` is the development
check (folder `6_stress_quick/`, delete afterwards).

## Rules

- Run every script and notebook from its own folder: the paths are relative (`../../../data/`,
  `../../../output/`).
- Logs go to `logs/` inside each subfolder (gitignored).

**Folder change of 2026-12-25.** The project folder was reorganised around NCD: `code/1_exploration/` became
`code/3_ncd/` with one subfolder per analysis, `output/1_exploration/` became `output/3_ncd/` (path map in
`plans/README.md`). The outputs on HGCC have to be moved the same way before the next `make out-pull`.

**Folder change of 2026-11-22.** The outputs moved from `output/1_exploration/ncd_ratio/` to
`shared/` and `pseudo_ratio/` of the NCD output folder (then `output/1_exploration/ncd/`, now `output/3_ncd/`), locally and on HGCC (moved there by the user the same
day; `make ncd-pull-dry` and `make out-pull-dry` then listed no NCD file to transfer).

### Raw-ratio steps (`raw_ratio/`)

Every script is run from `raw_ratio/` in `AIVC-env` and calls `ncd_ratio_utils.use_score("raw_ratio")` right
after importing `ncd_ratio_utils`, which selects the score L (log2 of the raw ratio), the output folder
`output/3_ncd/raw_ratio/` and the chosen list. The tables keep the pseudo-count column names (`mean_r`,
`var_r`, ...) for the statistics of L. The target list is V-null, first 500 genes
(`ncd_ratio_utils.TARGET_LISTS["raw_ratio"]`, chosen by the user on 2026-11-22; `load_target_genes("primary")`).
All steps are run and audited (2026-11-23). Run order, after steps 0 and 1 in `shared/` (done once for both
analyses):

| Step | Command | Time | Notes | Results in the plan document |
|---|---|---|---|---|
| 2R | `python 2_selection.py` | 8 min | Also reads the pseudo-count rankings for the overlap table | §11.1 |
| 3R | `python 3_audit.py` | 5 min | Also reads the pseudo-count ranking as a reference; writes the target list | §11.2 |
| 4R | `sbatch 4_embedding.sh` on HGCC, then `python 4_review.py` locally | 8 tasks of 24 to 52 min; 40 s | Commands in the table below | §11.3 |
| 5R | `python 5_annotation.py` | about 3 min | The reviewed resolution and the label of every cluster are in `CONFIG` at the top of the script | §11.4 |
| 6R | `python 6_stress.py` | 19 min | Reads the cached stress table of `expression/6_stress_substates.ipynb`, the labels of step 5R and the embedding of step 4R; `--quick` for a development check | §11.5 |

After a change to a module of `shared/`, run the pseudo-count script that uses it with `--quick` before and after
and compare the tables.

Step 4R (pooled embedding and clustering on the V-null 500 list) is heavy and runs on HGCC as a SLURM array of 8
tasks (one gene list x two corrections x data, null and two transcript halves; the pseudo-count step had 24 because
it ran three gene lists). Both corrections are parallel approaches.

| # | Where | Command |
|---|---|---|
| 1 | Local, repo root | `make push` |
| 2 | HGCC | `cd ~/hulab/projects/AIVC && git pull` |
| 3 | Local, repo root | `make ncd-raw-push-dry`, then `make ncd-raw-push` (the gene lists of steps 1 and 3R) |
| 4 | HGCC | `cd ~/hulab/projects/AIVC/code/3_ncd/raw_ratio && sbatch 4_embedding.sh` |
| 5 | HGCC | `squeue -u $USER`; `tail logs/ncd_raw_4_embedding_<job>_<task>.out` |
| 6 | HGCC | `conda activate preprocessing-env && python3 4_embedding.py --status` |
| 7 | HGCC, if a task failed | `sbatch --array=<ids> 4_embedding.sh` (complete tasks are skipped) |
| 8 | Local, repo root | `make ncd-raw-pull-dry`, then `make ncd-raw-pull` (1.6 GB into `output/3_ncd/raw_ratio/4_embedding/`) |
| 9 | Local, `raw_ratio/` | `python 4_review.py` (40 s; tables and diagnostic figures in `4_embedding/review/`) |

Task ids: 0 to 3 `zscore`, 4 to 7 `depth`, each data, null, half_a, half_b. `4_review.py` calls
`ncd_ratio_utils.use_score("raw_ratio")` before it imports `review_utils`, which reads the gene lists of the active
score at import; `5_annotation.py` does the same before it imports `annotation_utils`. Logs of the local runs:
`raw_ratio/logs/<script>.log`.

### Module steps (`module/`)

Residual-based NCD of gene groups in single tumor cells, substates and their link to stress, within each of BC,
OC and CC. Two parallel tasks: gene baseline (`plans/ncd_module_gene_baseline.md`, first) and gene + cell
baseline (`plans/old/ncd_module_cell_baseline.md`, not started). Scripts in `module/gene_baseline/` and
`module/cell_baseline/`, helper `module/shared/residual_utils.py` (paths resolved from its own location; it
refuses to write outside `output/3_ncd/module/gene_baseline|cell_baseline/`). Every script is run from
its own folder in `AIVC-env`. One step at a time, each after the user's go-ahead. `--quick` writes to
`<step>_quick/`. The first version (gene-level residuals, NMF modules, units of 20 neighbours;
`plans/old/ncd_module_exploration_archive.md`) is in `module/old/` (not in git) with outputs in
`output/3_ncd/module/old/`; do not run. `module/old/module_search_single_cells/` holds the search for
data-driven modules in single cells, tested on 2026-12-04 and not part of the analysis (plan document, section 9).

Gene-baseline task:

| Step | Command | Time | What |
|---|---|---|---|
| 0 | `cd module/gene_baseline && python 0_baseline.py` (`--quick`: 20,000 cells per sample) | 13 s | baseline split of every gene per sample (b = log(c / n), pi = c / t), genes with at least 0.03 transcripts per cell, agreement of the baselines between samples; output `gene_baseline/0_baseline/` |
| 1 | `python 1_scores.py` (`--quick`: 20,000 cells per sample) | 5 min (1 min) | residual-based scores (z, delta) of the 46 primary curated programs and of the abundant single genes in every tumor cell, no pooling of cells; classes of the cells (empty, one-sided, two-sided); comparison with the plain ratio (agreement between two halves of the transcripts); output `gene_baseline/1_scores/` |
| 2a | HGCC: `sbatch 2a_embedding.sh` (array of 9 tasks; steps below). Locally one task: `python 2a_embedding.py --sample 0\|1\|2 --features pooled\|equal\|genes [--quick]` | 0.5 to 3.2 h per task on HGCC (run 2026-12-05); 3 to 10 min with `--quick` | per sample and feature set (pooled program z, program z with equal weight per gene, single-gene z): PCA, then a grid of settings (components used x neighbours: 10 for the program sets, 8 for the genes): neighbour graph, Leiden at nine resolutions, UMAP; every setting repeated on two halves of the transcripts; output `gene_baseline/2a_embedding/parts/<sample>/<set>/` |
| 2b selection | `python 2b_selection.py` (`--quick`: BC only) | 2 min | reads the parts of 2a; per sample, set, setting and resolution: number of substates, agreement and overlap between the two transcript halves, share of the lean and of the programs beyond the lean between the clusters (held out); correlation of the scores between the halves; proposal of one clustering per sample and set; output `gene_baseline/2b_selection/` |
| 2b annotation | `python 2b_annotation.py` (`--quick`: BC only) | 2.5 min | the clustering confirmed by the user (`CONFIG`) per sample and set: substates numbered by the lean, labels by NCD (lean level with the mean lean; programs beyond the lean only when confirmed on the other half of the transcripts; for `genes`, substates set apart by one gene are named after it), UMAPs, heat maps, tissue maps, characteristics, leading genes for `genes`, comparison of the three sets; output `gene_baseline/2b_annotation/`. Audited, final run 2026-12-05 |
| 3 | `python 3_stress.py` (`--quick`: BC only) | 2 min | the substates of step 2b (three feature sets) against the pre-defined tumor stress: 36 stress sources standardised within the sample (difference of each substate, share of the variation between the substates, both also with cell geometry taken out; block intervals) and the two stress subtypes (enrichment, Cramér's V); lean and program scores against the sources; heat maps, box plots, forest, composition, flow and tissue figures; output `gene_baseline/3_stress/`. Run and audited 2026-12-05 |
| 4 | `python 4_summary.py` (`--quick`: BC only) | 25 s | summary, nothing computed: reads steps 2b and 3; one figure per sample and feature set (tissue map, UMAP, the substates, programs, stress composites, stress subtypes), an overview across the samples, `substates.csv`, `key_numbers.csv`, `summary.txt`; output `gene_baseline/4_summary/`. Run 2026-12-05; the gene-baseline task is concluded |

Step 2a on HGCC (task id = 3 x sample + set; samples BC, OC, CC; sets pooled, equal, genes; 16 cores, 64 G, limit 8 h per task):

| | Where | Command |
|---|---|---|
| 1 | local, repo root | `make push` ; `make ncd-module-push` (sends `output/3_ncd/pathway/0_programs/programs.gmt`) |
| 2 | HGCC | `cd ~/hulab/projects/AIVC && git pull` |
| 3 | HGCC | `cd code/3_ncd/module/gene_baseline && mkdir -p logs && sbatch 2a_embedding.sh` |
| 4 | HGCC | `squeue -u $USER` ; `tail logs/ncd_gb_2a_<job>_<task>.out` ; finished when 9 files `done.txt` exist under `output/3_ncd/module/gene_baseline/2a_embedding/parts/` |
| 5 | HGCC, a failed task | `sbatch --array=<ids> 2a_embedding.sh` (a task recomputes its part from the start) |
| 6 | local, repo root | `make ncd-module-pull-dry` ; `make ncd-module-pull` |

`residual_utils.py`: constants, `step_dir`, `save_figure`, `load_counts` (tumor cells with at least one nuclear
transcript, protein-coding genes), `gene_baseline`, `load_programs` (the primary programs of the pathway analysis,
read only), `residuals`, `scores` (z and delta), `plain_ratio` (log2 ratio with the rules, class of a cell),
`thin` (two halves of the transcripts), `gene_z` (gene-level z, sparse) and `feature_matrix` (the three feature
sets of step 2a). It holds what the steps run so far need; functions are added
with the step that first uses them.

### Pathway steps (`pathway/`)

Sample-specific, pathway-level NCD analysis of BC, OC and CC (`plans/ncd_pathway_exploration.md`). Every script is
run from `pathway/` in `AIVC-env`, locally; there is no HGCC step and no Makefile target. One step at a
time: a step is implemented only after the user's go-ahead on the reviewed results of the step before.
Outputs in `output/3_ncd/pathway/<step>/` (file lists in the `README.md` of that folder); `--quick`
writes to `<step>_quick/`. Logs in `pathway/logs/<script>.log` (written by redirecting the output).

| Step | Command | Time | What |
|---|---|---|---|
| 0 | `python 0_programs.py` | 5 s; the first run needs the network | 50 gene programs from MSigDB 2026.2.Hs (46 primary, 4 secondary = sparse secondary checks), each with category and function |
| 1 | `python 1_coverage.py` (`--quick`: 20,000 cells per sample) | 12 min (1 min) | pooled counts per cell and program; coverage; checks of the metrics q, L, r; writes the pooled counts that the later steps read |
| 1b | `python 1b_relative.py` (`--quick` after the quick run of step 1) | 29 min (3 min) | relative ratio in single cells, activity of cells and neighbourhoods (20 cells where one size is shown), hot spots, neighbourhoods of 10, 20 and 50 cells, active cells by top quarter and by threshold, 200 um tiles |
| 1c | `python 1c_stress_check.py` (`--quick` after the quick run of step 1) | 1 min (15 s) | check of the 26 stress axes on their own: zeros, agreement with the neighbours, pooling of the expression-based axes over the 20-cell neighbourhood, redundant pairs; no NCD score is correlated with stress; the cached stress table is not changed |
| 2 | `python 2_correlation.py` (`--quick` after the quick runs of steps 1 and 1b) | 18 min (3.5 min) | Spearman of the NCD of the programs (relative ratio over the cell and its 20 nearest tumor cells, active cells) with the 26 stress axes and 10 composites, per sample: main set and parallel set on all cells with intervals from spatial blocks, 10 checks, 4 other cell universes, 2 nulls; agreement of the pattern between and within the samples; maps of the active cells of every program |
| 3 | `python 3_cross_sample.py` (`--quick` after the quick run of step 2) | 75 s (35 s) | pairs of a program and a stress source shared by the three samples (same sign, interval excludes 0, \|rho\| of 0.05 or more in each; 0.10 next to it), in the main set and on all cells; chance by permutation; findings by source family; figures of the three samples side by side and of every shared finding |

`pathway_utils.py`: constants (samples, MSigDB release, categories, tile size, activity cutoff and threshold, neighbourhood sizes, stress axes with their flag), the programs of
step 0 (`load_programs(tier)`, `load_program_table`), pooled counts (`program_counts`, `load_program_counts`),
scores and cell sets (`scores`, `cell_sets`, `relative_ratio`), `activity`, `active_cells`, `active_cells_z`, `tile_codes`, neighbourhoods
(`neighbour_matrix`, `pool_neighbours`, `pooled_relative_ratio`), stress sources (`read_stress_table`, `load_stress`,
`neighbour_mean`, `pooled_stress`), the null
and the rank statistics, and the figure helpers.
