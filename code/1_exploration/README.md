# code/1_exploration

Exploratory analyses of the tumor cells of the five carcinoma samples (BC, OC, CC, LC, Prostate). One subfolder
per analysis; outputs in `output/1_exploration/`.

| Folder | Analysis | Plan document |
|---|---|---|
| `1_cytoplasmic/` | Cytoplasmic expression: target gene set, tumor-cell substates, stress | `plans/subtype_exploration.md`, `plans/stress_substate_exploration.md` |
| `2_ncd/shared/` | Nucleocytoplasmic discordance (NCD): the steps that do not depend on the score (counts check, gene filter, audit of the input matrices, gene biotypes) and the helper modules of both NCD analyses | both NCD documents |
| `2_ncd/pseudo_ratio/` | NCD as the pseudo-count log ratio log2((c + 1) / (n + 1)), steps 2 to 6 | `plans/ncd_pseudo_ratio_exploration.md` |
| `2_ncd/raw_ratio/` | NCD as the raw ratio c / n with rule-based values, analysed on its log2 scale; the same steps 2 to 6 with scripts that mirror `pseudo_ratio/`. Written so far: `2_selection.py` (step 2R, local, 8 min) and `3_audit.py` (step 3R, local, 5 min), `4_embedding.py` + `.sh` (step 4R, HGCC, 8 tasks) and `4_review.py`; chosen list V-null 500 | `plans/ncd_raw_ratio_exploration.md` |
| `old/` | Archive (first exploration design, first NCD analysis); gitignored, do not run | |

`subtype_utils.py` is shared by the two analyses (gene programs, substate labels and colours, GMT reader). The
scripts and notebooks of the subfolders add it to the import path (`..` from `1_cytoplasmic/`, `../..` from the
subfolders of `2_ncd/`).

## 1_cytoplasmic

Run order: `1_enrichment.ipynb` -> `2_embedding.py` -> `3_clustering.ipynb` -> `4_pooled_embedding.py` (three
variants) -> `4_pooled.ipynb`, `4_pooled_sample_corrected.ipynb`, `4_pooled_sample_corrected_nuclear.ipynb` ->
`5_target_gene_sensitivity.ipynb` (independent) -> `6_stress_substates.ipynb` (with `stress_utils.py` and
`stress_figures.py`). Notebooks run locally in `AIVC-env`; `.py` + `.sh` on HGCC.

## 2_ncd

| Subfolder | Files | Output in `output/1_exploration/ncd/` |
|---|---|---|
| `shared/` | `0_counts.py`, `1_filter.py` (steps 0 and 1), `check_upstream.py`, `gene_biotype.py`; helper modules `ncd_ratio_utils.py`, `review_utils.py` (step 4 review), `annotation_utils.py` (step 5), `stress_link_utils.py` (step 6) | `shared/0_counts/`, `shared/1_filter/`, `shared/upstream_check/` |
| `pseudo_ratio/` | `2_selection.py`, `3_audit.py`, `4_embedding.py` + `.sh`, `4_review.py`, `5_annotation.py`, `6_stress.py` | `pseudo_ratio/2_selection/` to `pseudo_ratio/6_stress/` |
| `raw_ratio/` | the same file names as `pseudo_ratio/`; so far `2_selection.py`, `3_audit.py`, `4_embedding.py` (each with `.sh`) and `4_review.py`. Each script calls `ncd_ratio_utils.use_score("raw_ratio")` after the imports | `raw_ratio/2_selection/`, `raw_ratio/3_audit/` (run); later steps to `raw_ratio/6_stress/` |

Run every script from its own folder. The scripts of `pseudo_ratio/` add `../shared` to the import path. Relative
paths to `data/` and `output/` start with `../../../../`; the output folder of a step comes from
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
| 4 | HGCC | `cd ~/hulab/projects/AIVC/code/1_exploration/2_ncd/pseudo_ratio && sbatch 4_embedding.sh` |
| 5 | HGCC | `squeue -u $USER`; `python3 4_embedding.py --status` (in `preprocessing-env`) |
| 6 | HGCC, if a task failed | `sbatch --array=<ids> 4_embedding.sh` (complete tasks are skipped) |
| 7 | Local, repo root | `make ncd-pull-dry`, then `make ncd-pull` (4.8 GB into `output/1_exploration/ncd/pseudo_ratio/4_embedding/`) |
| 8 | Local, `2_ncd/pseudo_ratio/` | `python 4_review.py` (2 min; helpers in `review_utils.py`; tables and diagnostic figures in `4_embedding/review/comparison/`, `sample_effect/`, `biology/`) |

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
the statistics and figure helpers of `../1_cytoplasmic/stress_utils.py` and `stress_figures.py` without changing
them, and reads the per-cell stress table of `6_stress_substates.ipynb` (`output/1_exploration/stress/stress_axes/`),
the labels of step 5, the PCs and graph of step 4 and the pooled expression objects. `--quick` is the development
check (folder `6_stress_quick/`, delete afterwards).

## Rules

- Run every script and notebook from its own folder: the paths are relative (`../../../data/`,
  `../../../output/`).
- Logs go to `logs/` inside each subfolder (gitignored).

**Folder change of 2026-11-22.** The outputs moved from `output/1_exploration/ncd_ratio/` to
`output/1_exploration/ncd/shared/` and `ncd/pseudo_ratio/`, locally and on HGCC (moved there by the user the same
day; `make ncd-pull-dry` and `make out-pull-dry` then listed no NCD file to transfer).

### Raw-ratio steps (`2_ncd/raw_ratio/`)

Run order: steps 0 and 1 in `shared/` (done once for both analyses), then `2_selection.py` (8 min) and `3_audit.py`
(5 min) in `raw_ratio/`, each from its own folder in `AIVC-env`. `3_audit.py` also reads the pseudo-count ranking
(`pseudo_ratio/2_selection/gene_summary.csv`) as a reference. Every script calls
`ncd_ratio_utils.use_score("raw_ratio")` after the imports, which selects the score L (log2 of the raw ratio), the
output folder `output/1_exploration/ncd/raw_ratio/` and the chosen list. The tables keep the pseudo-count column names
(`mean_r`, `var_r`, ...) for the statistics of L. The target list is V-null, first 500 genes
(`ncd_ratio_utils.TARGET_LISTS["raw_ratio"]`, chosen by the user on 2026-11-22; `load_target_genes("primary")`).
Step 4R is written (below); steps 5R and 6R are not written yet. After a change to a module of `shared/`, run the pseudo-count script that uses
it with `--quick` before and after and compare the tables.

Step 4R (pooled embedding and clustering on the V-null 500 list) is heavy and runs on HGCC as a SLURM array of 8
tasks (one gene list x two corrections x data, null and two transcript halves; the pseudo-count step had 24 because
it ran three gene lists). Both corrections are parallel approaches.

| # | Where | Command |
|---|---|---|
| 1 | Local, repo root | `make push` |
| 2 | HGCC | `cd ~/hulab/projects/AIVC && git pull` |
| 3 | Local, repo root | `make ncd-raw-push-dry`, then `make ncd-raw-push` (the gene lists of steps 1 and 3R) |
| 4 | HGCC | `cd ~/hulab/projects/AIVC/code/1_exploration/2_ncd/raw_ratio && sbatch 4_embedding.sh` |
| 5 | HGCC | `squeue -u $USER`; `tail logs/ncd_raw_4_embedding_<job>_<task>.out` |
| 6 | HGCC | `conda activate preprocessing-env && python3 4_embedding.py --status` |
| 7 | HGCC, if a task failed | `sbatch --array=<ids> 4_embedding.sh` (complete tasks are skipped) |
| 8 | Local, repo root | `make ncd-raw-pull-dry`, then `make ncd-raw-pull` (about 1.6 GB into `output/1_exploration/ncd/raw_ratio/4_embedding/`) |
| 9 | Local, `2_ncd/raw_ratio/` | `python 4_review.py` (1 min; tables and diagnostic figures in `4_embedding/review/`) |

Task ids: 0 to 3 `zscore`, 4 to 7 `depth`, each data, null, half_a, half_b. `4_review.py` calls
`ncd_ratio_utils.use_score("raw_ratio")` before it imports `review_utils`, which reads the gene lists of the active
score at import.
