# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project

AIVC is an AI-based virtual tumor cell model trained on subcellular-resolution Xenium 5K spatial transcriptomics.
Given a tumor cell's gene expression and/or H&E patch (plus spatial context), it will predict environmental stress
scores and the cell's subcellular response (pathway activity in nucleus, cytoplasm, and RNA granules), and support
counterfactual "virtual stress" simulation. The design is being reframed as a predictive, interpretable model of the
cytoplasmic activity of a data-selected target gene set (state and open decisions in the Tracker). The code covers
data processing, outcome definition and the completed exploratory stage; model implementation has not started
(`code/3_model/` holds foundation-model trial runs).

## Documentation rule

- `CLAUDE.md` holds only the essential project description and operating guides. Keep it short.
- `plans/` holds one plan document per project stage. Current documents:
  - `plans/AIVC_plan.md` — background and rationale, data information, model design and architecture.
  - `plans/data_processing.md` — the data processing and outcome-definition pipeline.
  - `plans/AIVC Model Design Tracker.md` — the model-design brainstorm: current state of each design component,
    open questions, dated decision log.
  - `plans/fig1_exploration.md` — the Fig. 1 exploratory analysis in `code/2_exploration/`: nuclear vs cytoplasmic
    expression of tumor cells in the six Xenium 5K samples, artifact controls, association with the model inputs,
    first per-gene candidate list.
  - `plans/subtype_exploration.md` — the tumor-cell subtype exploration in `code/1_exploration/1_cytoplasmic/`: the 634-gene target
    set (cytoplasm-enriched highly variable genes) and its sensitivity analysis, per-sample,
    uncorrected pooled and sample-corrected pooled (cytoplasmic and nuclear) subtyping, whether the substates are
    genuine, the sample effect, and the implications for the outcome variable.
  - `plans/stress_substate_exploration.md` — the stress vs target-gene-substate analysis: stress axes and groups
    for the five samples, correspondence of the cytoplasmic and nuclear substates with stress, and whether
    cytoplasmic expression of the target genes carries more stress information than nuclear expression.
  - `plans/ncd_pseudo_ratio_exploration.md` — the nucleocytoplasmic discordance (NCD) analysis with the pseudo-count
    log ratio (named `ncd_ratio_exploration.md` until 2026-11-22). It is not the raw ratio, which has its own
    document (next entry). Score log2((c+1)/(n+1)) per gene and cell, cells = tumor cells with at least one nuclear transcript, protein-coding genes only, gene
    filter by tumor expression, target genes selected from the score, substates and their checks. Steps 0 (counts check), 1 (gene
    filter, N = 3000, 2967 genes), 2 (selection statistics, three candidate lists) and 3 (audit of the lists)
    are run and audited (2026-11-19). Primary target list: V-abs, the 500 filtered genes with the largest variance of the score (checks run in step 4:
    the first 1000, and the union with the V-null list). Procedure
    in its sections 3 and 4, decisions and rationale in 8, results in 10. Step 4 (pooled embedding and clustering for
    three gene lists and two per-sample corrections; procedure in its section 5, results in 10.9) is run on HGCC,
    reviewed and audited. Chosen 2026-11-19: the list V-abs 500 (`ncd_ratio_utils.CHOSEN_LIST`). The correction
    is open (reopened by the user 2026-11-20): step 5 (resolution, annotation and figures under both corrections,
    final comparison; section 5.6, results 10.11) and step 6 (link of the labels to tumor stress under both
    corrections; section 5.7, results 10.12) are run and audited. The user keeps the correction open (2026-11-21);
    both sets of results are kept.
  - `plans/ncd_raw_ratio_exploration.md` — the parallel NCD analysis with the raw ratio c / n, requested by the
    advisor (created 2026-11-22). Rules (user): empty pair 1, nucleus only 0, cytoplasm only 10, cap 10 on all pairs
    (cap 5 as a check of the rankings only); the analysis runs on L = log2 of the ratio with the floor 1/cap. Same
    cells, gene filter, steps and code as the pseudo-count analysis (steps 0 and 1 shared; scripts in `raw_ratio/`
    mirror `pseudo_ratio/` through the score switch `ncd_ratio_utils.use_score`); both corrections in parallel.
    Steps 2R (gene selection, three candidate lists) and 3R (audit) are run and audited (2026-11-22). Chosen by the
    user: the V-null list, first 500 (`ncd_ratio_utils.TARGET_LISTS`). The two analyses are kept parallel; the
    substates of the two scores are NOT compared with each other (user, 2026-11-22). Procedure in its sections 5
    and 6, decisions in 9, results in 11. Step 4R (`raw_ratio/4_embedding.py` + `.sh`, SLURM array of 8 tasks: one
    list x two corrections x data, null, two halves; `4_review.py` local) is run on HGCC, reviewed and audited
    (2026-11-22; results in 11.3; commands in `code/1_exploration/README.md`). Both corrections are parallel
    approaches and neither is preferred. Step 5R (`raw_ratio/5_annotation.py`, local, about 3 min: resolution 1.2 and labels
    by gene class under both corrections, reviewed in its `CONFIG`) is run and audited (2026-11-23; procedure in 6.5,
    results in 11.4). Step 6R (`raw_ratio/6_stress.py`, local, 19 min: link of the labels to tumor stress under both
    corrections, no label left out) is run and audited (2026-11-23; procedure in 6.6, results in 11.5). All steps of
    this analysis are run; the correction stays open.
  - `plans/ncd_pathway_exploration.md` — the third, parallel NCD analysis, proposed by the advisor (created
    2026-11-26): sample-specific (BC, OC, CC, each on its own) and pathway-level, no clustering; the NCD of gene
    programs (pooled counts C and N per program and cell) is correlated with each stress source (26 axes, 10
    composites, separate figures), and pairs shared by the three samples are sought. The two earlier NCD analyses
    (pseudo-count and raw ratio) are final (user, 2026-11-26). One step at a time; each step needs the user's
    explicit go-ahead after the review of the one before. Steps 0 (`pathway/0_programs.py`: 50 programs from
    MSigDB 2026.2.Hs, 46 primary and 4 secondary = sparse secondary checks, each with category and function), 1
    (`1_coverage.py`, 12 min: coverage and metric checks; writes the pooled counts that later steps read) 1b
    (`1b_relative.py`, 29 min: relative ratio, activity of cells and neighbourhoods, neighbourhoods of 10, 20 and
    50 cells, 200 um tiles) and 1c (`1c_stress_check.py`, 1 min: the 26 stress axes on their own) are run and
    audited (2026-11-27); no NCD score has been correlated with a stress score yet. Findings: grouping gives a real ratio in 72 to 92 % of
    the cells; the ratio of a program is mostly the cell-wide lean; the program-specific part is small. Decided
    by the user (2026-11-27) for step 2: plain ratio with Spearman, no log; one cell-wide row plus a
    program-specific part, the relative ratio of counts pooled over a neighbourhood (a cell and its k nearest
    tumor cells); main analysis on the active cells of each program (top quarter of the neighbourhood activity;
    cell universe by activity, not detection); the tile-based analysis and single cells are secondary checks;
    all programs kept, weak ones marked. Neighbourhood size of the main analysis: 20 nearest tumor cells (user;
    `pathway_utils.MAIN_NEIGHBOURS`), 10 and 50 as checks. The unit of the correlation is the single cell. Stress
    of a cell: its own score for the environmental sources (the main interest), the mean over the same 20-cell
    neighbourhood for the expression-based sources, which are noisy in one cell (`pathway_utils.pooled_stress`);
    active cells by a threshold (activity of at least 2) is one more check. Step 2 (`2_correlation.py`, 18 min: main
    set, a parallel set on all cells, checks, other cell universes and nulls per sample; results in its 12.5) is
    run and audited (revised 2026-11-28): certain programs correlate with certain stress sources above the null
    (|rho| 0.1 to 0.4); the pattern is stable within a sample and differs between the samples under every cell
    universe tried. Step 3 (`3_cross_sample.py`, 75 s; results in its 12.6) is run and audited (2026-11-28): pairs
    shared by the three samples (same sign, interval excludes 0, |rho| of 0.05 or more in each; user's rule): 15
    environmental pairs of 4 primary programs in the main set, not more than chance; 24 on all cells, more than
    chance. All planned steps are run. Future direction (user, not started): finer groups of tumor cells and their
    real response (NCD) to environmental stress. Helper module `pathway/pathway_utils.py`; code in `code/1_exploration/2_ncd/pathway/`,
    output in `output/1_exploration/ncd/pathway/` (file lists in its `README.md`).
  - `plans/ncd_module_gene_baseline.md` and `plans/ncd_module_cell_baseline.md` — the residual-based NCD
    analysis, reframed 2026-12-04 after the talk with the advisor into two parallel, self-contained tasks: gene
    baseline (first) and gene + cell baseline (later; it removes the cell-wide lean and may overcorrect; neither
    is preferred; a comparison follows when both are complete). The advisor wants clear signals with few
    technical details: tumor substates with a spatial pattern and their link to tumor stress. Framing of both
    tasks (user): BC, OC, CC each on its own; all tumor cells (no "active cells"); score = residual of the
    cytoplasm / nucleus split against the baseline, summed over a gene group in a single cell (genes are
    grouped, cells are not pooled, also not in a check); features = the 46 primary curated programs of the
    pathway analysis (the 4 compact ones dropped); unsupervised clustering into substates (UMAP, tissue maps,
    heat maps, labels by NCD), then substates and scores against the 26 stress axes and 10 composites; single
    genes always run as a check. Steps: 0 baseline, 1 scores, 2 substates, 3 stress, 4 summary; every script is
    new, one step at a time after the user's go-ahead; steps and results are described in full technical
    detail, unnecessary sophisticated checks are left out. A search for data-driven modules is not part of the
    sequence: in single cells it fails (it finds expression programs and misses a planted module); it is a
    later exploratory step (gene-baseline document, section 9; scripts in
    `module/old/module_search_single_cells/`). State: gene-baseline step 0 (`gene_baseline/0_baseline.py`,
    local, 13 s) and step 1 (`1_scores.py`, local, 5 min: program and single-gene scores, comparison with the
    plain ratio) run and audited 2026-12-04 (results in its 13.1, 13.2: programs give a real ratio in 72 to 92 % of the cells
    against under 1 % for single genes; the residual score removes the fixed values and agrees slightly better
    between transcript halves than the plain ratio; program scores follow the lean, Spearman 0.4 to 0.86). Step 2
    (substates) is split (user): 2a embedding and clustering on three feature sets (pooled program z, program z
    with equal weight per gene, single-gene z; a grid of components, neighbours and resolutions; `2a_embedding.py` + `.sh`, HGCC array of 9 tasks, `make
    ncd-module-push` before and `make ncd-module-pull` after; commands in `code/1_exploration/README.md`) is
    run on HGCC and checked 2026-12-05. 2b (local): the selection of the clustering (`2b_selection.py`, 2 min) is run
    (its 13.4: the substates are 4 to 5 bands of the cell-wide lean; program profiles beyond the lean do not repeat
    between transcript halves), its proposal confirmed by the user; the annotation (`2b_annotation.py`, 2.5 min) is audited and its final run done
    2026-12-05 (its 13.5: the substates of the program sets are levels of the lean, no program confirmed; the single-gene
    set adds small substates set apart by one gene each, kept as their own substates). Step 3 (`3_stress.py`, 2 min; its 13.6) is run and audited 2026-12-05: the substates of the
    three feature sets against the pre-defined stress scores and stress subtypes (the substates from cytoplasmic expression are
    not used anywhere in this analysis, user); they differ little in stress, the links to crowding are explained by cell
    geometry. Step 4 (`4_summary.py`, 25 s; its 13.7) is run 2026-12-05: one summary figure per sample and feature set, an
    overview and two tables, read from steps 2b and 3. The gene-baseline task is concluded (conclusions in its section 14);
    the cell-baseline task and the comparison wait for the user's go-ahead. Lean-driven substates are the expected result and are labelled as such (user). Code in
    `code/1_exploration/2_ncd/module/gene_baseline|cell_baseline|shared/`, output in
    `output/1_exploration/ncd/module/gene_baseline|cell_baseline/`.
  - `plans/ncd_diagnosis.md` — recap of what is wrong with the NCD analyses so far (created 2026-12-16,
    split from the brainstorm document the same day). Advisor (2026-12-16): neither a new framework nor the
    cell-baseline task for now; both stay on hold. He first asks why the patterns of the raw-ratio analysis
    are not recovered after pooling genes and after the gene baseline. Its section 1 is the proposed
    diagnosis: a raw-ratio program cluster is expression of the program split by the cell-wide lean; every
    later score removes expression (table per analysis in 1.4) and the program-specific part that remains
    is small. Its section 2 is the advisor's real-data diagnostic check, run and audited 2026-12-16: tissue
    maps in OC and CC for the Interferon and Differentiation / stress categories of the raw-ratio
    annotation, per gene (three per sample and category) and per gene set (eight genes), under five
    measures (cytoplasmic expression, raw-ratio L, and the residual score without baseline, with the gene
    baseline, with gene and cell baseline). Scripts in `code/1_exploration/2_ncd/diagnostic/`, local:
    `0_genes.py` (1 min, gene lists), `1_maps.py` (2 min, 92 maps and 4 overviews), `2_checks.py` (1.5 min,
    independent recomputation and the tables behind the discussion; added in the audit with the user's
    approval); output in `output/1_exploration/ncd/diagnostic/`. Conclusion (its 2.6, 2.7): the per-gene
    pattern stays under every measure because it is the pattern of which cells express the gene; the
    direction adds a weak spatial structure that is mostly the cell-wide lean and goes with the cell
    baseline; the gene-set pattern loses its contrast with the first residual score, through the scaling
    to variance 1, not through the gene baseline; the diagnosis of section 1 is not revised. Its section 3
    is the last diagnostic step (user, 2026-12-20; after it the issue is closed and new frameworks follow):
    embedding and subtyping of the tumor cells on the raw ratio grouped by the 46 primary programs (counts
    summed per program, then L; single cells, five samples pooled, both corrections, no comparison with
    earlier labels). `set_utils.py`, `3_embedding.py` + `.sh` (HGCC array of 8 tasks; `make
    ncd-module-push` before, `make ncd-diagnostic-pull` after; commands in its 3.3) are written and
    checked locally; the HGCC run and the local annotation (`4_annotation.py`, not written) are pending.
    Nothing further is produced in it without the user's word.
  - `plans/subcellular_framework_brainstorm.md` — brainstorm of frameworks other than the NCD ratio
    (created 2026-12-06; ideas only, nothing implemented, not pursued for now; the reason for them is the
    diagnosis in `ncd_diagnosis.md`). Kept: F1 cytoplasmic activity given the nucleus (cytoplasmic program
    score minus what the nuclear state predicts), F2 state discordance (entering / sustained /
    resolving), F3 mechanistic gene classes. Dropped: RNA organisation; deferred: stress gradients. Agreed
    order if taken up: F1 and F2 first feasibility check, F3 a short reliability check.
  - `plans/ncd_module_exploration_archive.md` — ARCHIVE (2026-12-04) of the first version of that analysis
    (created 2026-11-29): gene-level residual, data-driven modules (NMF), adjustment ladder, units of 20
    neighbours. Its step 0 (`module/old/0_baseline.py`) and step 1a (`module/old/1a_structure.py` + `.sh`, HGCC array of
    9 tasks, `make ncd-module-pull`, `--assemble` locally) are run and audited (2026-12-02); helper
    `module/old/module_utils.py`; outputs in `output/1_exploration/ncd/module/old/`.
    Findings kept as background: the score over all genes (cell-wide lean) is reliable in single cells and
    follows the nucleus share of the cell area (about -0.8); one gene in one cell carries little; beyond the
    lean few modules hold up (BC 2 to 3, OC 1, CC 0). These scripts and outputs are the record of the first
    version and are not extended.
  - `plans/ncd_exploration_stale_residual_model.md` — STALE (2026-11-18). The first NCD analysis (binomial
    residual with a per-cell shift and scale; negative for 634 and 545 genes). The advisor judged the model
    wrong; kept for reference. Its scripts are in `code/1_exploration/old/ncd_residual/`, its outputs and logs
    in `output/1_exploration/old/ncd_residual/`.
  - Future stages (model implementation, simulation studies, real data analysis, ...) get their own document.
- Maintenance rule: a plan document always reflects the latest status and decisions. When updating, rewrite the
  affected sections and delete stale content; append a dated entry to the document's **Log** section for locked
  decisions and notable updates. Read the relevant plan document before starting non-trivial work.
- `plans/` also holds source documents (e.g. the original ideas doc) for reference.

## Environment and commands

```bash
make env-create          # conda env AIVC-env from code/utils/env.yaml
make env-update          # update --prune, or create if missing
make push                # DEFAULT GOAL: git add -A, commit "Auto-commit: <timestamp>", push origin main
make data-push-Xenium    # rsync data/Xenium* -> HGCC cluster (~/hulab/projects/AIVC/data)
make out-pull            # rsync HGCC output/ -> local output/ (never overwrites newer local files)
make pull_granule_data   # pull processed_data/granule_adata.h5ad files from HGCC
make ncd-push            # NCD pseudo-ratio step 4: gene lists -> HGCC;  make ncd-pull: results of 4_embedding -> local
make ncd-raw-push        # NCD raw-ratio step 4R: gene lists -> HGCC;  make ncd-raw-pull: results of 4_embedding -> local
make ncd-module-push     # NCD module analysis: program list -> HGCC;  make ncd-module-pull: parts/ of the HGCC jobs -> local
make ncd-diagnostic-pull # NCD diagnostic check, last step: results of diagnostic/3_embedding -> local (program list: ncd-module-push)
```

Add `-dry` to rsync targets to preview. Run `make` from the repo root.

Heavy Python steps run on the HGCC SLURM cluster: each `.py` has a sibling `.sh` wrapper that activates
`preprocessing-env` and `cd`s into its own directory; submit with `sbatch <name>.sh` from that directory.
Notebooks run locally in Jupyter. R scripts use `here::i_am()` and resolve paths from the repo root.

There is no build, test suite, or linter.

## Layout and path rules

- Python scripts and notebooks use relative paths `../../data/{dataset}/` and `../../output/{dataset}/`
  (`../../../` in the subfolders of `code/1_exploration/`, which sit one level deeper, and `../../../../` in
  `code/1_exploration/2_ncd/shared|pseudo_ratio|raw_ratio|pathway/`; the scripts in
  `2_ncd/module/gene_baseline|cell_baseline/` take their paths from `module/shared/residual_utils.py`, which
  resolves them from its own location), so the
  working directory must be the script's own folder. Do not run them from the repo root.
- `data/` and `output/` are gitignored except `data/_utils/`. `code/old/` and `code/test/` are ignored scratch;
  every archive folder `code/**/old/` is gitignored too (local and Dropbox only). `code/1_exploration/old/` is
  the archive of the superseded first exploration scripts and, in `ncd_residual/`, of the first NCD analysis
  (do not run).
- `output/2_exploration/<dataset>/` holds the Fig. 1 tables and figures; `<dataset>_quick/` holds development runs.
- `output/1_exploration/` holds the gene set (`enrichment/`), the subtype exploration per sample (`<dataset>/`,
  summary in `cross_sample/`) and pooled (`pooled*/`), the gene-set sensitivity (`gene_set_sensitivity/`), the
  stress analysis (`stress/`), the NCD analyses (`ncd/`: `shared/` for the steps without a score, `pseudo_ratio/`
  and `raw_ratio/` for the two scores, one numbered folder per step) and the
  archive of the first NCD analysis (`old/ncd_residual/`). A re-run empties the analysis subfolders it writes; the embedded `.h5ad` objects from
  HGCC, `enrichment_results.csv` and the cached stress table are kept.
- Per dataset: `data/<dataset>/raw_data/` (10x outputs) → `intermediate_data/` (cleaned AnnData) →
  `processed_data/` (compartment matrices, granules, pathway scores). `data/merged_data/` holds all datasets combined.

## Pipeline at a glance

Run each folder in the numeric order of its files; `data/_utils/` first (shared gene panel, cell-type
dictionaries, pathway GMT), then `1_preprocessing` → `2_outcome` → the two exploration folders.

- `code/1_preprocessing/`: clean per dataset → merge datasets → embed → plot.
- `code/2_outcome/`: split nuclear/cytoplasmic expression → ssGSEA → SG detection (mcDETECT) → SG ssGSEA →
  stress scores on the merged tumor object.
- `code/1_exploration/`: two analyses of the five carcinoma samples, one subfolder each (map in its `README.md`).
  `subtype_utils.py` at the top is shared; the subfolders add it to the import path (`..`, or `../..` from `2_ncd/*/`).
  - `1_cytoplasmic/`: target gene selection and tumor-cell subtype exploration (`1`-`5`; embeddings `2`/`4` as
    py+sh on HGCC, notebooks local) and the stress vs substate analysis (`6_stress_substates.ipynb` with
    `stress_utils.py` / `stress_figures.py`, local, about 1 h).
  - `2_ncd/`: the two NCD analyses in parallel subfolders. `shared/` holds the steps without a score (`0_counts.py`,
    `1_filter.py`, `check_upstream.py`, `gene_biotype.py`) and the helper modules (`ncd_ratio_utils.py`,
    `review_utils.py`, `annotation_utils.py`, `stress_link_utils.py`); `pseudo_ratio/` holds steps 2 to 6 of the
    pseudo-count log ratio (`plans/ncd_pseudo_ratio_exploration.md`); `raw_ratio/` holds the same steps of the raw
    ratio (`plans/ncd_raw_ratio_exploration.md`; `2_selection.py`, `3_audit.py`, `4_embedding.py`, `4_review.py`, `5_annotation.py` and `6_stress.py`; a raw-ratio script calls
    `ncd_ratio_utils.use_score("raw_ratio")`). Outputs mirror this in `output/1_exploration/ncd/`
    (`ncd_ratio_utils.step_dir`). Scripts numbered
    by step: `gene_biotype.py` (once, needs the network), `0_counts.py` (local, about 40 s), `1_filter.py` (seconds), `2_selection.py` (4 min), `3_audit.py` (4.5 min), with
    `ncd_ratio_utils.py`; `check_upstream.py` (4 min) audits the input matrices and is not a step. Step 4 is heavy:
    `4_embedding.py` + `4_embedding.sh` (SLURM array of 24 tasks on HGCC; `make ncd-push` before, `make ncd-pull`
    after; steps in `code/1_exploration/README.md`), then `4_review.py` (helpers in `review_utils.py`) locally, 2 min. Step 5: `5_annotation.py` (helpers in `annotation_utils.py`; reviewed resolution and labels in its `CONFIG`) locally, 2.5 min. Step 6: `6_stress.py` (helpers in `stress_link_utils.py`; imports `1_cytoplasmic/stress_utils.py` and `stress_figures.py`, reads the cached stress table) locally, 17 min. Later steps are implemented
    one at a time after review.
  - Outputs in `output/1_exploration/`. The scripts of the first NCD analysis (`7` to `13`, `ncd_utils.py`) are
    archived in `old/ncd_residual/`.
- `code/3_model/`: scGPT and UNI trial notebooks only.
- `code/2_exploration/`: Fig. 1 exploration. Light steps in `fig1_exploration.ipynb` (local, `AIVC-env`); heavy
  steps (clustering, DE, association) in `1_heavy.py` + `1_heavy.sh` on HGCC; outputs in `output/2_exploration/`.
  Execution order in its README.

## Must-know conventions

- Tumor cells are always `adata.obs["cell_type_merged"] == "Malignant cell"`.
- Transcript compartments: `in_nucleus == 1` is nuclear; `overlaps_nucleus == 0` is cytoplasmic.
- The preprocessing and outcome scripts share the same six-dataset `settings` dict, but the loop is often narrowed
  to one dataset while iterating. Check which datasets a notebook actually runs before assuming outputs exist for
  all. `code/1_exploration/` uses a fixed list of the five carcinoma samples (Skin, a melanoma, is excluded);
  `code/2_exploration/` uses all six (`config.py`).
- The compartment matrices in `processed_data/` contain all decoded transcripts (no QV >= 20 filter); per-cell depth
  must be computed from them, not from obs `total_counts` (which includes control probes).
