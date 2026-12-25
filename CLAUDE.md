# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project

The project studies **nucleocytoplasmic discordance (NCD)** of tumor cells in subcellular-resolution Xenium 5K
spatial transcriptomics: how the split of mRNA between nucleus and cytoplasm differs between genes, cells and
tissue regions, and what it says about the response of the tumor cell to stress. NCD is in the exploration
phase: several scores have been tried, and the applications and a better definition are being brainstormed.

AIVC, the AI virtual tumor cell model that gave the folder its name, is the planned downstream part: a model that
predicts NCD for data without compartment information (snRNA-seq, scRNA-seq), with "virtual stress" simulation.
Its design documents are in `plans/aivc_model/`; no model code exists.

Data: six FFPE Xenium 5K samples. The NCD analyses use the five carcinomas (BC, OC, CC, LC, Prostate; 623,838
tumor cells), several of them only BC, OC and CC. Skin (a melanoma) is used only in `fig1/`.

## State of the NCD work (2026-12-25)

- Ratio-based scores (pseudo-count log ratio, raw ratio), the pathway-level ratio and the residual score with a
  gene baseline are run and concluded. Their substates are levels of the cell-wide lean (the split over all genes
  of a cell, which follows the nucleus share of the cell area); the program-specific part is too small to
  measure in one cell (`plans/ncd_diagnosis.md`).
- Framework F1 (cytoplasm given the nucleus) was closed after its first step: no gain over cytoplasmic
  expression.
- Current: the big picture of applications and the remaining frameworks
  (`plans/subcellular_framework_brainstorm.md`). Nothing is chosen.

## Documentation rule

- `CLAUDE.md` holds only the essential project description and operating guides. Keep it short: status, results
  and decisions of an analysis belong in its plan document, not here.
- `plans/` holds one document per analysis (index, subfolders and the old-to-new path map of the reorganisation
  of 2026-12-25 in `plans/README.md`):
  - `subcellular_framework_brainstorm.md` — applications of an NCD measurement (section 1) and alternative
    frameworks F1 to F5. Ideas only.
  - `ncd_diagnosis.md` — why the scores so far reduce to the lean; the advisor's diagnostic checks. Complete.
  - `ncd_pseudo_ratio_exploration.md`, `ncd_raw_ratio_exploration.md` — the two ratio scores in parallel: gene
    selection, pooled embedding, substates, stress link. All steps run; the per-sample correction (zscore or
    depth) stays open; the substates of the two scores are not compared with each other.
  - `ncd_pathway_exploration.md` — NCD of 46 gene programs per sample (BC, OC, CC) against the stress sources.
    All steps run.
  - `ncd_module_gene_baseline.md` — residual-based score of gene programs with a gene baseline; substates;
    stress. Concluded. The cell-baseline task (`old/ncd_module_cell_baseline.md`) is on hold.
  - `ncd_conditional_exploration.md` — framework F1. Closed after step 0.
  - `fig1_exploration.md`, `subtype_exploration.md`, `stress_substate_exploration.md` — reference analyses on
    expression: nuclear against cytoplasmic expression; the 634 target genes and the expression substates; the
    stress axes. Complete; the NCD code reads their outputs.
  - `data_processing.md` — the upstream pipeline.
  - `aivc_model/` (downstream model), `references/` (source documents), `old/` (retired documents).
- Maintenance rule: a plan document always reflects the latest status and decisions. When updating, rewrite the
  affected sections and delete stale content; append a dated entry to the document's **Log** for locked
  decisions and notable updates. Read the relevant plan document before starting non-trivial work.
- A new analysis gets its own plan document, its own folder `code/3_ncd/<name>/` and the output folder
  `output/3_ncd/<name>/`.

## Working rules

- One step at a time: a step is implemented and run only after the user's go-ahead, and reviewed before the
  next. Produce what the advisor asked for; add no extra analysis without asking.
- Ask where a heavy run goes (local or HGCC) before starting it.
- Every stage ships intuitive figures (UMAPs, tissue maps, heat maps), also for negative results; figures at
  300 dpi.
- The substates from cytoplasmic expression are not used in the NCD module analysis.

## Environment and commands

```bash
make env-create          # conda env AIVC-env from code/utils/env.yaml
make env-update          # update --prune, or create if missing
make push                # DEFAULT GOAL: git add -A, commit "Auto-commit: <timestamp>", push origin main
make data-push-Xenium    # rsync data/Xenium* -> HGCC cluster (~/hulab/projects/AIVC/data)
make out-pull            # rsync HGCC output/ -> local output/ (never overwrites newer local files)
make pull_granule_data   # pull processed_data/granule_adata.h5ad files from HGCC
make enrich-push         # the 634 genes (output/3_ncd/expression/enrichment/) -> HGCC
make ncd-push            # pseudo-ratio step 4: gene lists -> HGCC;  make ncd-pull: results of 4_embedding -> local
make ncd-raw-push        # raw-ratio step 4R: gene lists -> HGCC;    make ncd-raw-pull: results of 4_embedding -> local
make ncd-module-push     # program list -> HGCC;                     make ncd-module-pull: parts/ of the module jobs -> local
make ncd-diagnostic-pull # results of diagnostic/3_embedding -> local (program list: ncd-module-push)
```

Add `-dry` to rsync targets to preview. Run `make` from the repo root.

Heavy Python steps run on the HGCC SLURM cluster: each `.py` has a sibling `.sh` wrapper that activates
`preprocessing-env` and `cd`s into its own directory; submit with `sbatch <name>.sh` from that directory.
Commands per analysis are in `code/3_ncd/README.md`. Local scripts and notebooks run in `AIVC-env`. R scripts use
`here::i_am()` and resolve paths from the repo root. There is no build, test suite, or linter.

## Layout and path rules

```
code/1_preprocessing/   clean per dataset -> merge -> embed -> plot
code/2_outcome/         nuclear / cytoplasmic expression -> ssGSEA -> RNA granules (mcDETECT) -> stress scores
code/3_ncd/             the NCD stage: one subfolder per analysis, subtype_utils.py shared, map in README.md
    fig1/  expression/                          reference analyses on expression
    shared/  pseudo_ratio/  raw_ratio/          ratio scores (shared/ = steps 0, 1 and the helper modules)
    pathway/  module/  diagnostic/  conditional/
code/utils/             env.yaml
output/3_ncd/<name>/    outputs of code/3_ncd/<name>/ (file lists in output/3_ncd/README.md)
output/<dataset>/, output/merged_data/          outputs of preprocessing and outcome
data/<dataset>/         raw_data/ (10x outputs) -> intermediate_data/ (cleaned AnnData) -> processed_data/
                        (compartment matrices, granules, pathway scores); data/merged_data/ = all datasets
data/_utils/            shared gene panel, cell-type dictionaries, pathway GMT, gene biotypes
plans/                  plan documents
```

- Run every script and notebook from its own folder; paths are relative to it. The repository root is `../../`
  from `code/1_preprocessing/` and `code/2_outcome/`, `../../../` from `code/3_ncd/<name>/`, `../../../../` from
  `code/3_ncd/module/<task>/`. Some helpers resolve the root from their own location (`module/shared/
  residual_utils.py`, `conditional/conditional_utils.py`, `diagnostic/2_checks.py`).
- Imports between analyses go through `sys.path`: `..` for `subtype_utils.py`, `../shared` for the ratio helpers,
  `../expression` for `stress_utils.py` and `stress_figures.py`. A raw-ratio script calls
  `ncd_ratio_utils.use_score("raw_ratio")` right after importing `ncd_ratio_utils`.
- The NCD analyses read from the reference analysis: the 634 genes (`output/3_ncd/expression/enrichment/`), the
  cached stress table (`expression/stress/stress_axes/`), the pooled objects (`expression/pooled_sample_corrected*/`),
  and the program list `output/3_ncd/pathway/0_programs/programs.gmt`.
- A re-run empties the output subfolders it writes; the embedded `.h5ad` objects from HGCC,
  `enrichment_results.csv` and the cached stress table are kept. `--quick` writes to `<step>_quick/` (delete
  afterwards).
- `data/` and `output/` are gitignored except `data/_utils/`. `code/old/`, `code/test/` and every `code/**/old/`
  are gitignored archives or scratch (local and Dropbox only); do not run or extend them. `code/old/
  aivc_model_trials/` holds the scGPT and UNI trial notebooks.
- `output/` on HGCC mirrors the local layout; a folder moved locally has to be moved there too.

## Must-know conventions

- Tumor cells are always `adata.obs["cell_type_merged"] == "Malignant cell"`.
- Transcript compartments: `in_nucleus == 1` is nuclear; `overlaps_nucleus == 0` is cytoplasmic.
- The compartment matrices in `processed_data/` contain all decoded transcripts (no QV >= 20 filter); per-cell
  depth must be computed from them, not from obs `total_counts` (which includes control probes).
- The preprocessing and outcome scripts share the same six-dataset `settings` dict, but the loop is often
  narrowed to one dataset while iterating. Check which datasets a notebook actually runs before assuming outputs
  exist for all. `code/3_ncd/` uses a fixed list of the five carcinoma samples; `fig1/` uses all six
  (`config.py`).
- The panel lacks MALAT1, NEAT1 and XIST. All samples are FFPE; H&E exists for OC only.
