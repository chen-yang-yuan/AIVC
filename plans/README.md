# plans

One document per analysis or stage. A document always holds the latest status and decisions and ends with a
dated Log. Status of each document: its own header; one-line summary: `CLAUDE.md`.

## Documents

NCD, the focus of the project (code in `code/3_ncd/<folder>/`, output in `output/3_ncd/<folder>/`):

| Document | Analysis | Folder |
|---|---|---|
| `subcellular_framework_brainstorm.md` | Big picture: applications of an NCD measurement; alternative frameworks | none (ideas) |
| `ncd_diagnosis.md` | Why the NCD scores so far show the cell-wide lean; the advisor's diagnostic checks | `diagnostic/` |
| `ncd_pseudo_ratio_exploration.md` | NCD as the pseudo-count log ratio; substates; stress | `shared/`, `pseudo_ratio/` |
| `ncd_raw_ratio_exploration.md` | NCD as the raw ratio; substates; stress | `shared/`, `raw_ratio/` |
| `ncd_pathway_exploration.md` | NCD of gene programs per sample against stress | `pathway/` |
| `ncd_module_gene_baseline.md` | Residual-based NCD of gene programs, gene baseline | `module/` |
| `ncd_conditional_exploration.md` | Framework F1, cytoplasm given the nucleus (closed) | `conditional/` |

Reference analyses on expression (inputs and background of the NCD analyses):

| Document | Analysis | Folder |
|---|---|---|
| `fig1_exploration.md` | Nuclear against cytoplasmic expression, six samples, artifact controls | `fig1/` |
| `subtype_exploration.md` | The 634 target genes and the substates from cytoplasmic expression | `expression/` |
| `stress_substate_exploration.md` | Stress axes and their link to the expression substates | `expression/` |
| `data_processing.md` | Upstream pipeline: preprocessing, compartment matrices, stress scores | `code/1_preprocessing/`, `code/2_outcome/` |

Subfolders:

- `aivc_model/`: the downstream model (prediction of NCD): `AIVC_plan.md`, `AIVC Model Design Tracker.md`. Not
  active while NCD is in exploration.
- `references/`: source documents (the advisor's ideas documents, `RNA_colocalization.pdf`).
- `old/`: retired documents: `ncd_exploration_stale_residual_model.md` (first NCD analysis, stale),
  `ncd_module_exploration_archive.md` (first version of the module analysis), `ncd_module_cell_baseline.md`
  (cell-baseline task, on hold).

## Path map of the reorganisation (2026-12-25)

The project folder was reorganised around NCD. Dated Log entries written before 2026-12-25 keep the old paths;
read them with this map.

| Old | New |
|---|---|
| `code/1_exploration/` | `code/3_ncd/` |
| `code/1_exploration/1_cytoplasmic/` | `code/3_ncd/expression/` |
| `code/1_exploration/2_ncd/<analysis>/` (`shared`, `pseudo_ratio`, `raw_ratio`, `pathway`, `module`, `diagnostic`) | `code/3_ncd/<analysis>/` |
| `code/1_exploration/3_conditional/` | `code/3_ncd/conditional/` |
| `code/1_exploration/old/`, `subtype_utils.py`, `README.md` | `code/3_ncd/old/`, `code/3_ncd/subtype_utils.py`, `code/3_ncd/README.md` |
| `code/2_exploration/` | `code/3_ncd/fig1/` |
| `code/3_model/` | `code/old/aivc_model_trials/` (archive, not in git) |
| `output/1_exploration/ncd/<analysis>/` | `output/3_ncd/<analysis>/` |
| `output/1_exploration/conditional/`, `output/1_exploration/old/` | `output/3_ncd/conditional/`, `output/3_ncd/old/` |
| `output/1_exploration/<name>/` (`enrichment`, `Xenium_5K_*`, `cross_sample`, `pooled*`, `gene_set_sensitivity`, `stress`) | `output/3_ncd/expression/<name>/` |
| `output/2_exploration/` | `output/3_ncd/fig1/` |
| `plans/AIVC_plan.md`, `plans/AIVC Model Design Tracker.md` | `plans/aivc_model/` |
| `plans/AIVC_ideas_*.docx`, `plans/RNA_colocalization.pdf` | `plans/references/` |
| `plans/ncd_exploration_stale_residual_model.md`, `plans/ncd_module_exploration_archive.md` | `plans/old/` |

Unchanged: `code/1_preprocessing/`, `code/2_outcome/`, `code/utils/`, `code/test/`, `code/old/`, all of `data/`,
`output/<dataset>/`, `output/merged_data/`, `output/old/`, the names of the `make` targets.

Relative paths: a script in `code/3_ncd/<analysis>/` reaches the repository root with `../../../`; a script in
`code/3_ncd/module/<task>/` with `../../../../`. Archived scripts (`code/**/old/`) were not updated.

Not updated on purpose: dated Log entries, stored outputs of the notebooks, text files inside `output/`
(`summary.txt`, logs), archived code.

## The same move on HGCC

`output/` on HGCC is not in git and mirrors the local layout. It was moved by the user on 2026-12-25 with the
commands below, after `git pull` (kept as the record; a folder moved locally in future has to be moved on HGCC
the same way, or `make out-pull` downloads the old folder again):

```bash
cd ~/hulab/projects/AIVC/output
mkdir -p 3_ncd/expression
if [ -d 1_exploration/ncd ]; then mv 1_exploration/ncd/* 3_ncd/ && rmdir 1_exploration/ncd; fi
for d in conditional old; do if [ -e 1_exploration/$d ]; then mv 1_exploration/$d 3_ncd/; fi; done
mv 1_exploration/* 3_ncd/expression/ && rmdir 1_exploration
if [ -d 2_exploration ]; then mv 2_exploration 3_ncd/fig1; fi
```

Then locally `make out-pull-dry` should list no file of `3_ncd/` to transfer. The SLURM logs and `old/` folders
under `code/1_exploration/` and `code/2_exploration/` on HGCC are not in git and stay behind after `git pull`;
move or delete them by hand.
