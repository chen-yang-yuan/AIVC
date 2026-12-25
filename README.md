# AIVC

Nucleocytoplasmic discordance (NCD) of tumor cells in subcellular-resolution Xenium 5K spatial transcriptomics:
how the split of a cell's mRNA between nucleus and cytoplasm differs between cells and genes, and what it says
about the response of the tumor cell to stress. The project is in the exploration phase. The AI virtual cell
(AIVC) model is the planned downstream part: prediction of NCD for data without compartment information.

| Folder | Content |
|---|---|
| `code/1_preprocessing/` | Cleaning, merging and embedding of the Xenium samples |
| `code/2_outcome/` | Nuclear and cytoplasmic expression matrices, pathway scores, RNA granules, stress scores |
| `code/3_ncd/` | The NCD analyses, one subfolder per analysis (map in its `README.md`) |
| `code/utils/` | Conda environment (`env.yaml`) |
| `data/` | Raw, intermediate and processed data per sample (not in git, except `data/_utils/`) |
| `output/` | Results; `output/3_ncd/<analysis>/` mirrors `code/3_ncd/<analysis>/` (not in git) |
| `plans/` | One document per analysis: design, decisions, results (index in `plans/README.md`) |

Commands: `Makefile` (`make push`, the rsync targets for the HGCC cluster, the conda helpers). Operating guide:
`CLAUDE.md`.
