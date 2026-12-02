#!/bin/bash
#SBATCH --job-name=ncd_module_1a
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
#SBATCH --array=0-8
#SBATCH --time=06:00:00
#SBATCH --mem=32G
#SBATCH --cpus-per-task=16
#SBATCH --partition=nodes
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=cyuan36@emory.edu

# Module-level NCD analysis, step 1a at rung 0: module structure of the gene-level NCD (1a_structure.py;
# plans/ncd_module_exploration.md section 8.3). SLURM array of 9 tasks, one per sample and data set: the
# computation stage only. Task id = 3 x sample + data set (samples 0 BC, 1 OC, 2 CC; data sets 0 data, 1 null (i),
# 2 null (ii)). A task runs 45 NMF fits, 16 side by side with one thread each, and writes
# output/1_exploration/ncd/module/1a_structure/R0_gene/parts/<sample>/<data set>/. The parts are independent (own
# random streams). The tables and figures are assembled locally.
#
# Needs on HGCC:
#   data/<sample>/processed_data/{cytoplasmic,nuclear}_expression_matrix.npz, cell_ids.npy, gene_ids.npy and
#   data/<sample>/intermediate_data/adata.h5ad of BC, OC and CC (already there from the earlier jobs),
#   data/_utils/gene_biotype.csv (git),
#   code: this folder, ../pathway/pathway_utils.py, ../shared/, ../../1_cytoplasmic/stress_utils.py,
#   ../../subtype_utils.py (git). No output of another step is read.
#
# Steps
#   1  local, repo root:  make push
#   2  HGCC:              cd ~/hulab/projects/AIVC && git pull
#   3  HGCC:              cd ~/hulab/projects/AIVC/code/1_exploration/2_ncd/module && mkdir -p logs && sbatch 1a_structure.sh
#                         (logs/ is not in git; SLURM needs it before the job starts)
#   4  HGCC:              squeue -u $USER ; tail logs/ncd_module_1a_<job>_<task>.out
#   5  HGCC, if a task failed:  sbatch --array=<ids> 1a_structure.sh      (a task recomputes its part from the start)
#   6  local, repo root:  make ncd-module-pull-dry ; make ncd-module-pull
#   7  local:             cd code/1_exploration/2_ncd/module && python 1a_structure.py --assemble      (AIVC-env)

set -euo pipefail

module purge
module load miniconda3
# The tasks of an array start at the same moment, and conda can crash when several start it at once (task 6 of
# job 5098595). So the activation is tried up to three times, with a random wait between the tries.
activated=0
for try in 1 2 3; do
    if hook="$(conda shell.bash hook)" && eval "$hook" && conda activate preprocessing-env \
            && [ "${CONDA_DEFAULT_ENV:-}" = "preprocessing-env" ]; then
        activated=1
        break
    fi
    echo "conda activation failed (try $try of 3)"
    sleep $((5 + RANDOM % 20))
done
if [ "$activated" != 1 ]; then echo "preprocessing-env could not be activated"; exit 1; fi

cd ~/hulab/projects/AIVC/code/1_exploration/2_ncd/module

echo "Host: $(hostname)"
echo "Job:  ${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}"
echo "PWD:  $(pwd)"
which python
python --version

# one fit per core: the solver is single-threaded, so one BLAS thread per fit
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

if [ ! -f ../../../../data/_utils/gene_biotype.csv ]; then echo "Missing data/_utils/gene_biotype.csv: run 'git pull'"; exit 1; fi
for s in Xenium_5K_BC Xenium_5K_OC Xenium_5K_CC; do
    for f in processed_data/cytoplasmic_expression_matrix.npz processed_data/nuclear_expression_matrix.npz \
             processed_data/cell_ids.npy processed_data/gene_ids.npy intermediate_data/adata.h5ad; do
        if [ ! -f "../../../../data/$s/$f" ]; then echo "Missing data/$s/$f"; exit 1; fi
    done
done
python3 -c "import sklearn, scipy, joblib, anndata; print('scikit-learn', sklearn.__version__, 'scipy', scipy.__version__)"
python3 -c "import module_utils" || { echo "module_utils cannot be imported in this environment"; exit 1; }

python3 1a_structure.py --sample $((SLURM_ARRAY_TASK_ID / 3)) --dataset $((SLURM_ARRAY_TASK_ID % 3)) --jobs "$SLURM_CPUS_PER_TASK"

echo "Job finished at $(date)"
