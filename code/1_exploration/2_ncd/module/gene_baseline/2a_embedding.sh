#!/bin/bash
#SBATCH --job-name=ncd_gb_2a
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
#SBATCH --array=0-8
#SBATCH --time=08:00:00
#SBATCH --mem=64G
#SBATCH --cpus-per-task=16
#SBATCH --partition=nodes
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=cyuan36@emory.edu

# Gene-baseline task, step 2a: embedding and clustering of the tumor cells on their NCD scores (2a_embedding.py;
# plans/ncd_module_gene_baseline.md section 5.2). SLURM array of 9 independent tasks, one per sample and feature
# set: task id = 3 x sample + set (samples 0 BC, 1 OC, 2 CC; sets 0 pooled, 1 equal, 2 genes). Inside a task:
# stage 1, the PCA of the three versions of the data (all transcripts, two halves) as three processes; stage 2,
# the grid of settings (components used x neighbours) on every version, 30 jobs (24 for genes) in a pool of
# cores / 2 processes with 2 threads each. The threads per job are fixed in the script, so the result does not
# depend on the number of cores. A task
# writes output/1_exploration/ncd/module/gene_baseline/2a_embedding/parts/<sample>/<set>/ and empties only that
# folder at its start.
#
# Needs on HGCC:
#   data/<sample>/processed_data/{cytoplasmic,nuclear}_expression_matrix.npz, cell_ids.npy, gene_ids.npy of BC, OC
#   and CC (already there), data/_utils/gene_biotype.csv (git),
#   output/1_exploration/ncd/pathway/0_programs/programs.gmt (make ncd-module-push),
#   code: this folder and ../shared/ (git).
#
# Steps
#   1  local, repo root:  make push ; make ncd-module-push
#   2  HGCC:              cd ~/hulab/projects/AIVC && git pull
#   3  HGCC:              cd ~/hulab/projects/AIVC/code/1_exploration/2_ncd/module/gene_baseline && mkdir -p logs && sbatch 2a_embedding.sh
#                         (logs/ is not in git; SLURM needs it before the job starts)
#   4  HGCC:              squeue -u $USER ; tail logs/ncd_gb_2a_<job>_<task>.out
#                         done: ls ../../../../../output/1_exploration/ncd/module/gene_baseline/2a_embedding/parts/*/*/done.txt   (9 files)
#   5  HGCC, if a task failed:  sbatch --array=<ids> 2a_embedding.sh
#   6  local, repo root:  make ncd-module-pull-dry ; make ncd-module-pull

set -euo pipefail

module purge
module load miniconda3
# Conda can fail at the start of a task when the shared file system does not answer for a moment, so the
# activation is tried up to three times with a random wait between the tries.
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

cd ~/hulab/projects/AIVC/code/1_exploration/2_ncd/module/gene_baseline

echo "Host: $(hostname)"
echo "Job:  ${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}"
echo "PWD:  $(pwd)"
which python
python --version

ROOT=../../../../..
if [ ! -f $ROOT/data/_utils/gene_biotype.csv ]; then echo "Missing data/_utils/gene_biotype.csv: run 'git pull'"; exit 1; fi
if [ ! -f $ROOT/output/1_exploration/ncd/pathway/0_programs/programs.gmt ]; then
    echo "Missing output/1_exploration/ncd/pathway/0_programs/programs.gmt: run 'make ncd-module-push' locally"; exit 1
fi
for s in Xenium_5K_BC Xenium_5K_OC Xenium_5K_CC; do
    for f in cytoplasmic_expression_matrix.npz nuclear_expression_matrix.npz cell_ids.npy gene_ids.npy; do
        if [ ! -f "$ROOT/data/$s/processed_data/$f" ]; then echo "Missing data/$s/processed_data/$f"; exit 1; fi
    done
done
python3 -c "
import scanpy, anndata, umap, joblib, scipy
print('scanpy', scanpy.__version__, 'anndata', anndata.__version__, 'umap', umap.__version__, 'joblib', joblib.__version__, 'scipy', scipy.__version__)
try:
    import leidenalg; print('clustering: leiden')
except Exception:
    import louvain; print('clustering: louvain (leidenalg is not installed)')
"

SETS=(pooled equal genes)
python3 2a_embedding.py --sample $((SLURM_ARRAY_TASK_ID / 3)) --features "${SETS[$((SLURM_ARRAY_TASK_ID % 3))]}" --jobs "$SLURM_CPUS_PER_TASK"

echo "Job finished at $(date)"
