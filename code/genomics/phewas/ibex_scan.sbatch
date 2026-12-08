#!/bin/bash
#SBATCH --job-name=phewas-scan
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=12:00:00
#SBATCH --output=/ibex/scratch/projects/c2014/aging-pathology-genetics/logs/phewas-scan-%A_%a.log
# Submit with --array=0-N%M; PER_TASK traits per array task (env, default 5).
set -euo pipefail
cd /ibex/scratch/projects/c2014/aging-pathology-genetics
module load python/3.11.0
unset PYTHONPATH; export PYTHONNOUSERSITE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export TMPDIR="$PWD/work/tmp"
out=work/phewas/units/task_$(printf %05d "$SLURM_ARRAY_TASK_ID").tsv
[ -s "$out" ] && { echo "done already: $out"; exit 0; }
environment/python/bin/python code/genomics/phewas/run_task.py --task "$SLURM_ARRAY_TASK_ID" --per-task "${PER_TASK:-5}" --sims 999
