#!/bin/bash
#SBATCH --job-name=aging-tested-genes
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --array=1-19%4
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --output=/ibex/scratch/projects/c2014/aging-pathology-genetics/logs/tested-genes-%A_%a.log
set -euo pipefail
cd /ibex/scratch/projects/c2014/aging-pathology-genetics
module load python/3.11.0 bedtools/2.30.0
unset PYTHONPATH
export PYTHONNOUSERSITE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export TMPDIR="$PWD/work/tmp"
environment/python/bin/python code/genomics/association/prepare_tested_genes.py --chrom "$SLURM_ARRAY_TASK_ID"
