#!/bin/bash
#SBATCH --job-name=aging-genetic-scan
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --array=1-19%4
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=12:00:00
#SBATCH --output=/ibex/scratch/projects/c2014/aging-pathology-genetics/logs/scan-%A_%a.log
set -euo pipefail
cd /ibex/scratch/projects/c2014/aging-pathology-genetics
module load python/3.11.0 bcftools/1.16 gemma/0.98.5
unset PYTHONPATH
export PYTHONNOUSERSITE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export TMPDIR="$PWD/work/tmp"
environment/python/bin/python code/genomics/association/scan_chromosome.py --chrom "$SLURM_ARRAY_TASK_ID"
