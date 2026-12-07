#!/bin/bash
#SBATCH --job-name=aging-post-cal-diag
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:45:00
#SBATCH --output=/ibex/scratch/projects/c2014/aging-pathology-genetics/logs/post-cal-diag-%j.log
set -euo pipefail
cd /ibex/scratch/projects/c2014/aging-pathology-genetics
module load python/3.11.0 gemma/0.98.5 bcftools/1.16
unset PYTHONPATH
export PYTHONNOUSERSITE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export TMPDIR="$PWD/work/tmp"
environment/python/bin/python code/genomics/association/post_calibration_diagnostics.py
