#!/bin/bash
#SBATCH --job-name=phewas-validate
#SBATCH --account=pi-hohndor
#SBATCH --partition=debug
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=/ibex/scratch/projects/c2014/aging-pathology-genetics/logs/phewas-validate-%j.log
set -euo pipefail
cd /ibex/scratch/projects/c2014/aging-pathology-genetics
module load python/3.11.0
unset PYTHONPATH; export PYTHONNOUSERSITE=1
export OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 MKL_NUM_THREADS=4
export TMPDIR="$PWD/work/tmp"
environment/python/bin/python code/genomics/phewas/validate_against_gemma.py
