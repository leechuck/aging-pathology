#!/bin/bash
#SBATCH --job-name=aging-calibration-summary
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --output=/ibex/scratch/projects/c2014/aging-pathology-genetics/logs/calibration-summary-%j.log
set -euo pipefail
cd /ibex/scratch/projects/c2014/aging-pathology-genetics
module load python/3.11.0 gemma/0.98.5
unset PYTHONPATH
export PYTHONNOUSERSITE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export TMPDIR="$PWD/work/tmp"
environment/python/bin/python code/genomics/association/summarize_corrected_calibration.py
