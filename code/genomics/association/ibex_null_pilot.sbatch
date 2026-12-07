#!/bin/bash
#SBATCH --job-name=aging-genetic-null-pilot
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --output=/ibex/scratch/projects/c2014/aging-pathology-genetics/logs/null-pilot-%j.log
set -euo pipefail
cd /ibex/scratch/projects/c2014/aging-pathology-genetics
module load python/3.11.0 gemma/0.98.5
unset PYTHONPATH
export PYTHONNOUSERSITE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export TMPDIR="$PWD/work/tmp"
environment/python/bin/python code/genomics/association/calibrate_null.py work/association/primary/chr19/neoplastic_count_12M --replicates 10
