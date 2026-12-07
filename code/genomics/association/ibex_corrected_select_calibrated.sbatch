#!/bin/bash
#SBATCH --job-name=aging-select-calibrated
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:20:00
#SBATCH --output=/ibex/scratch/projects/c2014/aging-pathology-genetics/logs/select-calibrated-%j.log
set -euo pipefail
cd /ibex/scratch/projects/c2014/aging-pathology-genetics
module load python/3.11.0
unset PYTHONPATH
export PYTHONNOUSERSITE=1
export TMPDIR="$PWD/work/tmp"
environment/python/bin/python code/genomics/association/select_calibrated_candidates.py
