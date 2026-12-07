#!/bin/bash
#SBATCH --job-name=aging-corrected-summary
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=/ibex/scratch/projects/c2014/aging-pathology-genetics/logs/corrected-summary-%j.log
set -euo pipefail
cd /ibex/scratch/projects/c2014/aging-pathology-genetics
module load python/3.11.0
unset PYTHONPATH
export PYTHONNOUSERSITE=1
export TMPDIR="$PWD/work/tmp"
environment/python/bin/python code/genomics/association/summarize_scans.py --root work/association/corrected
environment/python/bin/python code/genomics/association/prepare_corrected_null_tasks.py
