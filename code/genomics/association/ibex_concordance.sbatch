#!/bin/bash
#SBATCH --job-name=aging-genetic-concordance
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=02:00:00
#SBATCH --output=/ibex/scratch/projects/c2014/aging-pathology-genetics/logs/concordance-%j.log
set -euo pipefail
cd /ibex/scratch/projects/c2014/aging-pathology-genetics
module load python/3.11.0 bcftools/1.16
unset PYTHONPATH
export PYTHONNOUSERSITE=1
export TMPDIR="$PWD/work/tmp"
environment/python/bin/python code/genomics/association/check_concordance.py
