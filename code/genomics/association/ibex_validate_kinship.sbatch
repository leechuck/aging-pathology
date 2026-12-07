#!/bin/bash
#SBATCH --job-name=aging-kinship-validate
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=/ibex/scratch/projects/c2014/aging-pathology-genetics/logs/kinship-validate-%j.log
set -euo pipefail
cd /ibex/scratch/projects/c2014/aging-pathology-genetics
module load python/3.11.0 bcftools/1.16 plink/2.0
unset PYTHONPATH
export PYTHONNOUSERSITE=1
export TMPDIR="$PWD/work/tmp"
environment/python/bin/python code/genomics/association/validate_kinship.py
