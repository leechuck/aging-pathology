#!/bin/bash
#SBATCH --job-name=aging-gene-annotation
#SBATCH --account=pi-hohndor
#SBATCH --partition=debug
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:30:00
#SBATCH --output=/ibex/scratch/projects/c2014/aging-pathology-genetics/logs/annotation-%j.log
set -euo pipefail
cd /ibex/scratch/projects/c2014/aging-pathology-genetics
module load python/3.11.0
unset PYTHONPATH
export PYTHONNOUSERSITE=1
export TMPDIR="$PWD/work/tmp"
environment/python/bin/python code/genomics/association/prepare_gene_annotation.py
