#!/bin/bash
#SBATCH --job-name=aging-genetic-identity
#SBATCH --account=pi-hohndor
#SBATCH --partition=debug
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=01:00:00
#SBATCH --output=/ibex/scratch/projects/c2014/aging-pathology-genetics/logs/identity-%j.log
set -euo pipefail
cd /ibex/scratch/projects/c2014/aging-pathology-genetics
module load python/3.11.0 bcftools/1.16
export TMPDIR="$PWD/work/tmp"
python3 code/genomics/association/resolve_strain_identity.py
