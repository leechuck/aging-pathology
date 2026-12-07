#!/bin/bash
#SBATCH --job-name=aging-genetics-fixture
#SBATCH --account=pi-hohndor
#SBATCH --partition=debug
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --output=/ibex/scratch/projects/c2014/aging-pathology-genetics/logs/fixture-%j.log
set -euo pipefail
cd /ibex/scratch/projects/c2014/aging-pathology-genetics
module load python/3.11.0 bcftools/1.16 gemma/0.98.5 plink/2.0
unset PYTHONPATH
export PYTHONNOUSERSITE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export TMPDIR="$PWD/work/tmp"
environment/python/bin/python code/genomics/association/test_gemma_interface.py
environment/python/bin/python code/genomics/association/filter_mgp.py --fixture work/filter-fixture
