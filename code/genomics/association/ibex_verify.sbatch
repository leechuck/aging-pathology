#!/bin/bash
#SBATCH --job-name=aging-genomes-verify
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=02:00:00
#SBATCH --output=/ibex/scratch/projects/c2014/aging-pathology-genetics/logs/verify-%j.log
set -euo pipefail
cd /ibex/scratch/projects/c2014/aging-pathology-genetics
module load python/3.11.0
python3 code/genomics/association/verify_inputs.py
module load bcftools/1.16
mkdir -p work/tmp
python3 code/genomics/association/filter_mgp.py --fixture work/filter-fixture
sbatch --dependency=afterok:"$SLURM_JOB_ID" code/genomics/association/ibex_filter.sbatch
