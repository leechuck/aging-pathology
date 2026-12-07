#!/bin/bash
#SBATCH --job-name=aging-mgp-filter
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --array=1-19%4
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=08:00:00
#SBATCH --output=/ibex/scratch/projects/c2014/aging-pathology-genetics/logs/mgp-filter-%A_%a.log
set -euo pipefail
cd /ibex/scratch/projects/c2014/aging-pathology-genetics
module load python/3.11.0 bcftools/1.16
export TMPDIR="$PWD/work/tmp"
python3 code/genomics/association/filter_mgp.py --source code/data/genomics/mgp_REL2021_snps.vcf.gz --output "work/mgp/chr${SLURM_ARRAY_TASK_ID}.bcf" --samples code/data/genomics/metadata/mgp_fixed_samples.txt --region "$SLURM_ARRAY_TASK_ID"
module load plink/2.0
python3 code/genomics/association/prepare_kinship.py --chrom "$SLURM_ARRAY_TASK_ID"
