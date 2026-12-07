#!/bin/bash
# Run on ws, where the already verified bulk inputs reside. File transfer only.
set -euo pipefail
cd /mnt/data2/workspaces/aging-pathology-genomics
remote=ibex:/ibex/scratch/projects/c2014/aging-pathology-genetics
rsync -a --partial --append-verify code/data/genomics/ "$remote/code/data/genomics/"
rsync -a --partial --append-verify --relative code/data/long-read/extracted/SNP/S39/ code/data/long-read/extracted/INDEL/S39/ "$remote/"
rsync -a --partial --append-verify --relative code/results/genomics/snp-audit/ code/results/genomics/indel-audit/ code/results/genomics/sv-audit/ "$remote/"
printf 'Bulk transfer complete\n'
ssh ibex 'cd /ibex/scratch/projects/c2014/aging-pathology-genetics && sbatch code/genomics/association/ibex_verify.sbatch'
