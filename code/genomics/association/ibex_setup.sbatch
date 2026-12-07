#!/bin/bash
#SBATCH --job-name=aging-genetics-setup
#SBATCH --account=pi-hohndor
#SBATCH --partition=batch
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=/ibex/scratch/projects/c2014/aging-pathology-genetics/logs/setup-%j.log
set -euo pipefail
cd /ibex/scratch/projects/c2014/aging-pathology-genetics
mkdir -p work/tmp environment
export TMPDIR="$PWD/work/tmp"
module load python/3.11.0 bcftools/1.16 gemma/0.98.5 plink/2.0
unset PYTHONPATH
export PYTHONNOUSERSITE=1
module list 2> environment/modules.txt
python3 -m venv environment/python
 environment/python/bin/python -m pip install pandas==2.3.3 numpy==2.3.5 scipy==1.16.3 matplotlib==3.10.7 networkx==3.6
 environment/python/bin/python -m pip freeze > environment/requirements.lock
bcftools --version > environment/bcftools.txt
gemma -h > environment/gemma.txt
plink2 --version > environment/plink2.txt
printf 'Environment ready\n'
