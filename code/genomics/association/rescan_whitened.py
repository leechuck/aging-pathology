"""Refit every saved phenotype/partition with independently validated whitening.

The old -widv outputs remain in primary/ as invalidated audit material. Corrected
outputs are isolated; old simulations cannot be mistaken for corrected results.
"""
from pathlib import Path
import argparse,gzip,json,shutil
import numpy as np,pandas as pd
from weighted_gemma import prepare,run
p=argparse.ArgumentParser();p.add_argument('--chrom',type=int,required=True);a=p.parse_args()
assert json.loads(Path('work/whitening-fixture/validation.json').read_text())['passed']
source=Path(f'work/association/primary/chr{a.chrom}');out=Path(f'work/association/corrected/chr{a.chrom}');out.mkdir(parents=True,exist_ok=True)
counts=pd.read_csv(source/'test_counts.tsv',sep='\t')
for name in ['loci.tsv.gz','full_patterns.tsv','sample_order.tsv']:
 shutil.copy2(source/name,out/name)
for t in counts.itertuples():
 src=source/t.phenotype;dst=out/t.phenotype;dst.mkdir(exist_ok=True)
 for name in ['genotypes.txt.gz','phenotype.txt','weights.txt','kinship.txt','phenotype_order.tsv','pattern_mapping.tsv']:
  shutil.copy2(src/name,dst/name)
 genotypes={}
 with gzip.open(src/'genotypes.txt.gz','rt') as f:
  for line in f:
   sid,allele1,allele0,*g=line.rstrip().split(',');genotypes[sid]=np.asarray(g,dtype=float)
 prepare(dst,np.loadtxt(src/'phenotype.txt'),np.loadtxt(src/'kinship.txt'),np.loadtxt(src/'weights.txt'),genotypes)
 run(dst,regions=100)
 result=pd.read_csv(dst/'scan.assoc.txt',sep='\t')
 assert len(result)==t.n_partitions and set(result.rs)==set(genotypes)
 if not np.isfinite(result.p_lrt).all():
  shutil.copy2(dst/'scan.assoc.txt',dst/'scan.region100.failed.tsv');run(dst,regions=1000)
  result=pd.read_csv(dst/'scan.assoc.txt',sep='\t')
 assert np.isfinite(result.p_lrt).all() and result.p_lrt.between(0,1).all()
 print(f'{a.chrom} {t.phenotype}: {len(result)} corrected tests',flush=True)
counts.to_csv(out/'test_counts.tsv',sep='\t',index=False)
