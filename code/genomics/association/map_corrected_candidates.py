"""Map analytical genotype-pattern candidates to source variants and strain groups.

Identical partitions can span distant loci; this file assigns no causal gene,
independent-locus count or discovery status.
"""
from pathlib import Path
import csv,gzip,json
import pandas as pd
root=Path('work/association/corrected');selected=pd.read_csv(root/'summary/analytical_candidates_pending_calibration.tsv',sep='\t')
if (root/'summary/calibrated_candidates.tsv').exists():
 selected=pd.concat([selected,pd.read_csv(root/'summary/calibrated_candidates.tsv',sep='\t')],ignore_index=True).drop_duplicates(['chrom','phenotype','rs'])
out=Path('work/candidates-corrected');out.mkdir(exist_ok=True)
groups=[];summaries=[]
for (chrom,family),candidates in selected.groupby(['chrom','phenotype']):
 folder=root/f'chr{chrom}'/family
 mapping=pd.read_csv(folder/'pattern_mapping.tsv',sep='\t');mapping=mapping[mapping.tested_pattern.isin(candidates.rs)]
 lookup=mapping.set_index('full_pattern').to_dict('index')
 tab=pd.read_csv(folder/'phenotype_order.tsv',sep='\t')
 with gzip.open(folder/'genotypes.txt.gz','rt') as f:
  for line in f:
   sid,a,b,*g=line.rstrip().split(',')
   if sid not in set(candidates.rs):continue
   assert len(g)==len(tab)
   for row,dosage in zip(tab.to_dict('records'),g):groups.append(dict(chrom=chrom,pattern=sid,partition_dosage=int(dosage),**row))
 rows=[]
 with gzip.open(root/f'chr{chrom}'/'loci.tsv.gz','rt') as f:
  for row in csv.DictReader(f,delimiter='\t'):
   if row['full_pattern'] not in lookup:continue
   m=lookup[row['full_pattern']];sid=m['tested_pattern'];beta=float(candidates.set_index('rs').loc[sid,'beta'])
   row.update(phenotype=family,pattern=sid,alt_beta=beta*int(row['orientation'])*int(m['orientation']))
   rows.append(row)
 assert rows
 data=pd.DataFrame(rows);data.to_csv(out/f'chr{chrom}_{family}_variants.tsv.gz',sep='\t',index=False)
 for sid,g in data.groupby('pattern'):
  positions=g.pos.astype(int);summaries.append(dict(chrom=chrom,phenotype=family,pattern=sid,n_variants=len(g),first_position=int(positions.min()),last_position=int(positions.max())))
pd.DataFrame(groups) .reindex(columns=list(groups[0]) if groups else ['chrom','pattern','partition_dosage','strain','phenotype']).to_csv(out/'strain_groups.tsv',sep='\t',index=False)
pd.DataFrame(summaries,columns=['chrom','phenotype','pattern','n_variants','first_position','last_position']).to_csv(out/'variant_mapping_summary.tsv',sep='\t',index=False)
print(json.dumps(summaries,default=int),flush=True)
