from pathlib import Path
import pandas as pd,json,subprocess
p=Path(__file__).resolve().parents[1];o=p/'results/reanalysis/genetics';o.mkdir(exist_ok=True)
x=pd.read_csv(p/'data/sources/CGD-MDA1.csv',dtype=str);cols=[c for c in x if '::' in c];samples={f'S{i+1}':c.split('::')[0] for i,c in enumerate(cols)}
pd.DataFrame(samples.items(),columns=['id','strain']).to_csv(o/'samples.tsv',sep='\t',index=False)
seen=set();n=0
with (o/'markers.vcf').open('w') as f:
 f.write('##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'+'\t'.join(samples)+'\n')
 for _,row in x.iterrows():
  if row['chr'] not in {str(i) for i in range(1,20)}:continue
  a=sorted(set(row[cols].dropna())&set('ACGT'))
  if len(a)!=2:continue
  key=row['chr']+':'+row.bp38
  if key in seen:continue
  seen.add(key);gt=['0/0' if row[c]==a[0] else '1/1' if row[c]==a[1] else './.' for c in cols]
  f.write('\t'.join([row['chr'],row.bp38,key,*a,'.','PASS','.','GT',*gt])+'\n');n+=1
print(n,'biallelic autosomal markers',flush=True)
base=['plink2','--chr-set','19','--threads','2','--memory','2048']
commands=[base+['--vcf',str(o/'markers.vcf'),'--geno','0.05','--maf','0.05','--make-pgen','--out',str(o/'filtered')],base+['--pfile',str(o/'filtered'),'--indep-pairwise','1000kb','1','0.2','--bad-ld','--out',str(o/'pruned')],base+['--pfile',str(o/'filtered'),'--extract',str(o/'pruned.prune.in'),'--make-rel','cov','meanimpute','square','--bad-freqs','--out',str(o/'kinship')]]
for c in commands:
 print(' '.join(c),flush=True);subprocess.run(c,check=True)
(o/'commands.json').write_text(json.dumps(commands,indent=2))
