"""Prepare audited Abcc6 candidate genotypes and descriptive pathology endpoints."""
from pathlib import Path
import csv,gzip,json,hashlib,math,sys
import pandas as pd
R=Path(__file__).resolve().parents[2];I=R/'code/data/genomics';O=R/'code/results/genomics';O.mkdir(exist_ok=True)
lookup=json.loads((I/'metadata/rs32756904.json').read_text());maps=[x for x in lookup['mappings'] if x['assembly_name']=='GRCm39' and x['seq_region_name']=='7'];assert len(maps)==1
pos=maps[0]['start'];assert maps[0]['allele_string']=='G/A' and maps[0]['strand']==1
found=[]
with gzip.open(I/'Abcc6.snps.vcf.gz','rt') as f:
 for line in f:
  if line.startswith('#CHROM'):samples=line.rstrip().split('\t')[9:]
  elif not line.startswith('#'):
   v=line.rstrip().split('\t')
   if v[0]=='7' and int(v[1])==pos:found.append(v)
assert len(found)==1;v=found[0];assert v[3:5]==['G','A'];assert v[6]=='PASS'
fmt=v[8].split(':');calls={s:dict(zip(fmt,t.split(':'))) for s,t in zip(samples,v[9:])};rows=[]
coverage=pd.read_csv(I/'metadata/strain_coverage.tsv',sep='\t').fillna('')
for _,r in coverage.iterrows():
 c=calls.get(r.vcf_sample,{});gt=c.get('GT','./.');fi=c.get('FI','.')
 ok=bool(r.primary_eligible) and fi=='1' and gt in ['0/0','1/1','0|0','1|1']
 reason='eligible' if ok else ('strain_match_not_eligible' if not r.primary_eligible else 'low_confidence_or_nonhomozygous')
 rows.append(dict(strain=r.study_strain,sample=r.vcf_sample,chrom='7',position=pos,variant='rs32756904',REF='G',ALT='A',GT=gt,FI=fi,DP=c.get('DP','.'),GQ=c.get('GQ','.'),eligible=ok,carrier=int(gt in ['1/1','1|1']) if ok else None,exclusion=reason))
g=pd.DataFrame(rows);g.to_csv(O/'Abcc6_genotypes.tsv',sep='\t',index=False)
m=pd.read_csv(R/'code/results/extensions/endpoints.tsv',sep='\t',dtype={'mouse':str});d=m.merge(g[['strain','eligible','carrier','exclusion']],on='strain',validate='many_to_one');d.to_csv(O/'candidate_mice.tsv',sep='\t',index=False)
endpoints=['cardiac_mineralization','extra_cardiac_mineralization','cardiac_fibrosis'];summary=[]
def wilson(k,n):
 z=1.959963984540054;p=k/n;a=1+z*z/n;c=(p+z*z/(2*n))/a;h=z*math.sqrt(p*(1-p)/n+z*z/(4*n*n))/a;return c-h,c+h
for (strain,sex,cohort),x in d.groupby(['strain','sex','cohort']):
 for endpoint in endpoints:
  k=int(x[endpoint].sum());n=len(x);lo,hi=wilson(k,n);summary.append(dict(strain=strain,sex=sex,cohort=cohort,endpoint=endpoint,n=n,positive=k,recorded_fraction=k/n,low=lo,high=hi,genotype_eligible=bool(x.eligible.iloc[0]),carrier=x.carrier.iloc[0]))
s=pd.DataFrame(summary);s.to_csv(O/'Abcc6_pathology_by_strain.tsv',sep='\t',index=False)
fixed=d[d.cohort.isin(['12M','20M']) & d.eligible];ncarrier=fixed.loc[fixed.carrier==1,'strain'].nunique();nnon=fixed.loc[fixed.carrier==0,'strain'].nunique()
gates=[dict(candidate='Abcc6_rs32756904',endpoint=e,carrier_strains=ncarrier,noncarrier_strains=nnon,eligible=ncarrier>=5 and nnon>=5,status='ready_for_model_design' if ncarrier>=5 and nnon>=5 else 'descriptive_only_insufficient_independent_carrier_strains') for e in endpoints]
pd.DataFrame(gates).to_csv(O/'candidate_model_gates.tsv',sep='\t',index=False)
paths=[I/'Abcc6.snps.vcf.gz',I/'metadata/rs32756904.json',I/'metadata/strain_coverage.tsv',R/'code/results/extensions/endpoints.tsv',Path(__file__),R/'code/genomics/PROTOCOL.md']
(O/'candidate_provenance.json').write_text(json.dumps(dict(inputs={str(p.relative_to(R)):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths},python=sys.version,assembly='GRCm39',risk_allele_forward_strand='A',minimum_strains_each_genotype=5,association_tests_run=0),indent=2)+'\n')
assert g.eligible.sum()==24
assert set(g.loc[g.carrier==1,'strain'])=={'129S1/SvImJ','C3H/HeJ','DBA/2J','KK/HlJ'}
assert len(d)==len(m) and not d.mouse.duplicated().any()
assert ((s.positive>=0)&(s.positive<=s.n)).all()
print('Usable genotypes',g.eligible.sum(),'; fixed-age carrier/noncarrier strains',ncarrier,nnon,'; no association tests run')
