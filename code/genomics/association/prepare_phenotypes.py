"""Produce prespecified equal-sex strain summaries and explicit eligibility gates."""
from pathlib import Path
import pandas as pd,numpy as np,json
r=Path.cwd();out=r/'work/phenotypes';out.mkdir(parents=True,exist_ok=True)
m=pd.read_csv(r/'code/results/extensions/endpoints.tsv',sep='\t',dtype={'mouse':str});d=pd.read_csv(r/'code/results/reanalysis/diagnoses.tsv',sep='\t',dtype={'mouse':str})
m['lymphoma_direct']=m.mouse.isin(set(d.loc[d.MPATH=='MPATH_513','mouse'])).astype(int)
cov=pd.read_csv(r/'code/data/genomics/metadata/strain_coverage.tsv',sep='\t');eligible=set(cov.loc[cov.primary_eligible==1,'study_strain'])-{'CAST/EiJ'}
counts=['neoplastic_count','nonneoplastic_count'];diseases=['cardiac_mineralization','cardiac_fibrosis','extra_cardiac_mineralization','bone_fibro_osseous','lymphoma_direct','renal_amyloid'];rows=[];gates=[];cellrows=[]
for sensitivity in ['primary','common_year','exclude_conflicts','classical']:
 x=m[m.strain.isin(eligible)&m.cohort.isin(['12M','20M'])].copy()
 if sensitivity=='common_year':x=x[x.year==7]
 if sensitivity=='exclude_conflicts':x=x[~x.sex_anatomy_conflict]
 if sensitivity=='classical':x=x[~x.strain.isin(['CAST/EiJ','PWD/PhJ','WSB/EiJ'])]
 for endpoint in counts+diseases:
  z=x[x.sex=='F'] if endpoint=='bone_fibro_osseous' else x
  cells={}
  for (strain,cohort,sex),v in z.groupby(['strain','cohort','sex']):
   n=len(v);k=int(v[endpoint].sum()) if endpoint in diseases else None
   y=float(np.arcsin(np.sqrt((k+3/8)/(n+3/4)))) if k is not None else float(np.log1p(v[endpoint]).mean())
   variance=float(np.log1p(v[endpoint]).var(ddof=1)/n) if endpoint in counts and n>1 else 1/(4*n+2)
   c=dict(strain=strain,cohort=cohort,sex=sex,n=n,y=y,raw=float(v[endpoint].mean()),positive=int((v[endpoint]>0).sum()),sampling_variance=variance)
   cells[(strain,cohort,sex)]=c;cellrows.append(dict(sensitivity=sensitivity,endpoint=endpoint,**c))
  summaries={}
  for strain in sorted(z.strain.unique()):
   for cohort in ['12M','20M']:
    sexes=['F'] if endpoint=='bone_fibro_osseous' else ['F','M'];cc=[cells.get((strain,cohort,sx)) for sx in sexes];minimum=5 if len(sexes)==1 else 3
    if any(c is None or c['n']<minimum for c in cc):continue
    w=1/len(cc);summaries[(strain,cohort)]=dict(strain=strain,y=sum(c['y']*w for c in cc),raw=sum(c['raw']*w for c in cc),n=sum(c['n'] for c in cc),positive=sum(c['positive'] for c in cc),weight=sum(w*w/c['n'] for c in cc),sampling_variance=sum(w*w*c['sampling_variance'] for c in cc))
  for age in ['12M','20M']+(['difference'] if endpoint in counts else []):
   family=endpoint+'_'+age;rr=[]
   for strain in sorted(z.strain.unique()):
    if age!='difference':q=summaries.get((strain,age))
    else:
     a=summaries.get((strain,'12M'));b=summaries.get((strain,'20M'));q=None
     if a and b:q=dict(strain=strain,y=b['y']-a['y'],raw=b['raw']-a['raw'],n=a['n']+b['n'],positive=a['positive']+b['positive'],weight=a['weight']+b['weight'],sampling_variance=a['sampling_variance']+b['sampling_variance'])
    if q:rr.append(dict(sensitivity=sensitivity,endpoint=endpoint,age=age,phenotype=family,**q))
   n=len(rr);positive=sum(q['positive']>0 for q in rr);ok=n>=12 and (endpoint in counts or positive>=5)
   gates.append(dict(sensitivity=sensitivity,phenotype=family,n_strains=n,positive_strains=positive,eligible=ok,reason='eligible' if ok else 'insufficient_strains_or_positive_strains'))
   for q in rr:q['phenotype_eligible']=ok
   rows.extend(rr)
pd.DataFrame(rows).to_csv(out/'strain_phenotypes.tsv',sep='\t',index=False);pd.DataFrame(cellrows).to_csv(out/'phenotype_cells.tsv',sep='\t',index=False);g=pd.DataFrame(gates);g.to_csv(out/'phenotype_gates.tsv',sep='\t',index=False)
assert len(g[g.sensitivity=='primary'])==18
print(g[g.sensitivity=='primary'].to_string(index=False))
