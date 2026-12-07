"""Freeze mouse-level inputs; preserve missing grades and annotation provenance."""
from pathlib import Path
from collections import defaultdict
import json, hashlib, re
import pandas as pd
import numpy as np
import networkx as nx
R=Path(__file__).resolve().parents[2];D=R/'code/data';O=R/'code/results/reanalysis';O.mkdir(exist_ok=True)
x=pd.read_csv(D/'cleaned_with_pamt.tsv',sep='\t',dtype=str).rename(columns=lambda c:c.strip())
for c in x:x[c]=x[c].str.strip()
x['mouse']=x.NECROP_YR+'_'+x['Case number'];x['MA']=x['Organ MA code'].str.replace(':','_',regex=False);x['MPATH']=x['Diagnoses MPATH code'].str.replace(':','_',regex=False);x['PAMT']=x.PAMT_IRI.str.extract(r'(PAM_\d+x\d+)$',expand=False);x['score']=pd.to_numeric(x.Score,errors='coerce')
assert x.score.dropna().isin(range(5)).all()
for c in ['Strain','Sex','Code','AgeInDays','NECROP_YR']:assert x.groupby('mouse')[c].nunique().max()==1
m=x.drop_duplicates('mouse').set_index('mouse')[['Strain','Sex','Code','AgeInDays','NECROP_YR','Submission date','Date Born','Other ID']].rename(columns={'Strain':'strain','Sex':'sex','Code':'cohort','AgeInDays':'age_days','NECROP_YR':'year','Other ID':'chip'})
m['age_days']=pd.to_numeric(m.age_days);m['date']=pd.to_datetime(m['Submission date'],format='mixed',errors='coerce');m['born']=pd.to_datetime(m['Date Born'],format='mixed',errors='coerce');m['year_matches_date']=m.date.dt.year-2000==pd.to_numeric(m.year);m['age_date_difference']=(m.date-m.born).dt.days-m.age_days
m['age20']=(m.cohort=='20M').astype(int);m['age12']=(m.cohort=='12M').astype(int)
x['exclusion']=np.select([x.PAMT.isna(),x.MPATH.eq('MPATH_458'),x.MPATH.eq('MPATH_483')],['blank_diagnosis','explicit_normal','obsolete_vague_pathology'],default='included')
x[x.exclusion!='included'].to_csv(O/'annotation_exclusions.tsv',sep='\t',index=False)
x[x.duplicated(['mouse','PAMT'],keep=False)].to_csv(O/'repeated_diagnoses.tsv',sep='\t',index=False)
gs={};cl={};labels={};maps={}
for onto in ['MA','MPATH','PAMT']:
 g=nx.DiGraph();lab={}
 for line in (D/f'hierarchy_{onto.lower()}_term2term.txt').read_text().splitlines():
  f=line.split('\t');assert f[1]=='is-a';g.add_edge(f[3],f[2])
 for line in (D/f'hierarchy_{onto.lower()}_term.txt').read_text().splitlines():
  f=line.split('\t');lab[f[0]]=f[1]
 assert nx.is_directed_acyclic_graph(g)
 gs[onto]=g;cl[onto]={t:nx.descendants(g,t)-{'owl:Thing'} for t in g};labels.update(lab)
# Exact composite identifiers must encode their supplied component identifiers.
valid=x[x.PAMT.notna()];expected='PAM_'+valid.MA.str.removeprefix('MA_')+'x'+valid.MPATH.str.removeprefix('MPATH_');assert expected.eq(valid.PAMT).all()
y=x[x.exclusion=='included'].copy()
for c in ['MA','MPATH','PAMT']:assert set(y[c])<=set(gs[c])
for c,l in [('MA','Organ Name'),('MPATH','Diagnosis Name'),('PAMT','PAMT_Label')]:labels.update(y.groupby(c)[l].first().dropna().to_dict())
# Empty profiles are retained explicitly; exclude them only in declared sensitivity analyses.
m['has_diagnosis']=m.index.isin(y.mouse);m['n_rows']=y.groupby('mouse').size().reindex(m.index,fill_value=0);m['n_unscored']=y.score.isna().groupby(y.mouse).sum().reindex(m.index,fill_value=0)
m['n_pairs']=y.groupby('mouse').PAMT.nunique().reindex(m.index,fill_value=0);m['n_recorded_sites']=y.groupby('mouse').MA.nunique().reindex(m.index,fill_value=0)
y['neoplastic']=[t=='MPATH_218' or 'MPATH_218' in cl['MPATH'][t] for t in y.MPATH]
# Legacy /72 scale retained, explicit lower/upper bounds instead of interpreting NA as zero.
y['contrib_observed']=np.where(y.score.notna(),np.where(y.neoplastic|y.score.ge(3),y.score/72,0),np.nan)
y['contrib_lower']=y.contrib_observed.fillna(0);y['contrib_upper']=y.contrib_observed.fillna(4/72)
for c in ['contrib_observed','contrib_lower','contrib_upper']:
 m[c]=y.groupby('mouse')[c].sum(min_count=1).reindex(m.index)
m.loc[~m.has_diagnosis,['contrib_observed','contrib_lower','contrib_upper']]=0
m['complete_scores']=m.n_unscored.eq(0)
# Deduplicated alternative uses max per exact lesion-site; an unscored duplicate remains explicit.
a=y.groupby(['mouse','PAMT']).agg(score=('score','max'),neoplastic=('neoplastic','max'),any_unscored=('score',lambda a:a.isna().any())).reset_index()
a['burden']=np.where(a.score.notna(),np.where(a.neoplastic|a.score.ge(3),a.score/72,0),np.nan)
m['distinct_pair_observed']=a.groupby('mouse').burden.sum(min_count=1).reindex(m.index,fill_value=0)
for onto in ['MA','MPATH','PAMT']:
 direct=defaultdict(set);prop=defaultdict(set)
 for mid,t in zip(y.mouse,y[onto]):direct[mid].add(t);prop[mid]|={t}|cl[onto][t]
 maps[onto]=prop;maps[onto+'_direct']=direct
for key,mm in maps.items():
 terms=sorted(set().union(*mm.values()));z=pd.DataFrame(0,index=m.index,columns=terms,dtype=np.uint8)
 for mid,ts in mm.items():z.loc[mid,list(ts)]=1
 z.index.name='mouse';z.to_csv(O/f'presence_{key}.tsv',sep='\t')
 if key=='PAMT':
  cs=m.cohort.isin(['12M','20M']);prev=z.loc[cs].mean();eligible=prev[(prev>=.05)&(prev<=.95)].index.tolist()
  eligible=[t for t in eligible if t not in ['MPATH_0','PAM_0000001x0','MA_0000001']]
  # Maximum scored grade for an ancestor is a declared derived summary, not a severity assertion.
  sc=pd.DataFrame(np.nan,index=m.index,columns=eligible)
  for mid,t,s in zip(y.mouse,y.PAMT,y.score):
   if pd.isna(s):continue
   for term in ({t}|cl['PAMT'][t])&set(eligible):
    old=sc.at[mid,term];sc.at[mid,term]=s if pd.isna(old) else max(old,s)
  sc.index.name='mouse';sc.to_csv(O/'severity.tsv',sep='\t')
  pd.DataFrame({'term':eligible,'label':[labels[t] for t in eligible],'prevalence':prev[eligible].values,'is_composite':[t.startswith('PAM_') for t in eligible]}).to_csv(O/'test_family.tsv',sep='\t',index=False)
pd.DataFrame(sorted(labels.items()),columns=['term','label']).to_csv(O/'labels.tsv',sep='\t',index=False)
m.to_csv(O/'mice.tsv',sep='\t');y.to_csv(O/'diagnoses.tsv',sep='\t',index=False)
m.groupby(['cohort','year']).agg(mice=('strain','size'),rows=('n_rows','sum'),unscored=('n_unscored','sum'),age_min=('age_days','min'),age_max=('age_days','max')).to_csv(O/'cohort_quality.tsv',sep='\t')
summary={'mice':len(m),'diagnosis_rows_included':len(y),'exclusion_rows':x.exclusion.value_counts().to_dict(),'test_classes':len(eligible),'year_date_disagreements':int((~m.year_matches_date).sum()),'age_date_disagreement_gt1day':int(m.age_date_difference.abs().gt(1).sum()),'empty_profiles':int((~m.has_diagnosis).sum()),'input_sha256':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in D.iterdir() if p.is_file()}}
(O/'preparation.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2))
