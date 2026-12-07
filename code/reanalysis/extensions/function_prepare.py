"""Frozen assay family, exact ID audit, and explicit age matching."""
from pathlib import Path
import pandas as pd,numpy as np,json,re
R=Path(__file__).resolve().parents[3];S=R/'code/data/sources/extensions';O=R/'code/results/extensions'
m=pd.read_csv(O/'endpoints.tsv',sep='\t',dtype={'mouse':str,'chip':str});m.sex=m.sex.str.upper()
family=[('Xing1','PR','cardiac_fibrosis','both','identity'),('Xing1','QRS','cardiac_fibrosis','both','identity'),('Xing1','QT','cardiac_fibrosis','both','identity'),('Ackert1','BMD','bone_fibro_osseous','F','identity'),('Ackert1','pctfat','nonneoplastic_count','both','identity'),('Ackert1','LTM','muscle_nonneoplastic','both','identity'),('Korstanje1','ACR','renal_nonneoplastic','both','log1p'),('Korstanje1','ACR','renal_amyloid','both','log1p'),('Seburn2','grip_strength','muscle_nonneoplastic','both','identity'),('Yuan1','IGF1','neoplastic_count','both','identity'),('Yuan1','IGF1','bone_fibro_osseous','F','identity'),('Yuan3','BUN','renal_nonneoplastic','both','identity')]
family=pd.DataFrame(family,columns=['project','assay','endpoint','sex_scope','transform']);family['question']=['F%02d'%i for i in range(1,len(family)+1)];family.to_csv(O/'function_family.tsv',sep='\t',index=False)
raw={};meta={};audit=[];links=[]
for project in family.project.unique():
 d=pd.read_csv(S/(project+'.csv'),dtype={'animal_id':str});d.sex=d.sex.str.upper();raw[project]=d;meta[project]={x['varname']:x for x in json.load(open(S/(project+'_measures.json')))['measures_info']}
 assert not d.animal_id.duplicated().any()
 j=m.merge(d[['animal_id','strain','sex']],left_on='chip',right_on='animal_id',suffixes=('_path','_function'))
 j['reason']=np.select([j.chip.isin(m.loc[m.chip.duplicated(False),'chip']),~j.strain_path.eq(j.strain_function),~j.sex_path.eq(j.sex_function)],['nonunique_pathology_ID','strain_conflict','sex_conflict'],default='exact_ID_strain_sex_match')
 j['project']=project;links.append(j[['project','mouse','chip','strain_path','strain_function','sex_path','sex_function','cohort','reason']])
 audit.append(dict(project=project,source_mice=len(d),id_matches=len(j),accepted_exact_matches=sum(j.reason=='exact_ID_strain_sex_match'),conflicts=sum(j.reason!='exact_ID_strain_sex_match'),linkage_status='provisional exact record linkage; individual assay dates unavailable'))
link=pd.concat(links);link.to_csv(O/'individual_linkage_audit.tsv',sep='\t',index=False);pd.DataFrame(audit).to_csv(O/'linkage_summary.tsv',sep='\t',index=False)
individual=[];aggregate=[];function_values=[];eligibility=[]
for q in family.itertuples():
 d=raw[q.project];accepted=link[(link.project==q.project)&(link.reason=='exact_ID_strain_sex_match')]
 for cohort,month in [('12M',12),('20M',20)]:
  # The nearest earlier protocol age is explicit; never relabel 18 months as 20.
  testmonth=month if f'{q.assay}_M{month:02}' in d else 18
  var=f'{q.assay}_M{testmonth:02}';assert var in meta[q.project]
  inf=meta[q.project][var];v=d[['strain','sex','animal_id',var]].rename(columns={var:'raw_value'}).dropna(subset=['raw_value']);v['value']=np.log1p(v.raw_value) if q.transform=='log1p' else v.raw_value
  if q.sex_scope!='both':v=v[v.sex==q.sex_scope]
  pp=m[m.cohort==cohort].copy()
  if q.sex_scope!='both':pp=pp[pp.sex==q.sex_scope]
  c=dict(question=q.question,project=q.project,assay=var,endpoint=q.endpoint,cohort=cohort,assay_month=testmonth,age_gap_months=month-testmonth,units=inf['units'],transform=q.transform)
  fv=v.assign(**c);function_values.append(fv)
  a=v.groupby(['strain','sex']).value.agg(['mean','std','count']).reset_index().rename(columns={'mean':'function_mean','std':'function_sd','count':'n_function'})
  b=pp.groupby(['strain','sex'])[q.endpoint].agg(['mean','std','count']).reset_index().rename(columns={'mean':'pathology_mean','std':'pathology_sd','count':'n_pathology'})
  z=a.merge(b,on=['strain','sex']);z=z[(z.n_function>=3)&(z.n_pathology>=3)].assign(**c);aggregate.append(z)
  # Exact-age fixed cohorts only; later/earlier assays not represented as contemporaneous.
  j=pp[pp.mouse.isin(accepted.mouse)].merge(v,left_on=['chip','strain','sex'],right_on=['animal_id','strain','sex'],validate='one_to_one');j['pathology']=j[q.endpoint];j=j.assign(**c)
  if testmonth==month:individual.append(j[['mouse','strain','sex','year','age_days','age20','sex_anatomy_conflict','pathology','value','raw_value']+list(c)])
  eligibility.append(dict(**c,aggregate_cells=len(z),aggregate_strains=z.strain.nunique(),exact_individual_matches=len(j),individual_same_protocol_age=testmonth==month))
pd.concat(aggregate).to_csv(O/'function_aggregate_cells.tsv',sep='\t',index=False);pd.concat(individual).to_csv(O/'function_individual_records.tsv',sep='\t',index=False);pd.concat(function_values).to_csv(O/'function_source_values.tsv',sep='\t',index=False);pd.DataFrame(eligibility).to_csv(O/'function_coverage.tsv',sep='\t',index=False)
print('Prepared 12 assay–pathology questions at two ages; linkage and conflicts exported.')
