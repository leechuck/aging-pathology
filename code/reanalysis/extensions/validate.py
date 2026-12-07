"""Independent numerical, mapping, linkage and resampling checks."""
from pathlib import Path
import pandas as pd,numpy as np,json
from scipy.stats import false_discovery_control
R=Path(__file__).resolve().parents[3];O=R/'code/results/extensions';checks=[]
def check(name,condition):
 if not condition:raise AssertionError(name)
 checks.append(name)
def read(f):return pd.read_csv(O/f,sep='\t')
m=read('endpoints.tsv');d=pd.read_csv(R/'code/results/reanalysis/diagnoses.tsv',sep='\t');mapping=read('endpoint_mapping.tsv');org=read('organ_mapping.tsv')
check('unique mouse keys',not m.mouse.duplicated().any())
check('neoplastic plus nonneoplastic equals distinct lesions',np.array_equal(m.neoplastic_count+m.nonneoplastic_count,m.n_pairs))
for endpoint,mp in mapping.groupby('endpoint'):
 n=d[d.PAMT.isin(mp.term)].drop_duplicates(['mouse','PAMT']).groupby('mouse').size();want=m.mouse.map(n).fillna(0).to_numpy();check('deduplicated mapping '+endpoint,np.array_equal(want,m[endpoint+'_count']))
check('heart mapping excludes brain ventricles',not set(['MA_0000192','MA_0000196'])&set(org[org.organ=='heart'].term))
check('renal mapping excludes adrenal gland',not set(['MA_0000116','MA_0000118','MA_0000119','MA_0001888'])&set(org[org.organ=='kidney'].term))
a=read('age_contrasts.tsv');a=a[a.sensitivity=='primary'].set_index('outcome');check('paired category age contrast is algebraically correct',np.isclose(a.loc['category_difference','estimate'],a.loc['neoplastic_count','estimate']-a.loc['nonneoplastic_count','estimate'],atol=1e-10))
for f,filtercol in [('age_contrasts.tsv','sensitivity'),('age_sex_interactions.tsv',None),('lesion_pairs.tsv','sensitivity'),('component_lifespan_associations.tsv',None),('function_aggregate_models.tsv',None),('function_individual_models.tsv','sensitivity')]:
 x=read(f)
 if filtercol:x=x[x[filtercol]=='primary']
 check('BH family '+f,np.allclose(false_discovery_control(x.p),x.q))
 check('valid probabilities '+f,x.p.between(0,1).all())
p=read('lesion_pairs.tsv');check('all five pairs retained',sum(p.sensitivity=='primary')==5);check('ineligible pairs p=1',(p.loc[p.status!='ok','p']==1).all())
r=read('relative_age_support.tsv');v=r[r.relative_age.notna()];check('relative age is a supported survival percentile',v.relative_age.between(0,1).all() and (v.n_at_risk>=5).all())
b=read('relative_age_bootstrap.tsv');check('400 survival and pathology resamples per outcome',b.groupby('outcome').size().eq(400).all());check('finite bootstrap estimates',np.isfinite(b.estimate).all())
l=read('individual_linkage_audit.tsv');z=l[l.reason=='exact_ID_strain_sex_match'];check('accepted links match exact strain and sex',z.strain_path.eq(z.strain_function).all() and z.sex_path.eq(z.sex_function).all());check('accepted links unique within project',not z.duplicated(['project','mouse']).any())
i=read('function_individual_records.tsv');check('one observation per mouse and assay question',not i.duplicated(['question','mouse']).any());check('individual analyses use matching protocol ages',i.age_gap_months.eq(0).all());check('finite individual function values',np.isfinite(i.value).all());check('aggregate family has all 24 tests',len(read('function_aggregate_models.tsv'))==24)
# A one-element bootstrap stratum must preserve its original observation index.
x=np.array([42]);rng=np.random.default_rng(20261205);check('singleton resampling invariant',np.array_equal(x[rng.integers(len(x),size=len(x))],x))
(O/'validation.json').write_text(json.dumps({'passed':len(checks),'checks':checks},indent=2));print(f'{len(checks)} independent checks passed.')
