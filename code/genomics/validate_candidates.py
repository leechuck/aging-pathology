"""Independent checks of manuscript claims, call semantics and endpoint aggregation."""
from pathlib import Path
import pandas as pd,gzip,json,subprocess,hashlib
R=Path(__file__).resolve().parents[2];O=R/'code/results/genomics';checks={}
def check(name,x):
 checks[name]=bool(x)
 if not x:raise AssertionError(name)
g=pd.read_csv(O/'Abcc6_genotypes.tsv',sep='\t');m=pd.read_csv(O/'candidate_mice.tsv',sep='\t',dtype={'mouse':str});d=pd.read_csv(R/'code/results/reanalysis/diagnoses.tsv',sep='\t',dtype={'mouse':str});mapping=pd.read_csv(R/'code/results/extensions/endpoint_mapping.tsv',sep='\t')
check('31_unique_strains',len(g)==31 and g.strain.nunique()==31)
check('24_confident_genotypes',g.eligible.sum()==24)
check('SM_J_low_FI_excluded',not g.loc[g.strain=='SM/J','eligible'].iloc[0])
check('four_carrier_strains',set(g.loc[g.carrier==1,'strain'])=={'129S1/SvImJ','C3H/HeJ','DBA/2J','KK/HlJ'})
fixed=m[m.cohort.isin(['12M','20M'])]
expected={'129S1/SvImJ':(58,0,22,3),'C3H/HeJ':(39,0,2,0),'DBA/2J':(36,26,8,26),'KK/HlJ':(41,29,39,27)}
for st,e in expected.items():
 x=fixed[fixed.strain==st];check('manuscript_'+st,tuple([len(x)]+[int(x[c].sum()) for c in ['cardiac_mineralization','extra_cardiac_mineralization','cardiac_fibrosis']])==e)
for endpoint in ['cardiac_mineralization','extra_cardiac_mineralization','cardiac_fibrosis']:
 terms=set(mapping.loc[mapping.endpoint==endpoint,'term']);affected=set(d.loc[d.PAMT.isin(terms),'mouse']);check('raw_diagnosis_'+endpoint,set(m.loc[m[endpoint]==1,'mouse'])==affected)
sv=pd.read_csv(O/'sv-audit/sv_call_semantics.tsv',sep='\t');check('published_SV_count',sv.variants.sum()==573191);check('no_reference_calls',sv.reference_calls.sum()==0)
with gzip.open(O/'sv-audit/S39.Large.Del.Hmga1b.vcf.gz','rt') as f:
 for l in f:
  if l.startswith('#CHROM'):samples=l.rstrip().split('\t')[9:]
  elif not l.startswith('#'):
   v=l.rstrip().split('\t');info=dict(x.split('=',1) for x in v[7].split(';') if '=' in x)
   if info.get('SVLEN')=='-1641':raw_carriers={s for s,t in zip(samples,v[9:]) if t.split(':')[0] in ['1/1','1|1']}
check('SV_carriers_from_VCF',raw_carriers=={'SJL','CAST','MOLF','SPRET'})
l=pd.read_csv(O/'lymphoma_mice.tsv',sep='\t',dtype={'mouse':str});check('direct_lymphoma_from_raw',set(l.loc[l.lymphoma_direct==1,'mouse'])==set(d.loc[d.MPATH=='MPATH_513','mouse']))
x=l[(l.strain=='SJL/J')&(l.sex=='F')&(l.cohort=='12M')];check('SJL_12M_female_counts',len(x)==20 and x.lymphoma_direct.sum()==12 and x.lymphoma_descendants.sum()==15)
check('no_candidate_tests_run',json.loads((O/'candidate_provenance.json').read_text())['association_tests_run']==0)
(O/'candidate_validation.json').write_text(json.dumps(dict(checks=checks,passed=len(checks),failed=0),indent=2)+'\n')
print(f'{len(checks)} candidate checks passed; no genetic association test claimed.')
