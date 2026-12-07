"""Describe exact and ontology-broad lymphoma endpoints; no lineage inference."""
from pathlib import Path
import pandas as pd,networkx as nx,json,hashlib
R=Path(__file__).resolve().parents[2];O=R/'code/results/genomics'
d=pd.read_csv(R/'code/results/reanalysis/diagnoses.tsv',sep='\t',dtype={'mouse':str});m=pd.read_csv(R/'code/results/reanalysis/mice.tsv',sep='\t',dtype={'mouse':str})
e=pd.read_csv(R/'code/data/hierarchy_mpath_term2term.txt',sep='\t',header=None);g=nx.DiGraph(zip(e[3],e[2]));assert nx.is_directed_acyclic_graph(g);terms={'MPATH_513'}|nx.ancestors(g,'MPATH_513');labels=pd.read_csv(R/'code/results/reanalysis/labels.tsv',sep='\t').set_index('term').label.to_dict()
for endpoint,mask in [('lymphoma_direct',d.MPATH=='MPATH_513'),('lymphoma_descendants',d.MPATH.isin(terms))]:m[endpoint]=m.mouse.isin(set(d.loc[mask,'mouse'])).astype(int)
m.to_csv(O/'lymphoma_mice.tsv',sep='\t',index=False)
rows=[]
for term in sorted(terms):rows.append(dict(term=term,label=labels.get(term),observed_mice=d.loc[d.MPATH==term,'mouse'].nunique(),rule='MPATH_513 or subclass via archived is_a only; not a new equivalence'))
pd.DataFrame(rows).to_csv(O/'lymphoma_term_mapping.tsv',sep='\t',index=False)
s=m.groupby(['strain','sex','cohort']).agg(n=('mouse','size'),direct=('lymphoma_direct','sum'),broad=('lymphoma_descendants','sum')).reset_index();s.to_csv(O/'lymphoma_by_strain.tsv',sep='\t',index=False)
obs=d[d.MPATH.isin(terms)].groupby(['Strain','MPATH','Diagnosis Name']).mouse.nunique().reset_index(name='mice');obs.to_csv(O/'lymphoma_diagnoses.tsv',sep='\t',index=False)
c=pd.read_csv(O/'sv-audit/Hmga1b_deletion_calls.tsv',sep='\t');c=c[(c.svtype=='DEL')&(c.svlen==-1641)];assert set(c.loc[c.interpretation=='reported_alt_call','sample'])=={'SJL','CAST','MOLF','SPRET'}
assert (c.loc[~c['sample'].isin(['SJL','CAST','MOLF','SPRET']),'GT']=='./.').all()
files=[R/'code/results/reanalysis/diagnoses.tsv',R/'code/results/reanalysis/mice.tsv',R/'code/data/hierarchy_mpath_term2term.txt',O/'sv-audit/Hmga1b_deletion_calls.tsv',Path(__file__)]
(O/'lymphoma_provenance.json').write_text(json.dumps(dict(inputs={str(p.relative_to(R)):hashlib.sha256(p.read_bytes()).hexdigest() for p in files},association_tests_run=0,reason='No reference calls; SJL-specific among classical strains; insufficient independent carriers in phenotype panel'),indent=2)+'\n')
print(s[s.strain.isin(['SJL/J','CAST/EiJ'])].to_string(index=False))
