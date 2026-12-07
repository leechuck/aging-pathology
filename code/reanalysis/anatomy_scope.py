from pathlib import Path
import rdflib as r,pandas as pd,networkx as nx
from rdflib.namespace import RDFS,OWL
p=Path(__file__).resolve().parents[2];o=p/'code/results/reanalysis';g=r.Graph().parse(p/'review/upstream/PAMT.owl');G=nx.DiGraph()
def ma(v):return isinstance(v,r.URIRef) and str(v).startswith('http://purl.obolibrary.org/obo/MA_')
def local(v):return str(v).split('/')[-1]
for a,b in g.subject_objects(RDFS.subClassOf):
 if not ma(a):continue
 if ma(b):G.add_edge(local(a),local(b))
 else:
  prop=g.value(b,OWL.onProperty);target=g.value(b,OWL.someValuesFrom)
  if prop and str(prop).endswith('#part_of') and ma(target):G.add_edge(local(a),local(target))
fam=pd.read_csv(o/'test_family.tsv',sep='\t');out=[]
dx=pd.read_csv(o/'diagnoses.tsv',sep='\t');allterms=sorted(set(fam.term)|set(dx.PAMT.dropna()))
for t in allterms:
 scope='both';site=''
 if t.startswith('PAM_'):
  site='MA_'+t.split('_')[1].split('x')[0];anc=nx.descendants(G,site)|{site} if site in G else {site}
  female='MA_0000381' in anc;male='MA_0000396' in anc
  assert not(female and male)
  if female:scope='F'
  if male:scope='M'
 out.append(dict(term=t,anatomical_site=site,sex_scope=scope))
allmap=pd.DataFrame(out);allmap.to_csv(o/'anatomical_scope_all.tsv',sep='\t',index=False);allmap[allmap.term.isin(fam.term)].to_csv(o/'anatomical_scope.tsv',sep='\t',index=False)
a=dx.merge(allmap,left_on='PAMT',right_on='term');a=a[(a.sex_scope!='both')&(a.Sex!=a.sex_scope)];a.to_csv(o/'anatomy_sex_conflicts.tsv',sep='\t',index=False);print(len(a),'conflicting rows in',a.mouse.nunique(),'mice')
