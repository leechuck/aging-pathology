"""Audit source OWL pattern and named-graph entailments without treating part_of as is_a."""
from pathlib import Path
import json
import rdflib as r
from rdflib.namespace import RDF,RDFS,OWL
import pandas as pd
import networkx as nx
P=Path(__file__).resolve().parents[2];O=P/'code/results/reanalysis';g=r.Graph().parse(P/'review/upstream/PAMT.owl')
pam=r.Namespace('http://phenomebrowser.net/pam/');obo=r.Namespace('http://purl.obolibrary.org/obo/')
def local(u):return 'owl:'+str(u).split('#')[-1] if str(u).startswith(str(OWL)) else str(u).rsplit('/',1)[-1]
# Inspect restrictions as RDF lists, retaining the exact property semantics.
def expr(node):
 if isinstance(node,r.URIRef):return local(node)
 if (node,RDF.type,OWL.Restriction) in g:return {'property':str(g.value(node,OWL.onProperty)),'some':expr(g.value(node,OWL.someValuesFrom))}
 ls=g.value(node,OWL.intersectionOf)
 if ls:return {'and':[expr(v) for v in r.collection.Collection(g,ls)]}
 return {'unknown':str(node)}
patterns=[]
for c,_,e in g.triples((None,OWL.equivalentClass,None)):
 if str(c).startswith(str(pam)+'PAM_'):patterns.append({'class':local(c),'expression':expr(e)})
(O/'owl_patterns.json').write_text(json.dumps(patterns,indent=2))
(O/'owl_global_axioms.json').write_text(json.dumps([expr(e) for e in g.objects(OWL.Thing,OWL.equivalentClass)],indent=2))
inf=pd.read_csv(O/'owl_inferred.tsv',sep='\t');G=nx.DiGraph()
for a,b in inf.itertuples(index=False,name=None):G.add_edge(local(a),local(b))
dep=pd.read_csv(P/'code/data/hierarchy_pamt_term2term.txt',sep='\t',header=None);checks=[]
for _,row in dep.iterrows():
 child,parent=row[3],row[2];status='entailed' if G.has_edge(child,parent) else ('class_absent' if child not in G or parent not in G else 'not_entailed')
 checks.append(dict(child=child,parent=parent,status=status))
pd.DataFrame(checks).to_csv(O/'owl_edge_entailment.tsv',sep='\t',index=False)
x=pd.read_csv(O/'diagnoses.tsv',sep='\t');x=x[x.exclusion=='included'];m=pd.read_csv(O/'mice.tsv',sep='\t');terms=sorted(set(x.PAMT)|{v for v in G if v.startswith(('PAM_','MPATH_'))})
pos={v:i for i,v in enumerate(terms)};import numpy as np
mat=np.zeros((len(m),len(terms)),dtype=np.uint8);mi={v:i for i,v in enumerate(m.mouse)}
for mouse,term in x[['mouse','PAMT']].itertuples(index=False,name=None):
 # Missing source classes remain direct annotations, and are inventoried explicitly.
 for a in {term}|(set(G.successors(term)) if term in G else set()):
  if a in pos:mat[mi[mouse],pos[a]]=1
out=pd.DataFrame(mat,index=m.mouse,columns=terms);out.index.name='mouse';out.to_csv(O/'presence_PAMT_historical.tsv',sep='\t')
direct=pd.read_csv(O/'presence_PAMT_direct.tsv',sep='\t',index_col=0)
report={'source_patterns':len(patterns),'edge_status':pd.DataFrame(checks).status.value_counts().to_dict(),'observed_classes_missing_from_source':sorted(set(x.PAMT)-set(G)), 'part_of_properties':[str(p) for p in g.subjects(RDF.type,OWL.TransitiveProperty)],'note':'Historical-source closure is a version sensitivity. It is not asserted to reconstruct PAMTv2.'}
(O/'semantics.json').write_text(json.dumps(report,indent=2))
print(json.dumps(report,indent=2))
