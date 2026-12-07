"""Deterministic, explicit ontology-defined endpoints; no missing tissue imputation."""
from pathlib import Path
import pandas as pd,numpy as np,networkx as nx,json,hashlib
R=Path(__file__).resolve().parents[3];I=R/'code/results/reanalysis';O=R/'code/results/extensions';O.mkdir(exist_ok=True)
m=pd.read_csv(I/'mice.tsv',sep='\t',dtype={'mouse':str,'chip':str});d=pd.read_csv(I/'diagnoses.tsv',sep='\t',dtype={'mouse':str});labs=pd.read_csv(I/'labels.tsv',sep='\t').set_index('term').label.to_dict()
graphs={}
for name in ['ma','mpath']:
 e=pd.read_csv(R/f'code/data/hierarchy_{name}_term2term.txt',sep='\t',header=None);g=nx.DiGraph(zip(e[3],e[2]));assert nx.is_directed_acyclic_graph(g);graphs[name]=g

def descendants(name,term):
 assert term in graphs[name],term
 return {term}|nx.ancestors(graphs[name],term)
def mp(term):return d.MPATH.isin(descendants('mpath',term))
def site(term):return d.MA.isin(descendants('ma',term))
# The archived anatomy is-a graph omits organ part relations. Explicit observed
# anatomical components are therefore grouped as organ involvement, not is-a.
organs={
 'heart':['0000072','0001876','0001874','0000164','0000075','0002939','0001877','0001875','0001870','0000086','0000093','0000092','0000085','0003017','0000083','0002789'],
 'kidney':['0000368','0000377','0000374','0002633','0000370'],
 'bone':['0001459','0001487','0000309','0001420','0001457','0000303','0001494','0001477','0000312','0000302'],
 'ovary':['0000384'],'uterus':['0000389','0000393','0000392','0001726'],
 'muscle':['0000165','0003148']}
organ_rows=[]
for organ,ids in organs.items():
 for id in ids:
  term='MA_'+id;assert term in labs
  organ_rows.append(dict(organ=organ,term=term,label=labs[term],basis='explicit organ/part grouping; no new subclass assertion'))
pd.DataFrame(organ_rows).to_csv(O/'organ_mapping.tsv',sep='\t',index=False)
def organ(name):return d.MA.isin(['MA_'+t for t in organs[name]])
heart=organ('heart');renal=organ('kidney');bone=organ('bone');ovary=organ('ovary');uterus=organ('uterus');neo=mp('MPATH_218');amy=mp('MPATH_34');mineral=mp('MPATH_555')
assert np.array_equal(neo,d.neoplastic)
rules={'neoplastic':neo,'nonneoplastic':~neo,'bone_fibro_osseous':bone&mp('MPATH_590'),'ovarian_cyst':ovary&mp('MPATH_62'),'uterine_cystic_hyperplasia':uterus&mp('MPATH_738'),'cardiac_fibrosis':heart&mp('MPATH_181'),'cardiac_mineralization':heart&mineral,'extra_cardiac_mineralization':~heart&mineral,'renal_amyloid':renal&amy,'extra_renal_amyloid':~renal&amy,'renal_nonneoplastic':renal&~neo,'muscle_nonneoplastic':organ('muscle')&~neo}
rows=[]
for name,mask in rules.items():
 dd=d[mask];pairs=dd[['mouse','PAMT']].drop_duplicates();counts=pairs.groupby('mouse').size();m[name+'_count']=m.mouse.map(counts).fillna(0).astype(int);m[name]=(m[name+'_count']>0).astype(int)
 for t,ddt in dd.groupby('PAMT'):
  rows.append(dict(endpoint=name,term=t,label=labs.get(t),MA=ddt.MA.iloc[0],MPATH=ddt.MPATH.iloc[0],mice=ddt.mouse.nunique(),mapping='explicit anatomical component group and pathology descendant; no new equivalence axiom'))
assert (m.neoplastic_count+m.nonneoplastic_count==m.n_pairs).all()
conf=pd.read_csv(I/'anatomy_sex_conflicts.tsv',sep='\t');m['sex_anatomy_conflict']=m.mouse.isin(conf.mouse)
m.to_csv(O/'endpoints.tsv',sep='\t',index=False);pd.DataFrame(rows).to_csv(O/'endpoint_mapping.tsv',sep='\t',index=False)
summary=[]
for name in rules:
 for (cohort,sex),v in m.groupby(['cohort','sex']):summary.append(dict(endpoint=name,cohort=cohort,sex=sex,mice=len(v),recorded_positive=int(v[name].sum()),strains=v.strain.nunique(),pairs=int(v[name+'_count'].sum())))
pd.DataFrame(summary).to_csv(O/'endpoint_summary.tsv',sep='\t',index=False)
pairs=[('bone_fibro_osseous','ovarian_cyst','F'),('bone_fibro_osseous','uterine_cystic_hyperplasia','F'),('cardiac_fibrosis','extra_cardiac_mineralization','both'),('cardiac_fibrosis','cardiac_mineralization','both'),('renal_amyloid','extra_renal_amyloid','both')]
pd.DataFrame(pairs,columns=['outcome','exposure','sex_scope']).to_csv(O/'pair_family.tsv',sep='\t',index=False)
print('Prepared',len(m),'mice;',len(rules),'explicit endpoints;',len(pairs),'pairs.')
