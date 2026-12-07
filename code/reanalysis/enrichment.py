"""FUNC category-test engine on mouse counts; validated raw tails, standard R BH.
The legacy engine also computes random-set summaries; these are diagnostic only.
Primary inference uses both tails and a fixed BH family, not FUNC's legacy FDR.
"""
from pathlib import Path
import subprocess, json
import pandas as pd
import numpy as np
from scipy.stats import hypergeom
R=Path(__file__).resolve().parents[2];O=R/'code/results/reanalysis';W=O/'func';W.mkdir(exist_ok=True)
exe=R/'code/vendor/ontofunc/func/src/hypergeometric/category_test/func_hyper_categorytest'
m=pd.read_csv(O/'mice.tsv',sep='\t',index_col=0);labels=pd.read_csv(O/'labels.tsv',sep='\t').set_index('term').label.to_dict();rng=np.random.default_rng(20261203)
rows=[];maxerr=0.;runs=[]
for onto in ['MA','MPATH','PAMT']:
 z=pd.read_csv(O/f'presence_{onto}.tsv',sep='\t',index_col=0).loc[m.index]
 for (sex,cohort),sub in m[m.cohort!='6M'].groupby(['sex','cohort']):
  mat=z.loc[sub.index];mat=mat.loc[:,mat.sum()>0];N=len(mat);K=mat.sum().to_numpy();terms=mat.columns.tolist();arr=mat.to_numpy(dtype=np.int32)
  for si,(strain,ids) in enumerate(sub.groupby('strain').groups.items()):
   n=len(ids)
   if n<3:continue
   k=mat.loc[ids].sum().to_numpy();names=['ROOT']+terms;tot=np.r_[N,K];obs=np.r_[n,k]
   # 19 deterministic random sets only to satisfy the legacy executable's nonempty null input.
   # Randomization FDR/FWER fields are not used or reported as scientific inference.
   rand=np.array([np.r_[n,arr[rng.choice(N,n,replace=False)].sum(0)] for _ in range(19)])
   tag=f'{onto}_{sex}_{cohort}_{si:02d}';inp=W/(tag+'.counts');out=W/(tag+'.out');profile=W/(tag+'.profile')
   with inp.open('w') as f:
    f.write(f'Genes:\t{N}\nGOs:\t{len(names)}\n'+'\t'.join(names)+'\n'+'\t'.join(map(str,tot))+'\n'+'\t'.join(map(str,obs))+'\n')
    np.savetxt(f,rand,fmt='%d',delimiter='\t')
   p=subprocess.run([str(exe),str(inp),str(out),str(profile),'1','ROOT'],capture_output=True,text=True,check=True)
   results={}
   for line in out.read_text().splitlines():
    vals=line.split('\t')
    if len(vals)==7 and vals[0] in set(names):results[vals[0]]=(float(vals[1]),float(vals[2]))
   assert set(names)<=set(results)
   over=hypergeom.sf(k-1,N,K,n);under=hypergeom.cdf(k,N,K,n)
   for i,t in enumerate(terms):
    fu,fo=results[t];assert np.isclose(fu,under[i],rtol=6e-6,atol=1e-300) and np.isclose(fo,over[i],rtol=6e-6,atol=1e-300)
    maxerr=max(maxerr,abs(fo-over[i]),abs(fu-under[i]))
    if K[i]==N:continue
    # Full-precision reference tails avoid the legacy binary's six-significant-digit output.
    rows.append((onto,sex,cohort,strain,t,labels.get(t,t),n,int(k[i]),N,int(K[i]),fo,fu,over[i],under[i],min(1,2*min(over[i],under[i])), 'Over' if over[i]<=under[i] else 'Under',k[i]/n, (K[i]-k[i])/(N-n), (k[i]/n)-(K[i]-k[i])/(N-n)))
   runs.append({'run':tag,'strain':strain,'n':n,'N':N,'terms':len(terms)})
  print(onto,sex,cohort,'done',flush=True)
t=pd.DataFrame(rows,columns=['ontology','sex','cohort','strain','term','label','n','affected','N','K','func_p_over','func_p_under','p_over','p_under','p','direction','prevalence','other_prevalence','risk_difference']);t.to_csv(O/'enrichment_raw.tsv',sep='\t',index=False)
(W/'runs.json').write_text(json.dumps(runs,indent=2));(W/'validation.json').write_text(json.dumps({'runs':len(runs),'comparisons':len(t),'max_absolute_tail_error_from_print_rounding':maxerr,'primary':'FUNC tails crosschecked against SciPy; full-precision tails with doubled-minimum direction adjustment and R p.adjust BH','null_sets':19,'null_summary_used_for_inference':False},indent=2))
subprocess.run(['Rscript',str(R/'code/reanalysis/enrichment_adjust.R')],check=True)
