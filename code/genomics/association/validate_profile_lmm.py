"""Compare independent profile-ML tests to finite corrected GEMMA tests."""
from pathlib import Path
import json
import numpy as np,pandas as pd
from profile_lmm import lrt,fit_profile
root=Path('work/association/corrected/chr19');rows=[]
for family in ['bone_fibro_osseous_12M','neoplastic_count_12M','nonneoplastic_count_20M']:
 f=root/family;table=pd.read_csv(f/'scan.assoc.txt',sep='\t');selected=set(table.nsmallest(10,'p_lrt').rs)|set(table.iloc[np.linspace(0,len(table)-1,10,dtype=int)].rs)
 y=np.loadtxt(f/'y.whitened.txt');C=np.loadtxt(f/'covariates.whitened.txt',ndmin=2);U=np.loadtxt(f/'eigenvectors.txt');d=np.loadtxt(f/'eigenvalues.txt');null=fit_profile(y,C,U,d)
 reference=table.set_index('rs')
 for line in (f/'genotypes.whitened.txt').open():
  sid,a,b,*g=line.rstrip().split(',')
  if sid not in selected:continue
  result=lrt(y,C,np.array(g,float),U,d,null_fit=null);p=float(reference.loc[sid,'p_lrt'])
  assert np.isclose(result['p_lrt'],p,rtol=2e-4,atol=1e-9),(family,sid,result['p_lrt'],p)
  rows.append(dict(phenotype=family,pattern=sid,gemma_p=p,**result))
out=Path('work/profile-validation');out.mkdir(exist_ok=True)
pd.DataFrame(rows).to_csv(out/'comparisons.tsv',sep='\t',index=False);(out/'validation.json').write_text(json.dumps(dict(passed=True,n_comparisons=len(rows),relative_tolerance=2e-4,absolute_tolerance=1e-9),indent=2)+'\n')
print(f'PASS: {len(rows)} observed-model tests agree with independent Gaussian profile likelihood',flush=True)
