"""Validate added year-like covariate against original-coordinate WLS and ML."""
from pathlib import Path
import json
import numpy as np,pandas as pd
from scipy.optimize import minimize_scalar
from scipy.stats import chi2
from weighted_gemma import prepare,run
out=Path('work/whitening-covariate-fixture');out.mkdir(parents=True,exist_ok=True)
rng=np.random.default_rng(8149);n=24;g=np.array([0]*12+[2]*12);w=np.linspace(.2,3.,n)
year=np.linspace(-1,1,n)+rng.normal(size=n)*.8
C=np.column_stack([np.ones(n),year])
y=.4+.7*g+.5*year+rng.normal(size=n)*np.sqrt(w);X=np.column_stack([C,g])
expected=np.linalg.lstsq(X/np.sqrt(w[:,None]),y/np.sqrt(w),rcond=None)[0]
folder=prepare(out/'zeroK',y,np.zeros((n,n)),w,{'marker':g},covariates=C);run(folder)
a=pd.read_csv(folder/'scan.assoc.txt',sep='\t');assert np.isclose(a.beta.iloc[0],expected[-1],rtol=1e-6,atol=1e-8)
Z=rng.normal(size=(n,9));H=np.eye(n)-np.ones((n,n))/n;K=H@(Z@Z.T/9)@H
folder=prepare(out/'related',y,K,w,{'marker':g},covariates=C);run(folder)
a=pd.read_csv(folder/'scan.assoc.txt',sep='\t')
# Direct likelihood in original coordinates; the whitening Jacobian is constant
# across null and alternative and therefore cancels from the LRT.
def fit(design):
 def objective(loglambda):
  V=np.exp(loglambda)*K+np.diag(w)
  L=np.linalg.cholesky(V);xx=np.linalg.solve(L,design);yy=np.linalg.solve(L,y)
  b=np.linalg.lstsq(xx,yy,rcond=None)[0];res=yy-xx@b;rss=res@res
  return .5*(2*np.log(np.diag(L)).sum()+n*(np.log(2*np.pi)+1+np.log(rss/n)))
 grid=np.linspace(np.log(1e-5),np.log(1e5),201);values=np.array([objective(t) for t in grid]);best=min(values[0],values[-1])
 for i in range(1,len(grid)-1):
  if values[i]<=values[i-1] and values[i]<=values[i+1]:best=min(best,minimize_scalar(objective,bounds=(grid[i-1],grid[i+1]),method='bounded',options={'xatol':1e-11}).fun)
 return -best
lrt=2*(fit(X)-fit(C));expected_p=chi2.sf(max(0,lrt),1)
assert np.isclose(a.p_lrt.iloc[0],expected_p,rtol=2e-5,atol=1e-10),(a.p_lrt.iloc[0],expected_p)
summary=dict(wls_expected_beta=float(expected[-1]),whitened_gemma_beta=float(pd.read_csv(out/'zeroK/scan.assoc.txt',sep='\t').beta.iloc[0]),direct_ml_p=float(expected_p),gemma_lrt_p=float(a.p_lrt.iloc[0]),passed=True)
(out/'validation.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary),flush=True)
