"""Direct Gaussian ML profile likelihood using SciPy's bounded scalar optimizer.

Numerical audit/fallback for GEMMA. Uses the identical supplied eigensystem,
fixed effects and lambda interval [1e-5,1e5]. Searches every local optimum on a
201-point log grid and both bounds; recomputes residual sums directly.
"""
import numpy as np
from scipy.optimize import minimize_scalar
from scipy.stats import chi2

def fit_profile(y,X,U,d):
 y=np.asarray(y,float);X=np.asarray(X,float);n=len(y)
 assert X.shape[0]==n and np.linalg.matrix_rank(X)==X.shape[1]
 yr=U.T@y;xr=U.T@X
 def objective(z,details=False):
  h=1+np.exp(z)*d;q=1/h
  b=np.linalg.solve(xr.T@(q[:,None]*xr),xr.T@(q*yr))
  residual=yr-xr@b;rss=float(np.dot(q*residual,residual))
  if rss<=0:return np.inf
  nll=.5*(np.log(h).sum()+n*(np.log(2*np.pi)+1+np.log(rss/n)))
  return (float(nll),b,rss/n) if details else float(nll)
 grid=np.linspace(np.log(1e-5),np.log(1e5),201);values=np.array([objective(z) for z in grid])
 candidates=[(values[0],grid[0]),(values[-1],grid[-1])]
 for i in range(1,len(grid)-1):
  if values[i]<=values[i-1] and values[i]<=values[i+1] and (values[i]<values[i-1] or values[i]<values[i+1]):
   result=minimize_scalar(objective,bounds=(grid[i-1],grid[i+1]),method='bounded',options={'xatol':1e-10})
   assert result.success;candidates.append((result.fun,result.x))
 nll,z=min(candidates);nll,b,ve=objective(z,True)
 return dict(loglik=-nll,beta=b,ve=ve,lambda_ratio=float(np.exp(z)))

def lrt(y,C,g,U,d,null_fit=None):
 null=fit_profile(y,C,U,d) if null_fit is None else null_fit
 alternative=fit_profile(y,np.column_stack([C,g]),U,d)
 statistic=2*(alternative['loglik']-null['loglik'])
 assert statistic>=-1e-7,statistic
 return dict(p_lrt=float(chi2.sf(max(0,statistic),1)),lrt=max(0,statistic),loglik_alt=alternative['loglik'],loglik_null=null['loglik'],lambda_ratio=alternative['lambda_ratio'],beta_ml=float(alternative['beta'][-1]))
