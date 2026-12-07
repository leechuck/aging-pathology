"""Check GEMMA residual-weight behavior against exact weighted least squares."""
from pathlib import Path
import subprocess,json
import numpy as np,pandas as pd
out=Path('work/nonunit-weight-fixture');out.mkdir(exist_ok=True,parents=True)
rng=np.random.default_rng(8149);n=24;g=np.array([0]*12+[2]*12);w=np.linspace(.2,3.,n)
y=.4+.7*g+rng.normal(size=n)*np.sqrt(w)
X=np.column_stack([np.ones(n),g])
expected=np.linalg.lstsq(X/np.sqrt(w[:,None]),y/np.sqrt(w),rcond=None)[0]
np.savetxt(out/'K.txt',np.zeros((n,n)));np.savetxt(out/'y.txt',y);np.savetxt(out/'w.txt',w)
(out/'g.txt').write_text('marker,A,G,'+','.join(map(str,g))+'\n')
cmd=['gemma','-g',str(out/'g.txt'),'-p',str(out/'y.txt'),'-k',str(out/'K.txt'),'-widv',str(out/'w.txt'),'-lmm','4','-maf','0','-hwe','0','-outdir',str(out),'-o','weighted']
with (out/'stdout.log').open('w') as f:subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,check=True)
r=pd.read_csv(out/'weighted.assoc.txt',sep='\t');actual=float(r.beta.iloc[0])
inverse=np.linalg.lstsq(X*np.sqrt(w[:,None]),y*np.sqrt(w),rcond=None)[0]
summary=dict(expected_residual_variance_beta=float(expected[1]),gemma_beta=actual,inverse_weight_beta=float(inverse[1]),agrees_with_documented_variance_weights=bool(np.isclose(actual,expected[1],rtol=1e-5,atol=1e-7)))
(out/'result.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary),flush=True)
