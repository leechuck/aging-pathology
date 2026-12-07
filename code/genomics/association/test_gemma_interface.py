"""Exercise GEMMA's sample order, dosage direction and residual-weight interface."""
from pathlib import Path
import subprocess
import numpy as np
import pandas as pd

out=Path('work/gemma-fixture');out.mkdir(parents=True,exist_ok=True)
rng=np.random.default_rng(20261206);n=24
g=np.array([0]*12+[2]*12);z=rng.normal(size=(n,8));K=z@z.T/8
np.savetxt(out/'K.txt',K,fmt='%.17g')
np.savetxt(out/'y.txt',0.7*g+rng.multivariate_normal(np.zeros(n),K*0.2+np.eye(n)*0.5),fmt='%.17g')
np.savetxt(out/'ones.txt',np.ones(n),fmt='%.17g')
(out/'g.txt').write_text('forward,A,G,'+','.join(map(str,g))+'\nreverse,G,A,'+','.join(map(str,2-g))+'\n')
base=['gemma','-g',str(out/'g.txt'),'-p',str(out/'y.txt'),'-k',str(out/'K.txt'),'-lmm','4','-maf','0','-hwe','0','-outdir',str(out)]
for mode in ['plain','weighted']:
    cmd=base+['-o',mode]+(['-widv',str(out/'ones.txt')] if mode=='weighted' else [])
    with (out/f'{mode}.stdout.log').open('w') as log:subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=True)
a=pd.read_csv(out/'plain.assoc.txt',sep='\t');b=pd.read_csv(out/'weighted.assoc.txt',sep='\t')
assert len(a)==len(b)==2
assert np.isfinite(a[['beta','p_lrt']]).all().all()
assert np.allclose(a.beta,-a.beta.iloc[::-1],rtol=1e-4,atol=1e-7)
assert np.allclose(a.p_lrt,a.p_lrt.iloc[::-1],rtol=1e-4,atol=1e-8)
assert np.allclose(a[['beta','p_lrt']],b[['beta','p_lrt']],rtol=1e-4,atol=1e-7)
assert a.beta.iloc[0]>0
print('PASS: allele reversal changes effect sign and preserves LRT; unit residual weights reproduce unweighted fit.')
