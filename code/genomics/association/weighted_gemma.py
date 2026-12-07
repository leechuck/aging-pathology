"""Explicit GLS whitening for GEMMA, avoiding its inconsistent -widv path.

For covariance vg*Kc + ve*D, transform y, every fixed-effect column and each
marker by D^-1/2. Supply the eigensystem of D^-1/2*Kc*D^-1/2 directly, so GEMMA
does not center the transformed covariance again. Kc is centered in the actual
phenotype sample, matching the stated strain-intercept model.
"""
from pathlib import Path
import json,subprocess
import numpy as np

def prepare(folder,y,K,weights,genotypes,covariates=None):
 folder=Path(folder);folder.mkdir(parents=True,exist_ok=True)
 y=np.asarray(y,float);K=np.asarray(K,float);w=np.asarray(weights,float);n=len(y)
 assert K.shape==(n,n) and len(w)==n and np.all(w>0)
 assert np.isfinite(y).all() and np.isfinite(K).all() and np.isfinite(w).all()
 H=np.eye(n)-np.ones((n,n))/n;Kc=H@K@H;Kc=(Kc+Kc.T)/2
 scale=np.sqrt(w);Kw=Kc/scale[:,None]/scale[None,:]
 eigenvalues,U=np.linalg.eigh(Kw)
 assert eigenvalues.min()>-1e-5
 eigenvalues[eigenvalues<1e-10]=0
 # GEMMA automatically adds a constant intercept when none is present.
 # An orthogonal Householder rotation maps the whitened intercept to a
 # constant, preserving the likelihood while preventing an extra covariate.
 c=1/scale;v=c/np.linalg.norm(c)-np.ones(n)/np.sqrt(n)
 Q=np.eye(n) if np.linalg.norm(v)<1e-12 else np.eye(n)-2*np.outer(v,v)/(v@v)
 A=Q/scale[None,:]
 C=np.ones((n,1)) if covariates is None else np.asarray(covariates,float)
 assert C.shape[0]==n and np.linalg.matrix_rank(C)==C.shape[1]
 np.savetxt(folder/'y.whitened.txt',A@y,fmt='%.17g')
 np.savetxt(folder/'whitening_rotation.txt',A,fmt='%.17g')
 Cw=A@C
 assert np.allclose(C[:,0],1), 'First covariate must be the original intercept'
 Cw[:,0]=1.0
 np.savetxt(folder/'covariates.whitened.txt',Cw,fmt='%.17g')
 np.savetxt(folder/'eigenvectors.txt',Q@U,fmt='%.17g');np.savetxt(folder/'eigenvalues.txt',eigenvalues,fmt='%.17g')
 np.savetxt(folder/'kinship.centered.txt',Kc,fmt='%.17g')
 np.savetxt(folder/'kinship.effective.txt',(U*eigenvalues)@U.T*scale[:,None]*scale[None,:],fmt='%.17g')
 with (folder/'genotypes.whitened.txt').open('w') as f:
  for sid,g in genotypes.items():
   g=np.asarray(g,float);assert len(g)==n and np.isfinite(g).all()
   f.write(','.join([sid,'A','G']+[format(v,'.17g') for v in A@g])+'\n')
 return folder

def command(folder,prefix='scan',mode=4,regions=100):
 folder=Path(folder)
 return ['gemma','-g',str(folder/'genotypes.whitened.txt'),'-p',str(folder/'y.whitened.txt'),
  '-c',str(folder/'covariates.whitened.txt'),'-u',str(folder/'eigenvectors.txt'),'-d',str(folder/'eigenvalues.txt'),
  '-notsnp','-lmm',str(mode),'-region',str(regions),'-o',prefix,'-outdir',str(folder)]

def run(folder,prefix='scan',mode=4,regions=100):
 cmd=command(folder,prefix,mode,regions)
 (Path(folder)/(prefix+'.command.json')).write_text(json.dumps(cmd,indent=2)+'\n')
 with (Path(folder)/(prefix+'.stdout.log')).open('w') as log:subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=True)
