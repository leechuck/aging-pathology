"""Independent numerical check of PLINK centered-genotype covariance matrices."""
from pathlib import Path
import subprocess,json
import numpy as np
import pandas as pd
r=Path('work/kinship')
samples=subprocess.check_output(['bcftools','query','-l',str(r/'pruned.vcf.gz')],text=True).splitlines()
assert len(samples)==24 and len(set(samples))==24
query=['bcftools','query','-f','%CHROM[\t%GT]\n',str(r/'pruned.vcf.gz')]
proc=subprocess.Popen(query,stdout=subprocess.PIPE,text=True);genotypes=[];chromosomes=[]
for line in proc.stdout:
    c,*g=line.rstrip().split('\t');assert len(g)==24 and all(v in ('0/0','0|0','1/1','1|1') for v in g)
    chromosomes.append(int(c));genotypes.append([2*int(v[0]) for v in g])
assert proc.wait()==0
G=np.asarray(genotypes,dtype=float);G-=G.mean(axis=1,keepdims=True);chromosomes=np.asarray(chromosomes)
checks=[]
for c in [0]+list(range(1,20)):
    ids=pd.read_csv(r/f'loco{c}.rel.id',sep='\t');iid=ids['IID'] if 'IID' in ids else ids['#IID']
    assert list(iid)==samples,'PLINK/VCF sample-order mismatch'
    X=G[chromosomes!=c] if c else G;expected=X.T@X/len(X)
    actual=np.loadtxt(r/f'loco{c}.rel');assert actual.shape==(24,24)
    error=float(np.max(np.abs(actual-expected)))
    # Text matrices use PLINK's output precision.
    assert np.allclose(actual,expected,rtol=1e-5,atol=1e-6),(c,error)
    eig=np.linalg.eigvalsh(actual);assert eig.min()>-1e-5
    checks.append(dict(excluded_chromosome=c,n_markers=len(X),max_covariance_error=error,min_eigenvalue=float(eig.min()),mean_diagonal=float(np.diag(actual).mean())))
(r/'validation.json').write_text(json.dumps(dict(n_samples=len(samples),checks=checks),indent=2)+'\n')
print('PASS: all 20 PLINK matrices match independent centered-genotype covariance; sample order and PSD checked.')
