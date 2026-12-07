"""Relatedness-aware parametric bootstrap with GEMMA refitted per replicate.

Each unit is one phenotype and chromosome. Simulate the fitted Gaussian null,
retain the minimum LRT p-value across every tested partition, and compare the
observed minimum. Multiply chromosome-level probabilities by 19*18 for the
prespecified exploratory family. This is plug-in model calibration, not an exact
permutation test; it does not solve small-sample model misspecification.
"""
import argparse,json,re,subprocess,time
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import beta

p=argparse.ArgumentParser();p.add_argument('folder',type=Path);p.add_argument('--replicates',type=int,default=999)
p.add_argument('--start',type=int,default=0);p.add_argument('--seed',type=int,default=20261206)
a=p.parse_args();folder=a.folder
assert a.replicates>0 and a.start>=0
log=(folder/'scan.log.txt').read_text()
def parameter(name):
    m=re.search(r'^## '+re.escape(name)+r' =\s*([-+0-9.eE]+)',log,re.M)
    assert m,name
    return float(m[1])
vg=parameter('vg estimate in the null model');ve=parameter('ve estimate in the null model');mu=parameter('beta estimate in the null model')
assert vg>=0 and ve>0
K=np.loadtxt(folder/'kinship.txt');weights=np.loadtxt(folder/'weights.txt');n=len(weights)
C=vg*K+ve*np.diag(weights);L=np.linalg.cholesky(C)
observed=pd.read_csv(folder/'scan.assoc.txt',sep='\t');threshold=observed.p_lrt.min();nmarkers=len(observed)
assert np.isfinite(threshold) and nmarkers>0
# Stable seed components independent of scheduling, chunking and Python hashes.
chrom=int(folder.parent.name.removeprefix('chr'))
family=folder.name
import hashlib
family_code=int.from_bytes(hashlib.sha256(family.encode()).digest()[:4],'little')
out=folder/f'null_{a.start:06d}_{a.replicates:06d}';out.mkdir(exist_ok=True)
meta=dict(vg=vg,ve=ve,intercept=mu,seed=a.seed,chrom=chrom,phenotype=family,
          start=a.start,replicates=a.replicates,n_strains=n,n_partitions=nmarkers,observed_min_p=float(threshold),
          method='Gaussian plug-in parametric bootstrap; full GEMMA model refit; chromosome minimum LRT p-value',
          multiplicity=19*18,parameter_precision='GEMMA log output')
meta['input_sha256']={name:hashlib.sha256((folder/name).read_bytes()).hexdigest() for name in ['kinship.txt','weights.txt','phenotype.txt','genotypes.txt.gz','scan.assoc.txt','scan.log.txt']}
if (out/'parameters.json').exists():
    assert json.loads((out/'parameters.json').read_text())==meta,'Inputs or parameters changed; refuse stale bootstrap checkpoint'
(out/'parameters.json').write_text(json.dumps(meta,indent=2)+'\n')
rows=[];t0=time.time()
for replicate in range(a.start,a.start+a.replicates):
    result_file=out/f'replicate_{replicate:06d}.json'
    if result_file.exists():
        row=json.loads(result_file.read_text());assert row['replicate']==replicate;rows.append(row);continue
    rng=np.random.default_rng(np.random.SeedSequence([a.seed,chrom,family_code,replicate]))
    y=mu+L@rng.standard_normal(n);np.savetxt(out/'phenotype.txt',y,fmt='%.17g')
    cmd=['gemma','-g',str(folder/'genotypes.txt.gz'),'-p',str(out/'phenotype.txt'),'-k',str(folder/'kinship.txt'),
         '-widv',str(folder/'weights.txt'),'-lmm','2','-maf','0','-hwe','0','-o','bootstrap','-outdir',str(out)]
    with (out/'gemma.stdout.log').open('w') as f:subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,check=True)
    test=pd.read_csv(out/'bootstrap.assoc.txt',sep='\t')
    assert len(test)==nmarkers, 'Missing genotype partitions in null scan'
    regions=10
    for retry_regions in [100,1000]:
        bad=~np.isfinite(test.p_lrt) | ~test.p_lrt.between(0,1)
        if not bad.any():break
        test.loc[bad].to_csv(out/f'failed_{replicate:06d}_regions{regions}.tsv',sep='\t',index=False)
        import shutil
        shutil.copy2(out/'bootstrap.log.txt',out/f'failed_{replicate:06d}_regions{regions}.log.txt')
        regions=retry_regions
        with (out/'gemma.stdout.log').open('w') as f:subprocess.run(cmd+['-region',str(regions)],stdout=f,stderr=subprocess.STDOUT,check=True)
        test=pd.read_csv(out/'bootstrap.assoc.txt',sep='\t')
        assert len(test)==nmarkers
    assert np.isfinite(test.p_lrt).all() and test.p_lrt.between(0,1).all(), 'Finer GEMMA optimization did not resolve null fit; stop without dropping replicate'
    row=dict(replicate=replicate,min_p=float(test.p_lrt.min()),optimization_regions=regions)
    result_file.write_text(json.dumps(row)+'\n');rows.append(row)
    if (replicate-a.start+1)%10==0:print(f'{family} chr{chrom}: {replicate-a.start+1}/{a.replicates} null replicates; {time.time()-t0:.1f} s',flush=True)
r=pd.DataFrame(rows);r.to_csv(out/'minima.tsv',sep='\t',index=False)
k=int((r.min_p<=threshold).sum());B=len(r)
# Exact binomial intervals describe Monte Carlo uncertainty, not model validity.
lo=float(beta.ppf(.025,k,B-k+1)) if k else 0.
hi=float(beta.ppf(.975,k+1,B-k)) if k<B else 1.
summary=dict(**meta,exceedances=k,bootstrap_p=(k+1)/(B+1),mc_95_low=lo,mc_95_high=hi,
             family_p=min(1.,342*(k+1)/(B+1)),finer_grid_replicates=sum(row.get('optimization_regions',10)>10 for row in rows),elapsed_seconds=time.time()-t0)
(out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
print(json.dumps(summary),flush=True)
