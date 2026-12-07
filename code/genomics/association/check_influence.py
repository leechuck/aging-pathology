"""GEMMA sensitivity and leave-one-strain-out checks for selected partitions.

Selection: phenotype-wide minimum LRT partition plus all analytical Bonferroni
candidates. These conditional diagnostics do not supply independent replication
or new discovery p-values. Calls and kinship are kept aligned by strain.
"""
from pathlib import Path
import argparse,gzip,json,subprocess
import numpy as np
import pandas as pd

p=argparse.ArgumentParser();p.add_argument('--family',required=True);a=p.parse_args()
root=Path('work/association/primary');summary=root/'summary'
mins=pd.read_csv(summary/'phenotype_minima.tsv',sep='\t');candidates=pd.read_csv(summary/'analytical_candidates_pending_calibration.tsv',sep='\t')
selected=pd.concat([mins,candidates],ignore_index=True).drop_duplicates(['phenotype','chrom','rs'])
selected=selected[selected.phenotype==a.family]
assert len(selected)>0
phen=pd.read_csv('work/phenotypes/strain_phenotypes.tsv',sep='\t')
rows=[]
for (chrom,family),group in selected.groupby(['chrom','phenotype']):
    folder=root/f'chr{chrom}'/family
    original=pd.read_csv(folder/'phenotype_order.tsv',sep='\t').set_index('strain')
    strains=list(original.index);K=np.loadtxt(folder/'kinship.txt')
    wanted=set(group.rs);genotypes={}
    with gzip.open(folder/'genotypes.txt.gz','rt') as f:
        for line in f:
            sid,allele1,allele2,*g=line.rstrip().split(',')
            if sid in wanted:genotypes[sid]=np.array(g,dtype=float)
    assert set(genotypes)==wanted
    modes=[('primary','transformed','size',None),('primary','raw','size',None),
           ('primary','transformed','equal',None),('primary','transformed','empirical',None)]
    modes += [(s,'transformed','size',None) for s in ['common_year','exclude_conflicts','classical']]
    modes += [('primary','transformed','size',s) for s in strains]
    for number,(sensitivity,outcome,variance,omitted) in enumerate(modes):
        tab=phen[(phen.sensitivity==sensitivity)&(phen.phenotype==family)].set_index('strain')
        keep=[s for s in strains if s in tab.index and s!=omitted]
        if len(keep)<12:
            rows.append(dict(phenotype=family,chrom=chrom,mode=number,status='fewer_than_12_strains',sensitivity=sensitivity,outcome=outcome,variance=variance,omitted=omitted));continue
        tab=tab.loc[keep];idx=[strains.index(s) for s in keep]
        y=tab.y.to_numpy() if outcome=='transformed' else tab.raw.to_numpy()
        w=tab.weight.to_numpy() if variance=='size' else (np.ones(len(keep)) if variance=='equal' else tab.sampling_variance.to_numpy())
        # Do not impose an arbitrary floor on zero empirical variance.
        if np.any(w<=0) or not np.isfinite(w).all():
            rows.append(dict(phenotype=family,chrom=chrom,mode=number,status='nonpositive_empirical_variance',sensitivity=sensitivity,outcome=outcome,variance=variance,omitted=omitted));continue
        output=Path('work/influence')/family/f'chr{chrom}'/f'mode{number:03d}';output.mkdir(parents=True,exist_ok=True)
        valid={sid:g[idx] for sid,g in genotypes.items() if min(np.sum(g[idx]==0),np.sum(g[idx]==2))>=4}
        if not valid:
            rows.append(dict(phenotype=family,chrom=chrom,mode=number,status='fewer_than_4_strains_per_allele',sensitivity=sensitivity,outcome=outcome,variance=variance,omitted=omitted));continue
        with (output/'genotypes.txt').open('w') as f:
            for sid,g in valid.items():f.write(','.join([sid,'A','G']+[str(int(v)) for v in g])+'\n')
        np.savetxt(output/'kinship.txt',K[np.ix_(idx,idx)],fmt='%.17g');np.savetxt(output/'phenotype.txt',y,fmt='%.17g');np.savetxt(output/'weights.txt',w/w.mean(),fmt='%.17g')
        tab.to_csv(output/'sample_order.tsv',sep='\t')
        command=['gemma','-g',str(output/'genotypes.txt'),'-p',str(output/'phenotype.txt'),'-k',str(output/'kinship.txt'),'-widv',str(output/'weights.txt'),'-lmm','4','-maf','0','-hwe','0','-outdir',str(output),'-o','fit']
        (output/'command.json').write_text(json.dumps(command)+'\n')
        with (output/'stdout.log').open('w') as log:subprocess.run(command,stdout=log,stderr=subprocess.STDOUT,check=True)
        result=pd.read_csv(output/'fit.assoc.txt',sep='\t');assert set(result.rs)==set(valid)
        if number==0:
            baseline=pd.read_csv(folder/'scan.assoc.txt',sep='\t').set_index('rs').loc[result.rs]
            assert np.allclose(result.beta.to_numpy(),baseline.beta.to_numpy(),rtol=1e-4,atol=1e-7),'Selected-marker refit changed effect estimates'
            assert np.allclose(result.p_lrt.to_numpy(),baseline.p_lrt.to_numpy(),rtol=1e-4,atol=1e-9),'Selected-marker refit changed LRT probabilities'

        for r in result.to_dict('records'):
            g=valid[r['rs']];rows.append(dict(phenotype=family,chrom=chrom,mode=number,sensitivity=sensitivity,outcome=outcome,variance=variance,omitted=omitted,n_strains=len(keep),n_allele0=int(np.sum(g==0)),n_allele2=int(np.sum(g==2)),status='ok' if np.isfinite(r['p_lrt']) else 'nonfinite_fit',**r))
out=Path('work/influence');out.mkdir(exist_ok=True)
pd.DataFrame(rows).to_csv(out/f'{a.family}.tsv',sep='\t',index=False)
print(f'{a.family}: {len(rows)} fit/exclusion records',flush=True)
