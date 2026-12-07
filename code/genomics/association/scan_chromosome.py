"""GEMMA tests of exact chromosome-specific genotype partitions.

Every eligible original locus is retained in a mapping. No across-chromosome
partition reuse is allowed because the LOCO covariance differs. Run on Slurm.
"""
import argparse
import gzip
import json
from pathlib import Path
import subprocess
import numpy as np
import pandas as pd

p=argparse.ArgumentParser();p.add_argument('--chrom',type=int,required=True)
p.add_argument('--sensitivity',default='primary');p.add_argument('--prepare-only',action='store_true');a=p.parse_args()
if not a.prepare_only:
    p.error('Native -widv fitting is invalidated. Use --prepare-only, then rescan_whitened.py.')
assert 1<=a.chrom<=19
validation=json.loads(Path('work/kinship/validation.json').read_text())
assert validation['n_samples']==24 and len(validation['checks'])==20
identity=json.loads(Path('work/identity/summary.json').read_text())['counts']
for strain in ['C57L','LP']:
    assert identity[strain+'_compared']>=100, 'Insufficient independent identity evidence'
    assert identity[strain+'_own_match']/identity[strain+'_compared']>=0.99, 'Unresolved MGP strain identity; stop association'
out=Path(f'work/association/{a.sensitivity}/chr{a.chrom}');out.mkdir(parents=True,exist_ok=True)
bcf=f'work/mgp/chr{a.chrom}.bcf'
samples=subprocess.check_output(['bcftools','query','-l',bcf],text=True).splitlines()
assert len(samples)==24 and len(set(samples))==24
coverage=pd.read_csv('code/data/genomics/metadata/strain_coverage.tsv',sep='\t')
match=dict(zip(coverage.vcf_sample,coverage.study_strain));strains=[match[s] for s in samples]
phen=pd.read_csv('work/phenotypes/strain_phenotypes.tsv',sep='\t')
phen=phen[(phen.sensitivity==a.sensitivity)&phen.phenotype_eligible]
# Deduplicate full-panel partitions once, retaining original allele orientation.
patterns={};query=['bcftools','query','-f','%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n',bcf]
proc=subprocess.Popen(query,stdout=subprocess.PIPE,text=True)
with gzip.open(out/'loci.tsv.gz','wt') as f:
    f.write('chrom\tpos\tref\talt\tfull_pattern\torientation\n')
    for line in proc.stdout:
        chrom,pos,ref,alt,*calls=line.rstrip().split('\t')
        assert len(calls)==len(samples) and all(x in ('0/0','1/1','0|0','1|1') for x in calls)
        dosage=''.join('2' if x[0]=='1' else '0' for x in calls)
        # A subset cannot have >=5 of each if its full panel does not.
        if min(dosage.count('0'),dosage.count('2'))<5:continue
        flip=dosage.translate(str.maketrans('02','20'));canonical=min(dosage,flip)
        pid=patterns.setdefault(canonical,f'c{a.chrom}p{len(patterns)+1}')
        f.write(f'{chrom}\t{pos}\t{ref}\t{alt}\t{pid}\t{1 if canonical==dosage else -1}\n')
assert proc.wait()==0
pd.DataFrame([{'pattern':v,'dosages':k} for k,v in patterns.items()]).to_csv(out/'full_patterns.tsv',sep='\t',index=False)
pd.DataFrame({'sample':samples,'strain':strains}).to_csv(out/'sample_order.tsv',sep='\t',index=False)
ids=pd.read_csv(f'work/kinship/loco{a.chrom}.rel.id',sep='\t')
iid=ids['IID'] if 'IID' in ids else ids['#IID']
assert set(iid)==set(samples),list(iid)
K=np.loadtxt(f'work/kinship/loco{a.chrom}.rel');assert K.shape==(24,24)
assert np.max(abs(K-K.T))<1e-7 and np.linalg.eigvalsh(K).min()>-1e-5
commands=[];counts=[]
for family,t in phen.groupby('phenotype',sort=True):
    t=t.set_index('strain').loc[[s for s in strains if s in set(t.strain)]]
    subset=[strains.index(s) for s in t.index]
    selected_samples=[samples[i] for i in subset];ki=[list(iid).index(s) for s in selected_samples]
    folder=out/family;folder.mkdir(exist_ok=True)
    unique={};mapping=[]
    for genotype,pid in patterns.items():
        sub=''.join(genotype[i] for i in subset)
        if min(sub.count('0'),sub.count('2'))<5:continue
        flip=sub.translate(str.maketrans('02','20'));canon=min(sub,flip)
        sid=unique.setdefault(canon,f'c{a.chrom}s{len(unique)+1}')
        mapping.append({'full_pattern':pid,'tested_pattern':sid,'orientation':1 if canon==sub else -1})
    assert unique,f'No eligible variants: {family}'
    pd.DataFrame(mapping).to_csv(folder/'pattern_mapping.tsv',sep='\t',index=False)
    with gzip.open(folder/'genotypes.txt.gz','wt') as f:
        for g,sid in unique.items():f.write(','.join([sid,'A','G']+list(g))+'\n')
    # A/G are synthetic partition labels, not locus alleles. Locus effect =
    # partition beta times both orientation signs in the saved mapping.
    np.savetxt(folder/'kinship.txt',K[np.ix_(ki,ki)],fmt='%.17g')
    np.savetxt(folder/'phenotype.txt',t.y,fmt='%.17g')
    np.savetxt(folder/'weights.txt',t.weight/t.weight.mean(),fmt='%.17g')
    t.assign(vcf_sample=selected_samples).to_csv(folder/'phenotype_order.tsv',sep='\t')
    command=['gemma','-g',str(folder/'genotypes.txt.gz'),'-p',str(folder/'phenotype.txt'),
             '-k',str(folder/'kinship.txt'),'-widv',str(folder/'weights.txt'),
             '-lmm','4','-maf','0','-hwe','0','-o','scan','-outdir',str(folder)]
    commands.append(command)
    if not a.prepare_only:
        with (folder/'gemma.stdout.log').open('w') as log:subprocess.run(command,stdout=log,stderr=subprocess.STDOUT,check=True)
        result=pd.read_csv(folder/'scan.assoc.txt',sep='\t')
        assert len(result)==len(unique),(family,len(result),len(unique))
        assert np.isfinite(result.p_lrt).all() and result.p_lrt.between(0,1).all(),family
    counts.append({'phenotype':family,'chrom':a.chrom,'n_strains':len(t),'n_partitions':len(unique)})
(out/'commands.json').write_text(json.dumps(commands,indent=2)+'\n')
pd.DataFrame(counts).to_csv(out/'test_counts.tsv',sep='\t',index=False)
print(json.dumps(counts),flush=True)
