"""Independent-call SNP concordance at deterministic genome-wide sentinels.

Select the first long-read eligible SNP in each 1 Mb bin. Require exact assembly
coordinate, REF and ALT; do not turn missing or low-confidence calls into reference.
Pairwise concordance supports identity checks, not phenotype replication.
"""
from pathlib import Path
import csv,gzip,json,subprocess
from collections import Counter
import pandas as pd

root=Path('code/results/genomics/snp-audit');out=Path('work/concordance');out.mkdir(parents=True,exist_ok=True)
order=pd.read_csv(root/'snps_sample_order.tsv',sep='\t')
coverage=pd.read_csv('code/data/genomics/metadata/strain_coverage.tsv',sep='\t')
mgpmap=dict(zip(coverage.vcf_sample,coverage.study_strain))
bcf='code/data/genomics/mgp_REL2021_snps.vcf.gz'
mgpsamples=subprocess.check_output(['bcftools','query','-l',bcf],text=True).splitlines()
shared=sorted(set(order.strain)&set(mgpmap.values()))
selected={};bins=set()
with gzip.open(root/'snps_eligible_markers.tsv.gz','rt') as f:
    for row in csv.DictReader(f,delimiter='\t'):
        chrom=row['chrom'].removeprefix('chr');pos=int(row['pos']);bin_key=(chrom,pos//1000000)
        if bin_key in bins:continue
        bins.add(bin_key);selected[(chrom,pos,row['ref'],row['alt'])]=row
with (out/'sentinels.tsv').open('w') as f:
    for chrom,pos,ref,alt in selected:f.write(f'{chrom}\t{pos}\n')
cmd=['bcftools','query','-R',str(out/'sentinels.tsv'),'-f','%CHROM\t%POS\t%REF\t%ALT[\t%GT:%FI]\n',bcf]
proc=subprocess.Popen(cmd,stdout=subprocess.PIPE,text=True)
counts=Counter();comparisons=Counter();same=Counter();records=[];seen=set()
for line in proc.stdout:
    chrom,pos,ref,alt,*calls=line.rstrip().split('\t');key=(chrom,int(pos),ref,alt)
    if key not in selected:counts['coordinate_allele_mismatch']+=1;continue
    if key in seen:raise ValueError(f'Duplicate MGP record {key}')
    seen.add(key);row=selected[key]
    # Existing audit stores a compact 0/2 dosage string in source sample order.
    dosages=row['dosages']
    assert len(dosages)==len(order) and set(dosages)<=set('02'),dosages
    longcalls=dict(zip(order.strain,map(int,dosages)))
    mgpcalls={}
    for sample,call in zip(mgpsamples,calls):
        if sample not in mgpmap:continue
        gt,fi=call.split(':')
        if fi=='1' and gt in ('0/0','0|0','1/1','1|1'):mgpcalls[mgpmap[sample]]=2*int(gt[0])
    for ls in shared:
        for ms in shared:
            if ms not in mgpcalls:continue
            comparisons[(ls,ms)]+=1;same[(ls,ms)]+=int(longcalls[ls]==mgpcalls[ms])
        if ls in mgpcalls and longcalls[ls]!=mgpcalls[ls]:records.append(dict(chrom=chrom,pos=pos,ref=ref,alt=alt,strain=ls,longread=longcalls[ls],mgp=mgpcalls[ls]))
assert proc.wait()==0
rows=[dict(longread_strain=ls,mgp_strain=ms,n_compared=n,n_concordant=same[(ls,ms)],concordance=same[(ls,ms)]/n,matched_identity=ls==ms) for (ls,ms),n in sorted(comparisons.items())]
pd.DataFrame(rows).to_csv(out/'pairwise_concordance.tsv',sep='\t',index=False)
pd.DataFrame(records,columns=['chrom','pos','ref','alt','strain','longread','mgp']).to_csv(out/'discordant_sentinels.tsv',sep='\t',index=False)
(out/'summary.json').write_text(json.dumps(dict(n_selected=len(selected),n_exact_allele_records=len(seen),n_shared_strains=len(shared),counts=dict(counts),command=cmd),indent=2)+'\n')
print(pd.DataFrame(rows).query('matched_identity').to_string(index=False))
