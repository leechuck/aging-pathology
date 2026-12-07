"""Arbitrate C57L/LP call-source discrepancy using independent MDA1 SNP calls.

Select first array SNP per 1 Mb with different C57L and LP bases, lift GRCm38
coordinates to GRCm39, complement negative-strand alleles, and inspect MGP FI=1
homozygous calls. Preserve unmapped loci and all comparisons.
"""
from pathlib import Path
import csv,subprocess,json
from collections import Counter

out=Path('work/identity');out.mkdir(parents=True,exist_ok=True)
selected={};bins=set()
with open('code/data/sources/CGD-MDA1.csv') as f,(out/'array38.bed').open('w') as bed:
    for row in csv.DictReader(f):
        if row['chr'] not in set(map(str,range(1,20))):continue
        c=row['C57L/J::37'];l=row['LP/J::10']
        if c not in 'ACGT' or l not in 'ACGT' or len(c)!=1 or len(l)!=1 or c==l:continue
        pos=int(row['bp38']);key=(row['chr'],pos//1000000)
        if key in bins:continue
        bins.add(key);sid=f's{len(selected)+1}';selected[sid]=dict(chrom38=row['chr'],pos38=pos,rs=row['rs'],C57L=c,LP=l)
        bed.write(f'chr{row["chr"]}\t{pos-1}\t{pos}\t{sid}\t0\t+\n')
subprocess.run(['code/data/genomics/identity/liftOver',str(out/'array38.bed'),
 'code/data/genomics/identity/mm10ToMm39.over.chain.gz',str(out/'array39.bed'),str(out/'unmapped.bed')],check=True)
positions={};complement=str.maketrans('ACGT','TGCA')
with (out/'array39.bed').open() as f,(out/'regions.tsv').open('w') as regions:
    for line in f:
        chrom,start,end,sid,score,strand=line.rstrip().split('\t');assert int(end)-int(start)==1
        row=dict(selected[sid]);row['strand']=strand
        if strand=='-':
            row['C57L']=row['C57L'].translate(complement);row['LP']=row['LP'].translate(complement)
        chrom=chrom.removeprefix('chr');pos=int(end);positions[(chrom,pos)]=row
        regions.write(f'{chrom}\t{pos}\n')
cmd=['bcftools','query','-s','C57L_J,LP_J','-R',str(out/'regions.tsv'),'-f','%CHROM\t%POS\t%REF\t%ALT[\t%GT:%FI]\n','code/data/genomics/mgp_REL2021_snps.vcf.gz']
proc=subprocess.Popen(cmd,stdout=subprocess.PIPE,text=True);counts=Counter();records=[]
for line in proc.stdout:
    chrom,pos,ref,alt,c,l=line.rstrip().split('\t');row=positions[(chrom,int(pos))]
    if len(ref)!=1 or len(alt)!=1 or {ref,alt}!={row['C57L'],row['LP']}:continue
    def call(v):
        gt,fi=v.split(':')
        return (ref if gt[0]=='0' else alt) if fi=='1' and gt in ('0/0','0|0','1/1','1|1') else None
    calls={'C57L':call(c),'LP':call(l)}
    for sample,base in calls.items():
        if base is None:continue
        counts[f'{sample}_compared']+=1;counts[f'{sample}_own_match']+=int(base==row[sample]);counts[f'{sample}_other_match']+=int(base==row['LP' if sample=='C57L' else 'C57L'])
    records.append(dict(chrom39=chrom,pos39=pos,**row,mgp_C57L=calls['C57L'],mgp_LP=calls['LP']))
assert proc.wait()==0
assert records
with (out/'array_mgp_comparisons.tsv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=list(records[0]),delimiter='\t');w.writeheader();w.writerows(records)
summary=dict(selected_array_loci=len(selected),lifted_loci=len(positions),allele_matched_loci=len(records),counts=dict(counts),query=cmd)
(out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary),flush=True)
