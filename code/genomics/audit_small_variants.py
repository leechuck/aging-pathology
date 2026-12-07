"""Stream joint variant calls, audit confidence/missingness, retain common complete-call markers.
No association test or missing-genotype imputation. Input must have publisher-verified provenance.
"""
from pathlib import Path
import argparse,gzip,csv,collections,json,hashlib
p=argparse.ArgumentParser();p.add_argument('vcf');p.add_argument('coverage');p.add_argument('output');p.add_argument('--kind',choices=['indels','snps'],required=True);a=p.parse_args();out=Path(a.output);out.mkdir(parents=True,exist_ok=True)
cov=list(csv.DictReader(open(a.coverage),delimiter='\t'));cov=[r for r in cov if r['eligible']=='1'];sample_to_strain={r['vcf_sample']:r['study_strain'] for r in cov}
count=collections.Counter();by={s:collections.Counter() for s in sample_to_strain};patterns={};h=hashlib.sha256();first_header=[]
with gzip.open(a.vcf,'rt') as f, gzip.open(out/(a.kind+'_eligible_markers.tsv.gz'),'wt') as target:
 w=csv.writer(target,delimiter='\t');w.writerow(['chrom','pos','id','ref','alt','pattern_id','dosages','orientation'])
 for line in f:
  if line.startswith('#'):
   first_header.append(line)
   if line.startswith('#CHROM'):
    samples=line.rstrip().split('\t')[9:];assert set(sample_to_strain)<=set(samples);selected=[(i,s) for i,s in enumerate(samples) if s in sample_to_strain];order=[s for _,s in selected]
   continue
  count['total_records']+=1
  v=line.rstrip().split('\t');assert len(v)==9+len(samples)
  if v[6]!='PASS':count['non_PASS']+=1;continue
  if ',' in v[4] or '*' in v[4] or '<' in v[4]:count['non_biallelic_sequence_allele']+=1;continue
  if v[0].removeprefix('chr') not in set(map(str,range(1,20))):count['non_autosomal']+=1;continue
  fmt=v[8].split(':');idx={x:i for i,x in enumerate(fmt)}
  assert all(x in idx for x in ['GT','GQ','DP'])
  codes=[]
  for i,s in selected:
   t=v[9+i].split(':');gt=t[idx['GT']];q=t[idx['GQ']] if idx['GQ']<len(t) else '.';dp=t[idx['DP']] if idx['DP']<len(t) else '.'
   ok=gt in ['0/0','1/1','0|0','1|1'] and q!='.' and dp!='.' and float(q)>=20 and int(dp)>=10
   if ok:codes.append('2' if gt in ['1/1','1|1'] else '0');by[s]['confident_homozygous']+=1
   else:codes.append('.');by[s]['masked']+=1
  if '.' in codes:count['incomplete_after_GQ20_DP10_homozygous']+=1;continue
  if min(codes.count('0'),codes.count('2'))<5:count['fewer_than_5_strains_one_allele']+=1;continue
  count['eligible_complete_common']+=1;pattern=''.join(codes);complement=pattern.translate(str.maketrans('02','20'));canonical=min(pattern,complement)
  if canonical not in patterns:patterns[canonical]=f'{a.kind}_pattern_{len(patterns)+1}'
  w.writerow([v[0],v[1],v[2],v[3],v[4],patterns[canonical],pattern,'same' if canonical==pattern else 'reversed'])
  if count['total_records']%100000==0:print(dict(count),flush=True)
(out/(a.kind+'_header.vcf')).write_text(''.join(first_header))
with (out/(a.kind+'_sample_order.tsv')).open('w') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['sample','strain']);w.writerows((s,sample_to_strain[s]) for s in order)
with (out/(a.kind+'_patterns.tsv')).open('w') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['pattern_id','canonical_dosages']);w.writerows((id,pattern) for pattern,id in patterns.items())
with (out/(a.kind+'_sample_qc.tsv')).open('w') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['sample','confident_homozygous','masked']);w.writerows((s,by[s]['confident_homozygous'],by[s]['masked']) for s in order)
for path in [Path(a.vcf),Path(a.coverage),Path(__file__)]:
 h=hashlib.sha256()
 with path.open('rb') as f:
  for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
 count[str(path)+'_sha256']=h.hexdigest()
count['unique_genotype_partitions']=len(patterns);count['n_strains']=len(order);count['association_tests_run']=0
(out/(a.kind+'_qc.json')).write_text(json.dumps(dict(count),indent=2)+'\n');print(json.dumps(dict(count)),flush=True)
