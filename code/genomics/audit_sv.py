"""Audit deposited SURVIVOR VCF call semantics; retain candidate records without imputing absence."""
from pathlib import Path
import argparse,collections,csv,gzip,hashlib,json
p=argparse.ArgumentParser();p.add_argument('extracted');p.add_argument('output');a=p.parse_args();root=Path(a.extracted);out=Path(a.output);out.mkdir(parents=True,exist_ok=True)
files=sorted((root/'SV/S39').rglob('*.vcf'));assert len(files)==8,files
summaries=[];candidate=[];sample_rows=[];hashes={}
for path in files:
 h=hashlib.sha256();n=0;counts=collections.Counter();by_sample={};header=[];kept=[]
 with path.open('rb') as f:
  for raw in f:
   h.update(raw);line=raw.decode().rstrip('\n')
   if line.startswith('#'):
    header.append(line)
    if line.startswith('#CHROM'):
     samples=line.split('\t')[9:];assert len(samples)==39;by_sample={s:collections.Counter() for s in samples}
    continue
   v=line.split('\t');assert len(v)==48,(path,n,len(v));n+=1;fmt=v[8].split(':');gti=fmt.index('GT');gts=[t.split(':')[gti] for t in v[9:]]
   counts.update(gts)
   for s,gt in zip(samples,gts):by_sample[s][gt]+=1
   if v[0]=='chr11' and int(v[1])<=120655245:
    info=dict(t.split('=',1) for t in v[7].split(';') if '=' in t)
    if int(info.get('END',v[1]))>=120653620:
     kept.append(line)
     for s,gt in zip(samples,gts):
      candidate.append(dict(file=str(path.relative_to(root)),chrom=v[0],position=v[1],end=info.get('END'),svlen=info.get('SVLEN'),svtype=info.get('SVTYPE'),variant_id=v[2],sample=s,GT=gt,interpretation='reported_alt_call' if gt in ['1/1','0/1','1/0','1|1','0|1','1|0'] else 'reported_reference_call' if gt in ['0/0','0|0'] else 'not_called_not_confirmed_absent'))
 hashes[str(path.relative_to(root))]=h.hexdigest()
 summaries.append(dict(file=str(path.relative_to(root)),variants=n,samples=len(samples),genotype_counts=json.dumps(dict(counts),sort_keys=True),reference_calls=counts['0/0']+counts['0|0'],missing_calls=counts['./.']+counts['.|.']))
 for s,c in by_sample.items():sample_rows.append(dict(file=str(path.relative_to(root)),sample=s,**dict(reference_calls=c['0/0']+c['0|0'],missing_calls=c['./.']+c['.|.'],alt_calls=sum(v for k,v in c.items() if k not in ['0/0','0|0','./.','.|.']))))
 if kept:
  dest=out/(path.stem+'.Hmga1b.vcf.gz')
  # Stable gzip header for deterministic replay.
  with dest.open('wb') as f:
   with gzip.GzipFile(filename='',fileobj=f,mode='wb',mtime=0) as z:z.write(('\n'.join(header+kept)+'\n').encode())
 print(path.name,n,dict(counts),flush=True)
def write(rows,name):
 assert rows
 with (out/name).open('w') as f:w=csv.DictWriter(f,fieldnames=rows[0].keys(),delimiter='\t');w.writeheader();w.writerows(rows)
write(summaries,'sv_call_semantics.tsv');write(sample_rows,'sv_sample_call_counts.tsv');write(candidate,'Hmga1b_deletion_calls.tsv')
(out/'sv_audit_provenance.json').write_text(json.dumps(dict(source_doi='10.5281/zenodo.15284878',extracted_sha256=hashes,script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),assembly='GRCm39',candidate_interval='chr11:120653620-120655245',missing_is_reference=False),indent=2)+'\n')
