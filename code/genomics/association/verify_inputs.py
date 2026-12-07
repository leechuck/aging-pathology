"""Rehash migrated genomes on an allocated IBEX node before analysis."""
from pathlib import Path
import hashlib,json
r=Path.cwd();checks=[]
def verify(p,expected):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
 assert h.hexdigest()==expected,str(p)
 checks.append(dict(file=str(p.relative_to(r)),sha256=expected,bytes=p.stat().st_size));print('Verified',p.name,flush=True)
for p in (r/'code/data/genomics').glob('*.provenance.json'):
 j=json.loads(p.read_text())
 if j.get('status')=='verified':verify(p.with_name(p.name.removesuffix('.provenance.json')),j['sha256'])
for kind,sub in [('snps','SNP'),('indels','INDEL')]:
 j=json.loads((r/f'code/results/genomics/{"snp" if kind=="snps" else "indel"}-audit/{kind}_qc.json').read_text())
 suffix=f'{sub}/S39/S39.{sub}.vcf.gz_sha256';matches=[v for k,v in j.items() if k.endswith(suffix)];assert len(matches)==1
 verify(r/f'code/data/long-read/extracted/{sub}/S39/S39.{sub}.vcf.gz',matches[0])
(r/'environment').mkdir(exist_ok=True);(r/'environment/verified_inputs.json').write_text(json.dumps(checks,indent=2)+'\n')
print('All migrated genome inputs verified',len(checks),flush=True)
