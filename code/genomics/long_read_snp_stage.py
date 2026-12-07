"""Extract the verified SNP archive, then audit it; intended for a background CPU job."""
from pathlib import Path
import hashlib,json,subprocess,sys
r=Path(sys.argv[1]).resolve();unrar=Path(sys.argv[2]).resolve();archive=r/'code/data/long-read/SNP.rar'
provenance=json.loads(archive.with_name(archive.name+'.provenance.json').read_text());assert provenance['status']=='verified'
h=hashlib.md5()
with archive.open('rb') as f:
 for b in iter(lambda:f.read(8*1024*1024),b''):h.update(b)
assert h.hexdigest()==provenance['md5']
subprocess.run([str(unrar),'x','-o+',str(archive),str(r/'code/data/long-read/extracted')+'/'],check=True)
subprocess.run([sys.executable,str(r/'audit_small_variants.py'),str(r/'code/data/long-read/extracted/SNP/S39/S39.SNP.vcf.gz'),str(r/'long_read_strain_coverage.tsv'),str(r/'code/results/genomics/snp-audit'),'--kind','snps'],check=True)
