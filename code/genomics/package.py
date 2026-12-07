"""Archive acquisition recipes and metadata, never live bulk downloads."""
from pathlib import Path
import json,hashlib,zipfile
r=Path(__file__).resolve().parents[2]
files=[p for p in (r/'code/genomics').glob('*') if p.is_file()]+list((r/'code/data/genomics/metadata').glob('*'))+list((r/'literature/genetics').glob('*'))
files += [r/p for p in ['review/GENOME_ACQUISITION_REPORT.md','code/data/genomics/Abcc6.snps.vcf.gz','code/results/genomics/downloader_validation.txt']]
files=sorted(set(f for f in files if f.is_file()))
manifest={str(f.relative_to(r)):hashlib.sha256(f.read_bytes()).hexdigest() for f in files}
out=r/'reproducibility/genome-acquisition.zip'
with zipfile.ZipFile(out,'w',zipfile.ZIP_DEFLATED) as z:
 for f in files:z.write(f,str(f.relative_to(r)))
 z.writestr('GENOME_ACQUISITION_MANIFEST.json',json.dumps(manifest,indent=2)+'\n')
with zipfile.ZipFile(out) as z:
 assert z.testzip() is None
 for name,h in manifest.items():assert hashlib.sha256(z.read(name)).hexdigest()==h
out.with_suffix('.sha256').write_text(hashlib.sha256(out.read_bytes()).hexdigest()+'  '+out.name+'\n')
print(len(files),'files;',out.stat().st_size,'bytes; all payload hashes verified')
