"""Standalone candidate replay inputs and outputs; original upstream workflow is separately archived."""
from pathlib import Path
import hashlib,json,zipfile
r=Path(__file__).resolve().parents[2]
files=[]
for folder in ['code/genomics','code/data/genomics/metadata','code/results/genomics','literature/genetics']:
 files.extend(p for p in (r/folder).rglob('*') if p.is_file() and '__pycache__' not in p.parts and p.suffix not in ['.log','.pyc'])
for name in ['code/data/genomics/Abcc6.snps.vcf.gz','code/results/extensions/endpoints.tsv','code/results/extensions/endpoint_mapping.tsv','code/results/reanalysis/mice.tsv','code/results/reanalysis/diagnoses.tsv','code/results/reanalysis/labels.tsv','code/data/hierarchy_mpath_term2term.txt','review/GENETIC_CANDIDATE_RESULTS.md','review/GENOME_ACQUISITION_REPORT.md','review/GENETIC_REPRODUCIBILITY.md']:
 p=r/name
 if p.exists():files.append(p)
# Reuse the previously recorded software lock and runtime details.
files.extend(p for p in (r/'code/reanalysis').rglob('*lock*') if p.is_file())
for name in ['code/results/reanalysis/environment.json','code/results/extensions/provenance.json']:
 if (r/name).exists():files.append(r/name)
files=sorted(set(files));manifest={str(p.relative_to(r)):hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
out=r/'reproducibility/genetic-candidates.zip'
with zipfile.ZipFile(out,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
 for p in files:z.write(p,str(p.relative_to(r)))
 z.writestr('GENETIC_CANDIDATES_MANIFEST.json',json.dumps(manifest,indent=2)+'\n')
with zipfile.ZipFile(out) as z:
 assert z.testzip() is None
 for name,h in manifest.items():assert hashlib.sha256(z.read(name)).hexdigest()==h
out.with_suffix('.sha256').write_text(hashlib.sha256(out.read_bytes()).hexdigest()+'  '+out.name+'\n')
print('Candidate archive:',len(files),'payload files; all hashes verified.')
