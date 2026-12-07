"""Build standalone source/results archive; no publication or manuscript mutation."""
from pathlib import Path
import zipfile,hashlib,json
R=Path(__file__).resolve().parents[3];out=R/'reproducibility';out.mkdir(exist_ok=True)
files=[]
for folder in ['code/data','code/reanalysis','code/results/extensions','code/vendor/Rlib','literature/paul-list']:
 files.extend(f for f in (R/folder).rglob('*') if 'genomics' not in f.relative_to(R).parts and f.is_file() and '__pycache__' not in f.parts and '__MACOSX' not in f.parts and f.suffix!='.pyc' and f.name!='SOURCE.json')
for name in ['code/results/reanalysis/kinship_matrix.tsv','code/results/reanalysis/environment.json','review/EXTENSION_ANALYSIS_REPORT.md','review/PAUL_LITERATURE_RQ_EXTENSIONS.md','review/EXTENSION_REPRODUCIBILITY.md','review/upstream/PAMT.owl']:
 if (R/name).exists():files.append(R/name)
for folder in ['literature/paul-list/notes']:
 files.extend((R/folder).glob('*.md'))
# Preserve computational source provenance after adding documentation and packaging tools.
p=R/'code/results/extensions/provenance.json';v=json.loads(p.read_text());v['input_sha256'].update({str(f.relative_to(R)):hashlib.sha256(f.read_bytes()).hexdigest() for f in (R/'code/reanalysis/extensions').glob('*') if f.is_file()});p.write_text(json.dumps(v,indent=2))
manifest={str(f.relative_to(R)):hashlib.sha256(f.read_bytes()).hexdigest() for f in sorted(set(files))}
target=out/'aging-extensions.zip'
with zipfile.ZipFile(target,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
 for f in sorted(set(files)):z.write(f,str(f.relative_to(R)))
 z.writestr('EXTENSION_MANIFEST.json',json.dumps(manifest,indent=2,sort_keys=True)+'\n')
(out/'aging-extensions.sha256').write_text(hashlib.sha256(target.read_bytes()).hexdigest()+'  aging-extensions.zip\n')
print(f'Archived {len(manifest)} payload files; {target.stat().st_size/1e6:.2f} MB.')
