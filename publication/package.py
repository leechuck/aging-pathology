"""Build the Overleaf research archive from the unpacked project. Python stdlib only."""
from pathlib import Path
import hashlib,json,zipfile,shutil
root=Path(__file__).resolve().parents[1]
out=root/'reproducibility';out.mkdir(exist_ok=True)
groups={'sources':[], 'results':[], 'literature-history':[]}
# Paul's complete reading list is already published in the standalone extension archive.
# Omit only byte-identical duplicates; retain any new or unarchived files.
extension=zipfile.ZipFile(out/'aging-extensions.zip') if (out/'aging-extensions.zip').exists() else None
extension_names=set(extension.namelist()) if extension else set()
for folder in ['code','paper','review','literature']:
 for f in sorted((root/folder).rglob('*')):
  rel=f.relative_to(root)
  if not f.is_file() or any(v in rel.parts for v in ['.git','__pycache__']):continue
  if f.suffix in ['.pyc','.aux','.blg','.out'] or (folder=='paper' and f.suffix=='.log'):continue
  if str(rel).startswith('literature/paul-list/') and str(rel) in extension_names and hashlib.sha256(extension.read(str(rel))).digest()==hashlib.sha256(f.read_bytes()).digest():continue
  if str(rel).startswith(('code/data/genomics/','code/genomics/','code/results/genomics/')):continue # Separate genome acquisition archive; never embed live bulk downloads.
  if str(rel).startswith('code/results/reanalysis/'): group='results'
  elif folder=='literature' or str(rel).startswith(('code/results/','code/scripts/','review/original','code/ora_catalogue_deposit')):group='literature-history'
  else:group='sources'
  groups[group].append(f)
for name,files in groups.items():
 manifest={str(f.relative_to(root)):hashlib.sha256(f.read_bytes()).hexdigest() for f in files}
 with zipfile.ZipFile(out/(name+'.zip'),'w',zipfile.ZIP_DEFLATED,compresslevel=9) as z:
  for f in files:z.write(f,str(f.relative_to(root)))
  z.writestr('MANIFEST-'+name+'.json',json.dumps(manifest,indent=2,sort_keys=True)+'\n')
 print(name,len(files),'files',round((out/(name+'.zip')).stat().st_size/1e6,2),'MB',flush=True)
(out/'SHA256SUMS').write_text(''.join(hashlib.sha256(f.read_bytes()).hexdigest()+'  '+f.name+'\n' for f in [out/(name+'.zip') for name in sorted(groups)]))
# Editable Overleaf manuscript mirrors the archived paper sources.
for sub in ['sections','tables','figures']:
 dest=root/sub
 if dest.exists():shutil.rmtree(dest)
 shutil.copytree(root/'paper'/sub,dest)
for name in ['main.tex','refs.bib','reanalysis-refs.bib','sn-jnl.cls','sn-basic.bst']:
 shutil.copy2(root/'paper'/name,root/name)
