"""Verify archive hashes, extract, and verify every archived file. Python stdlib only.
Usage: python3 reproducibility/verify_extract.py /path/to/empty/destination
"""
from pathlib import Path
import hashlib,json,sys,zipfile
here=Path(__file__).resolve().parent
dest=Path(sys.argv[1]).resolve()
if dest.exists() and any(dest.iterdir()):raise SystemExit('Destination must be empty')
dest.mkdir(parents=True,exist_ok=True)
count=0
for line in (here/'SHA256SUMS').read_text().splitlines():
 expected,name=line.split();f=here/name
 assert hashlib.sha256(f.read_bytes()).hexdigest()==expected, name
 with zipfile.ZipFile(f) as z:
  assert z.testzip() is None,name
  for entry in z.namelist():
   assert (dest/entry).resolve().is_relative_to(dest),entry
  z.extractall(dest)
  # zipfile extraction does not preserve executable bits.
  for info in z.infolist():
   mode=(info.external_attr>>16)&0o777
   if mode and not info.is_dir():(dest/info.filename).chmod(mode)
 for mf in dest.glob('MANIFEST-*.json'):
  for path,digest in json.loads(mf.read_text()).items():
   assert hashlib.sha256((dest/path).read_bytes()).hexdigest()==digest,path
 count+=len(z.namelist())-1
print(f'Verified and extracted {count} files to {dest}')
