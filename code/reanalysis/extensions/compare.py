"""Compare scientific tables in an original and isolated replay root."""
from pathlib import Path
import sys,json
import pandas as pd,numpy as np
A,B=map(Path,sys.argv[1:]);files=sorted((A/'code/results/extensions').glob('*.tsv'));checks=[]
for f in files:
 g=B/'code/results/extensions'/f.name;a=pd.read_csv(f,sep='\t');b=pd.read_csv(g,sep='\t');assert a.shape==b.shape and list(a)==list(b),f.name
 for c in a:
  assert a[c].isna().equals(b[c].isna()),(f.name,c,'missingness')
  if pd.api.types.is_numeric_dtype(a[c]):assert np.allclose(a[c],b[c],rtol=1e-10,atol=1e-10,equal_nan=True),(f.name,c,'numeric')
  else:assert a[c].fillna('').equals(b[c].fillna('')),(f.name,c,'string')
 checks.append(f.name)
print(f'Clean-workspace replay matched all {len(checks)} scientific tables (numeric tolerance 1e-10).')
(A/'code/results/extensions/replay_verification.json').write_text(json.dumps({'matched_tables':checks,'numeric_tolerance':1e-10,'environment':'same recorded installed Python/R; isolated workspace; no input redownload'},indent=2))
