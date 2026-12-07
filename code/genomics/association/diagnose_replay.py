from pathlib import Path
import numpy as np,pandas as pd,json
p=Path('work/replay-pilot');rows=[]
for f in p.glob('outputs/chr*/*/replay.assoc.txt'):
 rel=f.relative_to(p/'outputs');original=p/'inputs'/rel.parent/'expected.assoc.txt'
 a=pd.read_csv(original,sep='\t');b=pd.read_csv(f,sep='\t');assert a.rs.equals(b.rs)
 for col in a.select_dtypes(include='number'):
  x=a[col].to_numpy();y=b[col].to_numpy();d=np.abs(x-y)
  mismatch=np.isfinite(x)!=np.isfinite(y)
  if mismatch.any():print('NONFINITE_MISMATCH',str(rel.parent),col,a.loc[mismatch,'rs'].tolist(),x[mismatch].tolist(),y[mismatch].tolist(),flush=True)
  i=int(np.nanargmax(d));rows.append(dict(model=str(rel.parent),column=col,max_abs=float(np.nanmax(d)),max_rel=float(np.nanmax(d/np.maximum(abs(x),1e-12))),row=int(i),original=float(x[i]),replay=float(y[i])))
print(json.dumps(rows,indent=2));(p/'difference_diagnostics.json').write_text(json.dumps(rows,indent=2)+'\n')
