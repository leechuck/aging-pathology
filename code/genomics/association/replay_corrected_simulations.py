"""Replay first, middle and last draw of every final calibration unit.

This tests all phenotype/chromosome seeds and production input sets, including
precision runs, without claiming to rerun every draw. Run on a compute node.
"""
from pathlib import Path
import argparse,hashlib,json,shutil,subprocess,sys
import numpy as np,pandas as pd
p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);a=p.parse_args()
out=a.out;out.mkdir(parents=True,exist_ok=True)
units=pd.read_csv('work/calibration-corrected/chromosome_calibration.tsv',sep='\t')
assert len(units)==304 and not units.extend_required.any()
checks=[]
for unit in units.itertuples():
 src=Path('work/association/corrected')/f'chr{unit.chrom}'/unit.phenotype
 start=1000 if unit.replicates==29999 else 0
 production=src/f'null_{start:06d}_{unit.replicates:06d}'
 metadata=json.loads((production/'summary.json').read_text())
 source_root=Path(__file__).resolve().parent
 for name,digest in metadata['source_sha256'].items():
  assert hashlib.sha256((source_root/name).read_bytes()).hexdigest()==digest
 dst=out/'corrected'/f'chr{unit.chrom}'/unit.phenotype;dst.mkdir(parents=True,exist_ok=True)
 for name,digest in metadata['input_sha256'].items():
  assert hashlib.sha256((src/name).read_bytes()).hexdigest()==digest
  shutil.copy2(src/name,dst/name)
 expected=pd.read_csv(production/'minima.tsv',sep='\t').set_index('replicate')
 for replicate in sorted({start,start+unit.replicates//2,start+unit.replicates-1}):
  cmd=[sys.executable,str(source_root/'calibrate_corrected.py'),str(dst),
       '--replicates','1','--start',str(replicate),'--seed',str(metadata['seed'])]
  with (dst/f'replay_{replicate}.log').open('w') as log:
   subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=True)
  actual=pd.read_csv(dst/f'null_{replicate:06d}_000001/minima.tsv',sep='\t').iloc[0]
  row=expected.loc[replicate]
  match=bool(np.isclose(actual.min_p,row.min_p,rtol=1e-6,atol=1e-12))
  checks.append(dict(chrom=int(unit.chrom),phenotype=unit.phenotype,replicate=int(replicate),
    expected_min_p=float(row.min_p),actual_min_p=float(actual.min_p),passed=match))
  assert match,checks[-1]
 (out/'checks.tsv').write_text(pd.DataFrame(checks).to_csv(sep='\t',index=False))
summary=dict(passed=all(c['passed'] for c in checks),units=len(units),replicates_checked=len(checks),
 scope='First, middle and last draw of every final unit; not every production draw',rtol=1e-6,atol=1e-12)
(out/'validation.json').write_text(json.dumps(summary,indent=2)+'\n');print(summary)
