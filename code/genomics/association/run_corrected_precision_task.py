"""Run one prespecified independent precision calibration, selected by manifest row."""
import argparse, subprocess, sys
from pathlib import Path
import pandas as pd
p=argparse.ArgumentParser();p.add_argument('task',type=int);a=p.parse_args()
t=pd.read_csv('work/calibration-corrected/extension_required.tsv',sep='\t')
assert 0<=a.task<len(t)
r=t.iloc[a.task]
assert bool(r.extend_required)
folder=Path('work/association/corrected')/f'chr{int(r.chrom)}'/r.phenotype
subprocess.run([sys.executable,'code/genomics/association/calibrate_corrected.py',str(folder),
 '--replicates','29999','--start','1000'],check=True)
