"""Run one manifest-selected calibration unit in a Slurm array."""
import argparse,subprocess,sys
import pandas as pd
p=argparse.ArgumentParser();p.add_argument('task',type=int);p.add_argument('--replicates',type=int,default=999);a=p.parse_args()
t=pd.read_csv('work/calibration-corrected/tasks.tsv',sep='\t');row=t.loc[t.task==a.task];assert len(row)==1
subprocess.run([sys.executable,'code/genomics/association/calibrate_corrected.py',row.iloc[0].folder,'--replicates',str(a.replicates)],check=True)
