import argparse,subprocess,sys
import pandas as pd
p=argparse.ArgumentParser();p.add_argument('task',type=int);a=p.parse_args()
g=pd.read_csv('work/phenotypes/phenotype_gates.tsv',sep='\t');families=sorted(g.loc[(g.sensitivity=='primary')&g.eligible,'phenotype'])
assert 0<=a.task<len(families)
subprocess.run([sys.executable,'code/genomics/association/check_influence_corrected.py','--family',families[a.task]],check=True)
