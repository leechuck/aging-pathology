"""Create an explicit chromosome/phenotype simulation manifest after all scans."""
from pathlib import Path
import pandas as pd
root=Path('work/association/corrected')
g=pd.read_csv('work/phenotypes/phenotype_gates.tsv',sep='\t')
families=sorted(g.loc[(g.sensitivity=='primary')&g.eligible,'phenotype'])
rows=[]
for chrom in range(1,20):
    for family in families:
        folder=root/f'chr{chrom}'/family
        assert (folder/'scan.assoc.txt').is_file() and (folder/'scan.log.txt').is_file()
        rows.append(dict(task=len(rows),chrom=chrom,phenotype=family,folder=str(folder)))
assert len(rows)==19*len(families)
out=Path('work/calibration-corrected');out.mkdir(exist_ok=True)
pd.DataFrame(rows).to_csv(out/'tasks.tsv',sep='\t',index=False)
print(f'{len(rows)} chromosome/phenotype null-calibration tasks')
