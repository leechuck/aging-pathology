"""Collect complete chromosome-wise parametric bootstrap calibration.

A corrected Monte Carlo probability is not a discovery label. Its uncertainty,
model assumptions and selected-signal robustness remain part of interpretation.
"""
from pathlib import Path
import json,hashlib
import pandas as pd

manifest=pd.read_csv('work/calibration-corrected/tasks.tsv',sep='\t');rows=[]
for task in manifest.itertuples():
    folder=Path(task.folder);candidates=[]
    for f in folder.glob('null_*/summary.json'):
        s=json.loads(f.read_text())
        if (s['start']==0 and s['replicates']==999) or (s['start']==1000 and s['replicates']==29999):candidates.append((s['replicates'],f,s))
    assert candidates,f'Missing full calibration: {folder}'
    _,f,s=max(candidates,key=lambda x:x[0])
    assert s['coordinates'].startswith('whitened') and s['blas_coretype']=='Barcelona'
    for name,digest in s['input_sha256'].items():
        assert hashlib.sha256((folder/name).read_bytes()).hexdigest()==digest,(folder,name)
    for name,digest in s['source_sha256'].items():
        assert hashlib.sha256((Path(__file__).resolve().parent/name).read_bytes()).hexdigest()==digest,name
    minima=pd.read_csv(f.parent/'minima.tsv',sep='\t')
    assert len(minima)==s['replicates'] and set(minima.replicate)==set(range(s['start'],s['start']+s['replicates']))
    assert int((minima.min_p<=s['observed_min_p']).sum())==s['exceedances']
    rows.append(dict(phenotype=task.phenotype,chrom=task.chrom,replicates=s['replicates'],
        observed_min_p=s['observed_min_p'],exceedances=s['exceedances'],chromosome_p=s['bootstrap_p'],
        family_p=s['family_p'],family_mc95_low=min(1.,342*s['mc_95_low']),
        family_mc95_high=min(1.,342*s['mc_95_high']),
        extend_required=(s['replicates']<29999 and 342*s['mc_95_low']<=.05),
        elapsed_seconds=s['elapsed_seconds']))
out=Path('work/calibration-corrected');r=pd.DataFrame(rows)
assert len(r)==len(manifest)
r.to_csv(out/'chromosome_calibration.tsv',sep='\t',index=False)
r[r.extend_required].to_csv(out/'extension_required.tsv',sep='\t',index=False)
print(r.groupby('phenotype').agg(min_family_p=('family_p','min'),extend_units=('extend_required','sum')).to_string())
