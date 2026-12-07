"""Calibrate every observed partition against chromosome-minimum null outcomes.

The probability family includes 19 chromosomes and 18 planned phenotypes. A
numerically supported partition requires the independent precision run and an
upper Monte Carlo bound <=0.05 after family correction. This is not yet a
robustness-qualified or independently replicated disease locus.
"""
from pathlib import Path
import json
import numpy as np,pandas as pd
from scipy.stats import beta

root=Path('work/association/corrected');calibration=Path('work/calibration-corrected')
units=pd.read_csv(calibration/'chromosome_calibration.tsv',sep='\t')
assert len(units)==304 and not units.extend_required.any(),'Complete required precision runs before selection'
frames=[];audit=[]
for unit in units.itertuples():
 folder=root/f'chr{unit.chrom}'/unit.phenotype
 start=1000 if unit.replicates==29999 else 0
 sim=folder/f'null_{start:06d}_{unit.replicates:06d}'
 metadata=json.loads((sim/'summary.json').read_text());assert metadata['blas_coretype']=='Barcelona'
 assert metadata['coordinates'].startswith('whitened')
 minima=pd.read_csv(sim/'minima.tsv',sep='\t');assert len(minima)==unit.replicates
 values=np.sort(minima.min_p.to_numpy());B=len(values)
 tests=pd.read_csv(folder/'scan.assoc.txt',sep='\t');assert len(tests)==metadata['n_partitions']
 k=np.searchsorted(values,tests.p_lrt.to_numpy(),side='right')
 p=np.minimum(1.,342*(k+1)/(B+1))
 upper=np.ones(len(k));mask=k<B;upper[mask]=beta.ppf(.975,k[mask]+1,B-k[mask]);upper=np.minimum(1.,342*upper)
 lower=np.zeros(len(k));mask=k>0;lower[mask]=beta.ppf(.025,k[mask],B-k[mask]+1);lower=np.minimum(1.,342*lower)
 tests=tests.rename(columns={'af':'transformed_marker_mean_div2'}).assign(phenotype=unit.phenotype,chrom=unit.chrom,
   bootstrap_replicates=B,null_exceedances=k,p_calibrated_family=p,mc95_family_low=lower,mc95_family_high=upper,
   calibration_supported=(upper<=.05)&(B==29999))
 tests.to_csv(folder/'calibrated.assoc.tsv.gz',sep='\t',index=False)
 frames.append(tests[tests.calibration_supported])
 audit.append(dict(chrom=unit.chrom,phenotype=unit.phenotype,n_partitions=len(tests),n_calibrated_supported=int(tests.calibration_supported.sum()),replicates=B))
selected=pd.concat(frames,ignore_index=True) if frames else pd.DataFrame()
selected.to_csv(root/'summary/calibrated_candidates.tsv',sep='\t',index=False)
pd.DataFrame(audit).to_csv(calibration/'partition_calibration_audit.tsv',sep='\t',index=False)
print(f'{len(selected)} partitions meet calibrated numerical-support criteria; robustness assessment still required.')
