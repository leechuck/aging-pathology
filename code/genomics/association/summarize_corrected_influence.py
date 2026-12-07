"""Summarize conditional robustness checks without treating them as discovery tests."""
from pathlib import Path
import pandas as pd,numpy as np,json
root=Path('work/influence-corrected');gates=pd.read_csv('work/phenotypes/phenotype_gates.tsv',sep='\t');families=sorted(gates.loc[(gates.sensitivity=='primary')&gates.eligible,'phenotype'])
frames=[]
for family in families:
 f=root/f'{family}.tsv';assert f.exists(),f
 frames.append(pd.read_csv(f,sep='\t'))
allrows=pd.concat(frames,ignore_index=True);allrows.to_csv(root/'all_checks.tsv',sep='\t',index=False)
summary_root=Path('work/association/corrected/summary')
candidates=pd.read_csv(summary_root/'analytical_candidates_pending_calibration.tsv',sep='\t')
calibrated=summary_root/'calibrated_candidates.tsv'
if calibrated.exists():
 candidates=pd.concat([candidates,pd.read_csv(calibrated,sep='\t')],ignore_index=True).drop_duplicates(['phenotype','chrom','rs'])
rows=[]
for c in candidates.itertuples():
 t=allrows[(allrows.phenotype==c.phenotype)&(allrows.chrom==c.chrom)&(allrows.rs==c.rs)]
 baseline=t[t['mode']==0];assert len(baseline)==1 and baseline.iloc[0].status=='ok'
 loo=t[t.omitted.notna()];ok=loo[(loo.status=='ok')&np.isfinite(loo.beta)]
 sensitivity=t[(t.omitted.isna())&(t['mode']!=0)]
 rows.append(dict(phenotype=c.phenotype,chrom=c.chrom,pattern=c.rs,baseline_beta=c.beta,
   n_loo=len(loo),n_loo_valid=len(ok),n_loo_same_sign=int((np.sign(ok.beta)==np.sign(c.beta)).sum()),
   loo_beta_min=float(ok.beta.min()),loo_beta_max=float(ok.beta.max()),loo_p_max=float(ok.p_lrt.max()),
   n_sensitivity=len(sensitivity),n_sensitivity_ok=int((sensitivity.status=='ok').sum())))
summary=pd.DataFrame(rows,columns=['phenotype','chrom','pattern','baseline_beta','n_loo','n_loo_valid','n_loo_same_sign','loo_beta_min','loo_beta_max','loo_p_max','n_sensitivity','n_sensitivity_ok']);summary.to_csv(root/'candidate_robustness.tsv',sep='\t',index=False)
allrows[allrows.status!='ok'].to_csv(root/'nonestimable_checks.tsv',sep='\t',index=False)
print(summary.to_string(index=False));print('Non-estimable/failed checks:',int((allrows.status!='ok').sum()))
