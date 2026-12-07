"""Validate complete primary scans and summarize prespecified multiplicity.

Analytical Bonferroni correction covers all chromosome-specific partitions for
each phenotype, then all 18 planned phenotypes, including ineligible slots.
Bootstrap calibration and influence checks remain required before locus claims.
"""
from pathlib import Path
import argparse,json
import numpy as np
import pandas as pd
from scipy.stats import chi2

p=argparse.ArgumentParser();p.add_argument('--root',type=Path,default=Path('work/association/primary'));a=p.parse_args()
gates=pd.read_csv('work/phenotypes/phenotype_gates.tsv',sep='\t');gates=gates[gates.sensitivity=='primary']
assert len(gates)==18
eligible=set(gates.loc[gates.eligible,'phenotype']);frames=[];diagnostics=[]
for chrom in range(1,20):
    counts=pd.read_csv(a.root/f'chr{chrom}/test_counts.tsv',sep='\t')
    assert set(counts.phenotype)==eligible,(chrom,set(counts.phenotype)^eligible)
    for row in counts.itertuples():
        f=a.root/f'chr{chrom}'/row.phenotype/'scan.assoc.txt'
        data=pd.read_csv(f,sep='\t')
        assert len(data)==row.n_partitions and not data.rs.duplicated().any(),str(f)
        assert np.isfinite(data.p_lrt).all() and data.p_lrt.between(0,1).all(),str(f)
        if a.root.name=='corrected':
            data=data.rename(columns={'af':'transformed_marker_mean_div2'})
        data=data.assign(phenotype=row.phenotype,chrom=chrom,n_strains=row.n_strains)
        frames.append(data)
        diagnostics.append(dict(phenotype=row.phenotype,chrom=chrom,n_partitions=len(data),n_strains=row.n_strains,
            min_p=float(data.p_lrt.min()),lambda_median=float(np.median(chi2.isf(data.p_lrt,1))/chi2.ppf(.5,1))))
all_results=pd.concat(frames,ignore_index=True)
n_by=all_results.groupby('phenotype').size()
all_results['p_bonferroni_18']=np.minimum(1,all_results.p_lrt*all_results.phenotype.map(n_by)*18)
out=a.root/'summary';out.mkdir(exist_ok=True)
all_results.to_csv(out/'all_partition_tests.tsv.gz',sep='\t',index=False)
pd.DataFrame(diagnostics).to_csv(out/'chromosome_diagnostics.tsv',sep='\t',index=False)
all_results.loc[all_results.groupby('phenotype').p_lrt.idxmin()].to_csv(out/'phenotype_minima.tsv',sep='\t',index=False)
significant=all_results[all_results.p_bonferroni_18<=.05]
significant.to_csv(out/'analytical_candidates_pending_calibration.tsv',sep='\t',index=False)
summary=dict(planned_families=18,eligible_families=len(eligible),chromosomes=19,total_tests=len(all_results),
             analytical_candidates=len(significant),interpretation='Analytical candidates require null calibration and robustness checks; no discovery status assigned')
(out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary))
