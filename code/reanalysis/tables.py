"""Regenerate the two manuscript tables from analysis outputs."""
from pathlib import Path
import pandas as pd
P=Path(__file__).resolve().parents[2];O=P/'code/results/reanalysis';T=P/'paper/tables'
m=pd.read_csv(O/'mice.tsv',sep='\t')
s=r'''\begin{table}[p]
\caption{Analysis population by sampling cohort. Ages are the observed range in days. Terminal denotes the longitudinal arm examined at moribundity.}\label{tab:cohorts}
\centering
\begin{tabular}{lrrrr}
\toprule
Cohort & Female & Male & Total & Age range (days)\\
\midrule
'''
for co in ['6M','12M','20M','LONG']:
 d=m[m.cohort==co];s+=f"{('Terminal' if co=='LONG' else co)} & {sum(d.sex=='F')} & {sum(d.sex=='M')} & {len(d)} & {d.age_days.min()}--{d.age_days.max()}"+r'\\'+'\n'
s+=r'\bottomrule'+'\n'+r'\end{tabular}'+'\n'+r'\end{table}'+'\n';(T/'table1.tex').write_text(s)
b=pd.read_csv(O/'burden_models.tsv',sep='\t').query('model=="adjusted"').set_index('outcome');bb=pd.read_csv(O/'burden_bounds.tsv',sep='\t')
s=r'''\begin{table}[p]
\caption{Adjusted age contrasts for whole-mouse pathology summaries. Contrasts compare the 20-month with the 12-month cohort, adjusting for strain, sex and collection year. Confidence intervals use HC3 standard errors. Burden uses the supplied fixed scale. Missing-grade bounds describe the range of the adjusted coefficient permitted by unrecorded grades and are distinct from sampling confidence intervals.}\label{tab:endpoints}
\centering
\begin{tabular}{lrr}
\toprule
Outcome & Difference & 95\% confidence interval\\
\midrule
'''
for key,label,fmt in [('n_pairs','Distinct lesion--site pairs','.2f'),('n_recorded_sites','Sites with diagnoses','.2f'),('contrib_observed','Scored burden contribution','.3f'),('distinct_pair_observed','Distinct-pair scored contribution','.3f')]:
 r=b.loc[key];s+=f'{label} & {r.difference:{fmt}} & {r.low:{fmt}} to {r.high:{fmt}}'+r'\\'+'\n'
s+=r'\midrule'+'\n'+f"Missing-grade coefficient bounds & \\multicolumn{{2}}{{c}}{{{bb.estimate.iloc[0]:.3f} to {bb.estimate.iloc[1]:.3f}}}"+r'\\'+'\n'+r'\bottomrule'+'\n'+r'\end{tabular}'+'\n'+r'\end{table}'+'\n';(T/'table2.tex').write_text(s)
m.groupby(['strain','sex','cohort']).agg(mice=('mouse','size'),age_min_days=('age_days','min'),age_max_days=('age_days','max')).to_csv(O/'strain_summary.tsv',sep='\t')
print('Regenerated both manuscript tables and strain summary.')
