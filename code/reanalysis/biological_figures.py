"""Biological manuscript displays from the archived model outputs; no model refitting."""
from pathlib import Path
import json, textwrap
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
P=Path(__file__).resolve().parents[2];O=P/'code/results/reanalysis';F=P/'paper/figures/reanalysis'
plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'savefig.bbox':'tight'})
blue='#245b78'; orange='#b66b2d'; purple='#79576d'
def read(name):return pd.read_csv(O/name,sep='\t')
def save(fig,name):
 fig.savefig(F/(name+'.pdf'));fig.savefig(F/(name+'.png'),dpi=180);plt.close(fig)
def wrap(s,n=36):return '\n'.join(textwrap.wrap(s,n))
# Study overview: sampling arms remain distinct; survival is a separate cohort.
m=read('mice.tsv'); counts=m.cohort.value_counts()
fig,ax=plt.subplots(figsize=(9,6.6));ax.set(xlim=(0,12),ylim=(0,8));ax.axis('off')
def box(x,y,w,h,title,body,color=blue):
 ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.07,rounding_size=0.12',fc='#f4f7f8',ec=color,lw=1.2))
 ax.text(x+w/2,y+h-.23,title,ha='center',va='top',weight='bold',color=color,fontsize=10)
 ax.text(x+w/2,y+h/2-.16,body,ha='center',va='center',fontsize=9,linespacing=1.5)
def arrow(start,end):ax.add_patch(FancyArrowPatch(start,end,arrowstyle='-|>',mutation_scale=12,color='#63737c',lw=1))
box(.3,6.55,11.4,1.15,'Spontaneous pathology in ageing inbred mice',f'{len(m):,} mice · {m.strain.nunique()} strains · females and males · systematic necropsy')
box(.3,4.6,3.55,1.35,'Fixed-age examinations',f'12 months: {counts["12M"]:,} mice\n20 months: {counts["20M"]:,} mice',blue)
box(4.2,4.6,3.55,1.35,'Terminal examinations',f'{counts["LONG"]:,} mice at moribundity\nAnalysed separately by sex',purple)
box(8.1,4.6,3.55,1.35,'Early-age reference',f'6 months: {counts["6M"]:,} mice\nFour strains; descriptive only','#697963')
for x in [2.08,5.98,9.88]:arrow((x,6.55),(x,5.95))
box(.3,2.4,7.45,1.45,'Mouse-level pathology','Lesion type + anatomical site + available grade\nOccurrence · distinct lesions · scored burden · co-occurrence')
arrow((2.08,4.6),(2.08,3.85));arrow((5.98,4.6),(5.98,3.85))
box(8.1,2.4,3.55,1.45,'Independent comparisons','Markers: 28 exact-name strains\nSurvival: 25 linked strains',orange)
box(.3,.15,2.65,1.3,'Ageing','Lesion accumulation\nand organ involvement')
box(3.2,.15,2.65,1.3,'Strain','Disease spectrum\nand genetic similarity')
box(6.1,.15,2.65,1.3,'Co-occurrence','Lesion combinations\nwithin individual mice')
box(9,.15,2.65,1.3,'Longevity','Strain lifespan\nand held-out prediction')
for x in [1.63,4.53,7.43]:arrow((x,2.4),(x,1.45))
arrow((7.7,2.4),(9.7,1.45));arrow((10.33,2.4),(10.33,1.45));arrow((8.1,3.1),(7.78,3.1))
save(fig,'overview')
# Age figure: distinct lesions/sites, selected disease contrasts, and burden bounds.
a=read('age_models_anatomical.tsv');fam=read('test_family.tsv').set_index('term');selection=json.loads((O/'figure_selection.json').read_text());terms=selection['age_terms'][:8]
scope=read('anatomical_scope.tsv').set_index('term').sex_scope
fig=plt.figure(figsize=(10,8.1),layout='constrained');gs=fig.add_gridspec(2,2,width_ratios=[1,1.8],hspace=.12,wspace=.10)
ax=fig.add_subplot(gs[0,0]);b=read('burden_models.tsv');b=b[b.model=='adjusted'].set_index('outcome')
for y,key in enumerate(['n_pairs','n_recorded_sites']):
 z=b.loc[key];ax.errorbar(z.difference,y,xerr=[[z.difference-z.low],[z.high-z.difference]],fmt='o',color=blue,capsize=3)
ax.set_yticks([0,1],['Distinct lesion–site pairs','Sites with diagnoses']);ax.invert_yaxis();ax.axvline(0,color='.6',lw=.8);ax.set_xlim(-.3,6);ax.set_ylim(1.7,-.7);ax.set_xlabel('Adjusted increase per mouse\n20 months minus 12 months');ax.set_title('A  Extent of pathology',loc='left',weight='bold')
ax=fig.add_subplot(gs[:,1]);ys=np.arange(len(terms))
for j,(model,title,color) in enumerate([('plus_year','Adjusted for strain, sex and year',blue),('year7_only','Common collection year',orange)]):
 q=a[a.model==model].set_index('term').reindex(terms)
 ax.errorbar(q.risk_difference*100,ys+(j-.5)*.24,xerr=np.vstack([(q.risk_difference-q.rd_low)*100,(q.rd_high-q.risk_difference)*100]),fmt='o',ms=4,capsize=2,color=color,label=title)
labels=[wrap(fam.loc[t,'label']+({'M':' (males)','F':' (females)'}.get(scope[t],'')),37) for t in terms]
ax.set_yticks(ys,labels,fontsize=10);ax.invert_yaxis();ax.axvline(0,color='.6',lw=.8);ax.set_xlabel('20-month minus 12-month prevalence\n(percentage points)');ax.set_title('B  Specific lesions',loc='left',weight='bold',pad=58);ax.legend(frameon=False,fontsize=10,loc='lower center',bbox_to_anchor=(.5,1.005))
ax=fig.add_subplot(gs[1,0]);z=b.loc['contrib_observed'];bounds=read('burden_bounds.tsv').set_index('bound').estimate
ax.errorbar(z.difference,0,xerr=[[z.difference-z.low],[z.high-z.difference]],fmt='o',color=blue,capsize=4)
ax.plot([bounds['lower'],bounds['upper']],[1,1],color=purple,lw=4,solid_capstyle='butt');ax.plot([bounds['lower'],bounds['upper']],[1,1],'|',color=purple,ms=12)
ax.set_yticks([0,1],['Scored contribution\n95% confidence interval','All permitted grades\nIdentification bounds'],fontsize=10);ax.set_ylim(1.6,-.6);ax.axvline(0,color='.6',lw=.8);ax.set_xlabel('Adjusted burden difference\n(supplied scale)');ax.set_title('C  Severity-weighted burden',loc='left',weight='bold')
save(fig,'age')
# Strain figure: concrete enrichment examples and two complementary summaries.
e=read('enrichment.tsv');examples=[('F','12M','KK/HlJ','mineralisation affects vibrissa'),('M','12M','KK/HlJ','mineralisation affects vibrissa'),('F','12M','SJL/J','fatty infiltration affects skeletal muscle'),('F','12M','A/J','fatty infiltration affects skeletal muscle'),('F','12M','NON/ShiLtJ','ectasia affects renal tubule'),('F','20M','NON/ShiLtJ','ectasia affects renal tubule'),('M','20M','C57BR/cdJ','chronic inflammation affects small intestine')]
rows=[]
for sex,co,st,label in examples:
 q=e[(e.ontology=='PAMT')&(e.sex==sex)&(e.cohort==co)&(e.strain==st)&(e.label==label)]
 assert len(q)==1,(st,label)
 rows.append(q.iloc[0])
ex=pd.DataFrame(rows);ex.to_csv(O/'figure_strain_examples.tsv',sep='\t',index=False)
fig=plt.figure(figsize=(9,9),layout='constrained');gs=fig.add_gridspec(2,2,height_ratios=[1.6,1],hspace=.12)
ax=fig.add_subplot(gs[0,:]);ys=np.arange(len(ex))
ax.barh(ys-.17,ex.prevalence*100,height=.30,color=blue,label='Named strain');ax.barh(ys+.17,ex.other_prevalence*100,height=.30,color='#c4ccd1',label='Other strains')
ax.set_yticks(ys,[f'{r.strain}, {r.sex} {r.cohort}\n'+{'mineralisation affects vibrissa':'Vibrissal mineralisation','fatty infiltration affects skeletal muscle':'Skeletal-muscle fatty infiltration','ectasia affects renal tubule':'Renal-tubule ectasia','chronic inflammation affects small intestine':'Chronic small-intestinal inflammation'}[r.label] for r in ex.itertuples()],fontsize=10);ax.set_ylim(len(ex)+.4,-.7);ax.set_xlim(0,117);ax.set_xlabel('Mice with the lesion (%)');ax.set_title('A  Organ-specific strain differences',loc='left',weight='bold');ax.legend(frameon=False,fontsize=10,loc='lower right')
for y,r in enumerate(ex.itertuples()):ax.text(r.prevalence*100+1,y-.17,f'{r.affected}/{r.n}',va='center',fontsize=10)
pr=read('profiles.tsv');cells=['F.12M','M.12M','F.20M','M.20M','F.LONG','M.LONG'];names=['F12','M12','F20','M20','F terminal','M terminal'];ax=fig.add_subplot(gs[1,0])
for metric,title,color in [('original','Jaccard',blue),('sqrt','Square-root Jaccard',orange)]:
 q=pr[(pr.metric==metric)&(pr.representation=='PAMT_direct')].set_index('cell').reindex(cells)
 ax.plot(range(6),q.adjusted_R2*100,'o-',label=title,color=color,ms=4)
ax.set_xticks(range(6),names,rotation=30);ax.set_ylabel('Adjusted strain variation (%)');ax.set_title('B  Lesion profiles',loc='left',weight='bold');ax.legend(frameon=False,fontsize=10)
g=read('genetic_close_pairs.tsv');g=g[g['quantile']==.1].copy();g['cell']=g.sex+'.'+g.cohort;g=g.set_index('cell').reindex(cells);ax=fig.add_subplot(gs[1,1]);ax.axhline(1,color='.6',lw=.8)
for i,r in enumerate(g.itertuples()):
 ax.plot(i,r.ratio,'o',mfc=blue if r.q<.05 else 'white',mec=blue,ms=7);ax.text(i,r.ratio-.012,f'q={r.q:.3f}',ha='center',va='top',fontsize=9)
ax.set_xticks(range(6),names,rotation=30);ax.set_ylim(.86,1.015);ax.set_ylabel('Pathology distance / permutation mean');ax.set_title('C  Closest genetic pairs',loc='left',weight='bold')
save(fig,'profiles')
# Every selected co-occurrence pair, not just the anatomically appealing examples.
c=read('cooccurrence.tsv');c=c[c.q<.05].sort_values('beta');lab=read('labels.tsv').set_index('term').label.to_dict()
short={'PAM_0001702x474':'Clitoral-gland ectasia','PAM_0001702x127':'Clitoral-gland atrophy','PAM_0000403x474':'Preputial-gland ectasia','PAM_0000403x127':'Preputial-gland atrophy','PAM_0000127x47':'Pancreatic-islet depletion','PAM_0000124x214':'Chronic pancreatic-duct inflammation','PAM_0000346x214':'Chronic salivary-gland inflammation','PAM_0000110x15':'Intervertebral-disc degeneration','PAM_0003155x800':'Thoracic dorsal disc prolapse','PAM_0000129x762':'Thyroid follicle pleomorphism','PAM_0000368x725':'Chronic interstitial nephritis','PAM_0000350x667':'Foreign-body periodontitis','PAM_0002417x591':'Pancreatic-acinar fatty infiltration'}
fig,ax=plt.subplots(figsize=(9,7.4),layout='constrained')
for y,r in enumerate(c.itertuples()):
 v=np.exp(r.beta);lo=np.exp(r.beta-1.96*r.se);hi=np.exp(r.beta+1.96*r.se)
 ax.errorbar(v,y,xerr=[[v-lo],[hi-v]],fmt='o',color=blue if r.beta>0 else orange,capsize=3)
 ax.text(1.02,y,f'{r.joint}/{r.n}',transform=ax.get_yaxis_transform(),va='center',fontsize=9)
ax.text(1.02,1.02,'Both lesions / mice',transform=ax.transAxes,fontsize=9)
ax.set_yticks(range(len(c)),[short.get(r.a,lab[r.a])+'\n'+short.get(r.b,lab[r.b]) for r in c.itertuples()],fontsize=9);ax.invert_yaxis();ax.axvline(1,color='.5',lw=.8);ax.set_xscale('log');ax.set_xlabel('Conditional odds ratio (log scale)');ax.set_title('Lesion associations within individual mice',loc='left',weight='bold',pad=18)
save(fig,'cooccurrence')
# Association and prediction are different questions, shown in separate panels.
p=read('lifespan_predictions.tsv');metrics=read('lifespan_prediction_metrics.tsv').set_index('cohort');assoc=read('lifespan_associations.tsv');fig,axes=plt.subplots(2,2,figsize=(9,8.5),layout='constrained')
for j,co in enumerate(['12M','20M']):
 q=p[p.cohort==co];ax=axes[0,j]
 for sex,color,marker in [('F',purple,'o'),('M',blue,'^')]:
  z=q[q.sex==sex];ax.scatter(z.contrib_lower,z['median'],s=25,color=color,marker=marker,alpha=.8,label='Female' if sex=='F' else 'Male')
 v=assoc[(assoc.cohort==co)&(assoc.predictor=='contrib_lower')].iloc[0]
 ax.set(xlabel='Mean scored burden (supplied scale)',ylabel='Median lifespan (days)');ax.set_title(f'{"AB"[j]}  Burden at {co[:-1]} months',loc='left',weight='bold',fontsize=10);ax.legend(frameon=False,fontsize=10);ax.text(.98,.04,f'Sex-adjusted q={v.q:.4f}',ha='right',transform=ax.transAxes,fontsize=10)
 ax=axes[1,j]
 for sex,color,marker in [('F',purple,'o'),('M',blue,'^')]:
  z=q[q.sex==sex];ax.scatter(z['median'],z.prediction,s=25,color=color,marker=marker,alpha=.8)
 lims=[min(q['median'].min(),q.prediction.min())-30,max(q['median'].max(),q.prediction.max())+30];ax.plot(lims,lims,color='.5',lw=.7);ax.set(xlim=lims,ylim=lims,xlabel='Observed median lifespan (days)',ylabel='Held-out prediction (days)');ax.set_title(f'{"CD"[j]}  Prediction at {co[:-1]} months',loc='left',weight='bold',fontsize=10)
 z=metrics.loc[co];ax.text(.03,.97,f'Prediction error: {z.RMSE:.0f} days\nSex-only baseline: {z.baseline_RMSE:.0f} days',transform=ax.transAxes,va='top',fontsize=9)
save(fig,'lifespan')
selection.update(age_display_terms=terms,strain_examples='figure_strain_examples.tsv',cooccurrence_display='All pairs with primary q < 0.05; intervals are unadjusted descriptive 95% Wald intervals after selection.')
(O/'figure_selection.json').write_text(json.dumps(selection,indent=2)+'\n')
