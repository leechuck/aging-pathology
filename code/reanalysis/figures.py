from pathlib import Path
import textwrap,json
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path(__file__).resolve().parents[2];O=P/'code/results/reanalysis';F=P/'paper/figures/reanalysis';F.mkdir(exist_ok=True)
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'savefig.bbox':'tight'})
def read(f):return pd.read_csv(O/f,sep='\t')
def save(fig,name):
 fig.savefig(F/(name+'.pdf'));fig.savefig(F/(name+'.png'),dpi=180);plt.close(fig)
m=read('mice.tsv');d=read('diagnoses.tsv');d=d[d.exclusion=='included'];d['cohort']=d.mouse.map(m.set_index('mouse').cohort)
fig,ax=plt.subplots(1,2,figsize=(10,3.6),layout='constrained');coh=['12M','20M'];years=[6,7];bottom=np.zeros(2)
for y,color in zip(years,['#3b6e8f','#d69739']):
 vals=np.array([sum((m.cohort==c)&(m.year==y)) for c in coh]);ax[0].bar(coh,vals,bottom=bottom,label=f'Collection year {2000+y}',color=color)
 for i,v in enumerate(vals):ax[0].text(i,bottom[i]+v/2,str(v),ha='center',va='center',fontsize=9)
 bottom+=vals
ax[0].set_ylabel('Mice');ax[0].legend(frameon=False);ax[0].set_title('A  Age cohort and collection year',loc='left')
v=[d[d.cohort==c].score.isna().mean()*100 for c in coh];ax[1].bar(coh,v,color='#7c5869');ax[1].set_ylabel('Diagnoses without a grade (%)');ax[1].set_ylim(0,30);ax[1].set_title('B  Incomplete severity scoring',loc='left')
for i,a in enumerate(v):ax[1].text(i,a+.6,f'{a:.1f}%',ha='center')
save(fig,'design')
a=read('age_models_anatomical.tsv');fam=read('test_family.tsv').set_index('term');presence=read('presence_PAMT.tsv').set_index('mouse');seen=set();terms=[]
for t in a[a.model=='plus_year'].sort_values(['q','term']).term:
 key=presence[t].to_numpy().tobytes()
 if key in seen:continue
 vec=presence[t].to_numpy(dtype=bool)
 if any(np.sum(vec & presence[u].to_numpy(dtype=bool))/np.sum(vec | presence[u].to_numpy(dtype=bool))>.9 for u in terms):continue
 seen.add(key);terms.append(t)
 if len(terms)==10:break
fig,ax=plt.subplots(figsize=(10,6),layout='constrained');ys=np.arange(len(terms));colors=['#adb5bd','#245b78','#b66b2d']
for j,(model,title) in enumerate([('cohort_strain_sex','Strain and sex'),('plus_year','Strain, sex and year'),('year7_only','Collection year 2007')]):
 q=a[a.model==model].set_index('term').reindex(terms);ax.errorbar(q.risk_difference*100,ys+(j-1)*.22,xerr=np.vstack([(q.risk_difference-q.rd_low)*100,(q.rd_high-q.risk_difference)*100]),fmt='o',ms=4,capsize=2,color=colors[j],label=title)
scope=read('anatomical_scope.tsv').set_index('term').sex_scope
labels=['\n'.join(textwrap.wrap(fam.loc[t,'label']+({'M':' (males)','F':' (females)'}.get(scope[t],'')),42)) for t in terms];ax.set_yticks(ys,labels);ax.invert_yaxis();ax.axvline(0,color='.4',lw=.7);ax.set_xlabel('20-month minus 12-month prevalence (percentage points)');ax.legend(frameon=False,loc='upper center',bbox_to_anchor=(.5,1.12),ncol=3,fontsize=8);save(fig,'age')
p=read('lifespan_predictions.tsv');metrics=read('lifespan_prediction_metrics.tsv').set_index('cohort');fig,axes=plt.subplots(1,2,figsize=(9,4),layout='constrained')
for ax,co in zip(axes,coh):
 q=p[p.cohort==co];ax.scatter(q['median'],q.prediction,s=25,color='#245b78',alpha=.8);lims=[min(q['median'].min(),q.prediction.min())-30,max(q['median'].max(),q.prediction.max())+30];ax.plot(lims,lims,color='.5',lw=.7);ax.set(xlim=lims,ylim=lims,xlabel='Observed median lifespan (days)',ylabel='Held-out prediction (days)',title=f'{co}: pathology at sampling');z=metrics.loc[co];ax.text(.03,.97,f'Prediction error: {z.RMSE:.0f} days\nSex-only baseline: {z.baseline_RMSE:.0f} days',transform=ax.transAxes,va='top')
save(fig,'lifespan')
# Only build complete profile figure after all three planned representations finish.
pr=read('profiles.tsv')
if set(pr.representation)=={'PAMT_direct','PAMT','MPATH'}:
 fig,axes=plt.subplots(1,2,figsize=(10,4),layout='constrained');cells=['F.12M','M.12M','F.20M','M.20M','F.LONG','M.LONG'];names={'PAMT_direct':'Direct lesion–site','PAMT':'Propagated lesion–site','MPATH':'Pathology only'}
 for ax,metric in zip(axes,['original','sqrt']):
  for j,rep in enumerate(names):
   q=pr[(pr.metric==metric)&(pr.representation==rep)].set_index('cell').reindex(cells);ax.plot(np.arange(6),q.adjusted_R2*100,'o-',ms=4,label=names[rep])
  ax.set_xticks(np.arange(6),['F12','M12','F20','M20','F terminal','M terminal'],rotation=35);ax.set_ylabel('Adjusted strain variation (%)');ax.set_title('Jaccard' if metric=='original' else 'Square-root Jaccard');ax.legend(frameon=False,fontsize=8)
 save(fig,'profiles')
(O/'figure_selection.json').write_text(json.dumps({'age_terms':terms,'selection':'Greedy adjusted-p ranking, suppressing identical or Jaccard-overlap >0.9 membership sets; display selection only, complete testing family retained.'},indent=2))

# Manuscript figures organized by the biological questions.
import runpy
runpy.run_path(str(P/'code/reanalysis/biological_figures.py'), run_name='__main__')
