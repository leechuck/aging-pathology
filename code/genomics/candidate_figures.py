"""Regenerate descriptive candidate figures from explicit per-strain counts."""
from pathlib import Path
import pandas as pd,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path(__file__).resolve().parents[2];O=R/'code/results/genomics';F=O/'figures';F.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
s=pd.read_csv(O/'Abcc6_pathology_by_strain.tsv',sep='\t');s=s[s.genotype_eligible & s.cohort.isin(['12M','20M'])]
g=pd.read_csv(O/'Abcc6_genotypes.tsv',sep='\t').set_index('strain');strains=sorted(s.strain.unique(),key=lambda st:(-g.loc[st,'carrier'],st));cols=[('12M','F'),('12M','M'),('20M','F'),('20M','M')]
names={'cardiac_mineralization':'Cardiac mineralization','extra_cardiac_mineralization':'Extracardiac mineralization','cardiac_fibrosis':'Cardiac fibrosis'}
fig,axs=plt.subplots(1,3,figsize=(11.5,10),sharey=True);cmap=plt.colormaps['YlGnBu'].copy();cmap.set_bad('#eeeeee')
for j,(endpoint,title) in enumerate(names.items()):
 ax=axs[j];arr=np.full((len(strains),4),np.nan);text={}
 for i,st in enumerate(strains):
  for k,(co,sx) in enumerate(cols):
   x=s[(s.strain==st)&(s.endpoint==endpoint)&(s.cohort==co)&(s.sex==sx)]
   if len(x):
    z=x.iloc[0];arr[i,k]=z.recorded_fraction;text[(i,k)]=f'{z.positive}/{z.n}'
 im=ax.imshow(arr,vmin=0,vmax=1,cmap=cmap,aspect='auto')
 for (i,k),t in text.items():ax.text(k,i,t,ha='center',va='center',fontsize=8,color='white' if arr[i,k]>.55 else '#16212c')
 for i in range(len(strains)):
  for k in range(4):
   if (i,k) not in text:ax.text(k,i,'—',ha='center',va='center',color='#777777')
 ax.set_title(f'{chr(65+j)}  {title}',loc='left',fontsize=10,fontweight='bold',pad=10);ax.set_xticks(range(4),['12 mo\nFemale','12 mo\nMale','20 mo\nFemale','20 mo\nMale']);ax.set_yticks(range(len(strains)));ax.set_yticklabels([st.replace('T<+>','T+')+('  [A/A]' if g.loc[st,'carrier']==1 else '  [G/G]') for st in strains]);ax.tick_params(length=0);ax.axhline(3.5,color='#b76d16',lw=1.5)
 for spine in ax.spines.values():spine.set_visible(False)
fig.subplots_adjust(left=.245,right=.9,top=.92,bottom=.1,wspace=.12);cax=fig.add_axes([.925,.23,.015,.45]);fig.colorbar(im,cax=cax,label='Fraction with a recorded lesion')
fig.suptitle('Lesion patterns differ among strains carrying the same Abcc6 allele',x=.245,ha='left',fontsize=13)
fig.text(.245,.035,'Cells show affected / necropsied mice. A/A: rs32756904 risk allele on the forward strand.\nGrey cells have no mice in that stratum. Alleles come from strain genomes; comparisons are descriptive.',fontsize=9)
for ext in ['pdf','png']:fig.savefig(F/f'Abcc6_pathology_all_strains.{ext}',dpi=180,metadata={'CreationDate':None,'ModDate':None} if ext=='pdf' else None)
plt.close(fig)
# Publication-sized display: all four risk-allele carriers; the full panel remains archived.
risk=[st for st in strains if g.loc[st,'carrier']==1]
fig,axs=plt.subplots(1,3,figsize=(8,3.5),sharey=True)
for j,(endpoint,title) in enumerate(names.items()):
 ax=axs[j];arr=np.full((len(risk),4),np.nan);texts={}
 for i,st in enumerate(risk):
  for k,(co,sx) in enumerate(cols):
   z=s[(s.strain==st)&(s.endpoint==endpoint)&(s.cohort==co)&(s.sex==sx)].iloc[0]
   arr[i,k]=z.recorded_fraction;texts[(i,k)]=f'{z.positive}/{z.n}'
 im=ax.imshow(arr,vmin=0,vmax=1,cmap=cmap,aspect='auto')
 for (i,k),t in texts.items():ax.text(k,i,t,ha='center',va='center',fontsize=10,color='white' if arr[i,k]>.55 else '#16212c')
 ax.set_title(['A  Cardiac mineralization','B  Other mineralization','C  Cardiac fibrosis'][j],loc='left',fontsize=9.5,fontweight='bold',pad=9)
 ax.set_xticks(range(4),['12 F','12 M','20 F','20 M'],fontsize=10);ax.set_yticks(range(4),risk,fontsize=10);ax.tick_params(length=0)
 for spine in ax.spines.values():spine.set_visible(False)
fig.subplots_adjust(left=.18,right=.93,top=.77,bottom=.25,wspace=.13)
fig.suptitle('Different lesion spectra among Abcc6 risk-allele carriers',x=.18,ha='left',fontsize=12)
cax=fig.add_axes([.95,.25,.012,.52]);fig.colorbar(im,cax=cax,ticks=[0,.5,1])
fig.text(.18,.07,'Affected / necropsied mice; 12 and 20 months; F: female, M: male.\nAll four strains carry rs32756904 A/A in public strain genomes.',fontsize=9.5)
for ext in ['pdf','png']:fig.savefig(F/f'Abcc6_pathology.{ext}',dpi=180,metadata={'CreationDate':None,'ModDate':None} if ext=='pdf' else None)
plt.close(fig)
s=pd.read_csv(O/'lymphoma_by_strain.tsv',sep='\t');s=s[s.strain=='SJL/J'];order=[('6M','F'),('6M','M'),('12M','F'),('LONG','F'),('LONG','M')];s=s.set_index(['cohort','sex']).loc[order].reset_index();fig,ax=plt.subplots(figsize=(7,4.2));x=np.arange(len(s));ax.bar(x,s.direct/s.n,color='#2166ac',label='Direct lymphoma diagnosis');ax.bar(x,(s.broad-s.direct)/s.n,bottom=s.direct/s.n,color='#92c5de',label='Additional plasma-cell diagnoses in ontology group')
for i,r in s.iterrows():ax.text(i,r.broad/r.n+.025,f'{r.direct}/{r.n} direct\n{r.broad}/{r.n} broad',ha='center',fontsize=9)
ax.set_xticks(x,['6 mo\nFemale','6 mo\nMale','12 mo\nFemale','Terminal\nFemale','Terminal\nMale']);ax.set_ylim(0,1.05);ax.set_ylabel('Fraction of necropsied SJL/J mice');ax.set_title('SJL lymphoma diagnoses across sampling groups',loc='left',fontsize=11);ax.legend(loc='upper left',bbox_to_anchor=(0,-.17),frameon=False,fontsize=8)
fig.subplots_adjust(bottom=.27,top=.88,left=.12,right=.98)
for ext in ['pdf','png']:fig.savefig(F/f'SJL_lymphoma.{ext}',dpi=180,metadata={'CreationDate':None,'ModDate':None} if ext=='pdf' else None)
plt.close(fig)
print('Two candidate figures regenerated')
