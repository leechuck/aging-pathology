import sys, numpy as np, pandas as pd
sys.path.insert(0,'code/genomics/phewas'); import fastlmm
W='work'
tv=pd.read_csv(f'{W}/phewas/traits.tsv',sep='\t')
cov=pd.read_csv('code/data/genomics/metadata/strain_coverage.tsv',sep='\t'); to_vcf=dict(zip(cov.study_strain,cov.vcf_sample))
ids=pd.read_csv(f'{W}/kinship/loco6.rel.id',sep='\t'); iid=list(ids['IID'] if 'IID' in ids else ids['#IID'])
K=np.loadtxt(f'{W}/kinship/loco6.rel')
C={'BUB/BnJ','SM/J','SWR/J','WSB/EiJ'}
for t in sys.argv[1:]:
    tr=tv[tv.trait==t]; vcf=[to_vcf[s] for s in tr.strain]; ki=[iid.index(v) for v in vcf]
    g=np.array([[2.0 if s in C else 0.0 for s in tr.strain]])
    y=tr.y.to_numpy(); w=tr.weight.to_numpy(); w=w/w.mean()
    p,l0,d0,S=fastlmm.scan(K[np.ix_(ki,ki)],w,y,g)
    print(t, int(g.sum()/2),'carriers in sample, p =',f'{p[0]:.2e}',flush=True)
