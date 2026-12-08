"""Collect unit results: per-trait genome-wide p, Beta-extrapolated p, BH across traits,
effective trait number, locus grouping and ontology concentration.

Usage: summarize.py [--tag units]
"""
from pathlib import Path
import argparse, json
import numpy as np, pandas as pd
from scipy import stats, optimize

a = argparse.ArgumentParser(); a.add_argument('--tag', default='units'); a.add_argument('--extra', nargs='*', default=[])
args = a.parse_args()
W = Path('work/phewas'); out = W / f'summary-{args.tag}'; out.mkdir(exist_ok=True)
units = pd.concat([pd.read_csv(f, sep='\t') for f in sorted((W / args.tag).glob('task_*[0-9].tsv'))])
hits = pd.concat([pd.read_csv(f, sep='\t') for f in sorted((W / args.tag).glob('task_*.hits.tsv'))])
sims = {}
for f in sorted((W / args.tag).glob('task_*.npz')):
    z = np.load(f); sims.update({k: z[k] for k in z.files})
# Precision extensions: replace draws for listed units (independent seeds), as in primary analysis
for tag in args.extra:
    for f in sorted((W / tag).glob('task_*.npz')):
        z = np.load(f); sims.update({k: z[k] for k in z.files})

def beta_p(obs, s):
    s = np.clip(s, 1e-300, 1 - 1e-16)
    def nll(v):
        a_, b_ = np.exp(v); return -stats.beta.logpdf(s, a_, b_).sum()
    m, v = s.mean(), s.var()
    a0 = max(m * (m * (1 - m) / v - 1), 0.05); b0 = max(a0 * (1 - m) / m, 0.5)
    r = optimize.minimize(nll, np.log([a0, b0]), method='Nelder-Mead')
    a_, b_ = np.exp(r.x); return stats.beta.cdf(obs, a_, b_), a_, b_

recs = []
for u in units.itertuples():
    s = sims[f'{u.trait}|{u.chrom}']
    k = int((s <= u.min_p).sum())
    bp, a_, b_ = beta_p(u.min_p, s)
    recs.append(dict(trait=u.trait, chrom=u.chrom, min_p=u.min_p, n_partitions=u.n_partitions, sims=len(s), exceed=k,
                     p_chrom_emp=(k + 1) / (len(s) + 1),
                     p_chrom_upper=stats.beta.ppf(0.975, k + 1, len(s) - k) if k < len(s) else 1.0,
                     p_chrom_beta=bp, beta_a=a_, beta_b=b_))
U = pd.DataFrame(recs); U.to_csv(out / 'units.tsv', sep='\t', index=False)
best = U.loc[U.groupby('trait').min_p.idxmin()].copy()
# chromosome with the smallest calibrated p (beta) defines the trait's genome-wide p
bestc = U.loc[U.groupby('trait').p_chrom_beta.idxmin()].set_index('trait')
T = pd.DataFrame({'trait': bestc.index})
T['chrom'] = bestc.chrom.to_numpy(); T['min_p'] = bestc.min_p.to_numpy()
T['p_gw_emp'] = np.minimum(1, 19 * bestc.p_chrom_emp.to_numpy())
T['p_gw_upper'] = np.minimum(1, 19 * bestc.p_chrom_upper.to_numpy())
T['p_gw_beta'] = np.minimum(1, 19 * bestc.p_chrom_beta.to_numpy())
T['exceed'] = bestc.exceed.to_numpy(); T['sims'] = bestc.sims.to_numpy()
idx = pd.read_csv(W / 'trait_index.tsv', sep='\t')
T = T.merge(idx[idx.trait == idx.tested_as][['trait', 'age', 'label', 'positive_strains', 'n_mice_pos']], on='trait')
aliases = idx.groupby('tested_as').label.apply(lambda s: ' / '.join(s)).rename('aliases')
T = T.merge(aliases, left_on='trait', right_index=True, how='left')
M = len(T)
for col in ['p_gw_beta', 'p_gw_emp']:
    T['q_' + col[5:]] = stats.false_discovery_control(T[col].to_numpy(), method='bh')
# effective number of traits (Galwey) from strain-level correlation, per age
tv = pd.read_csv(W / 'traits.tsv', sep='\t')
meff = {}
for age, g in tv.groupby(tv.trait.str[:3]):
    X = g.pivot(index='strain', columns='trait', values='y')
    ev = np.clip(np.linalg.eigvalsh(np.corrcoef(X.to_numpy().T)), 0, None)
    meff[age] = float(np.sqrt(ev).sum() ** 2 / ev.sum())
T['bonf_meff'] = np.minimum(1, T.p_gw_beta * sum(meff.values()))
T = T.sort_values('p_gw_beta')
T.to_csv(out / 'traits.tsv', sep='\t', index=False)

# Locus grouping of suggestive trait-level hits (p_gw_beta <= 0.05): same chromosome,
# best partitions merged when they share full-panel patterns or carrier sets.
H = hits.merge(T[['trait', 'chrom', 'p_gw_beta', 'q_beta', 'label']], on=['trait', 'chrom'])
H = H[H.p_gw_beta <= 0.05].sort_values('p')
H = H.loc[H.groupby(['trait', 'chrom']).p.idxmin()]
loci, assign = [], []
for h in H.sort_values('p').itertuples():
    pats = set(str(h.full_patterns).split(';'))
    for L in loci:
        if L['chrom'] == h.chrom and (L['pats'] & pats or L['carriers'] == h.carriers):
            L['pats'] |= pats; L['traits'].append(h.trait); break
    else:
        loci.append(dict(chrom=h.chrom, pats=pats, carriers=h.carriers, traits=[h.trait], best_p=h.p))
L = pd.DataFrame([dict(locus=i, chrom=l['chrom'], n_traits=len(l['traits']), best_p=l['best_p'],
                       carriers=l['carriers'], traits=';'.join(l['traits'])) for i, l in enumerate(loci)])
L.to_csv(out / 'loci.tsv', sep='\t', index=False)
summary = dict(units=len(U), traits=M, meff=meff, n_q05_beta=int((T.q_beta <= 0.05).sum()),
               n_q05_emp=int((T.q_emp <= 0.05).sum()), n_bonf_meff=int((T.bonf_meff <= 0.05).sum()),
               n_gw05=int((T.p_gw_beta <= 0.05).sum()), expected_gw05=0.05 * M, loci=len(L))
(out / 'summary.json').write_text(json.dumps(summary, indent=2))
print(json.dumps(summary, indent=2))
print(T.head(30)[['trait', 'label', 'chrom', 'min_p', 'p_gw_emp', 'p_gw_beta', 'q_beta']].to_string())
