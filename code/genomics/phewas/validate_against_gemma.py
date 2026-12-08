"""Compare fastlmm LRT p-values with the archived corrected GEMMA scans (all 16
eligible primary phenotypes x 19 chromosomes) and time one null simulation."""
from pathlib import Path
import gzip, json, sys, time
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
import fastlmm

base = Path('work/association/corrected'); rows = []
for chrom in range(1, 20):
    for f in sorted((base / f'chr{chrom}').iterdir()):
        if not (f / 'scan.assoc.txt').exists():
            continue
        ids, G = [], []
        with gzip.open(f / 'genotypes.txt.gz', 'rt') as h:
            for line in h:
                sid, _, _, *g = line.rstrip().split(','); ids.append(sid); G.append(np.asarray(g, float))
        G = np.array(G)
        p, l0, d0, S = fastlmm.scan(np.loadtxt(f / 'kinship.txt'), np.loadtxt(f / 'weights.txt'),
                                    np.loadtxt(f / 'phenotype.txt'), G)
        ref = pd.read_csv(f / 'scan.assoc.txt', sep='\t').set_index('rs').loc[ids, 'p_lrt'].to_numpy()
        d = np.abs(np.log10(p) - np.log10(ref))
        rows.append(dict(chrom=chrom, phenotype=f.name, n=len(ids), max_abs_dlog10=d.max(),
                         median_abs_dlog10=np.median(d), min_p_fast=p.min(), min_p_gemma=ref.min(),
                         same_top=ids[p.argmin()] == ids[ref.argmin()]))
        print(rows[-1], flush=True)
r = pd.DataFrame(rows); out = Path('work/phewas/validation'); out.mkdir(parents=True, exist_ok=True)
r.to_csv(out / 'scan_vs_gemma.tsv', sep='\t', index=False)
# Timing and null comparison for one unit
f = base / 'chr12/cardiac_mineralization_20M'
G = np.array([np.asarray(l.rstrip().split(',')[3:], float) for l in gzip.open(f / 'genotypes.txt.gz', 'rt')])
p, l0, d0, S = fastlmm.scan(np.loadtxt(f / 'kinship.txt'), np.loadtxt(f / 'weights.txt'), np.loadtxt(f / 'phenotype.txt'), G)
t = time.time(); sims = fastlmm.simulate_min_p(S, d0, G, 999, np.random.default_rng(1)); el = time.time() - t
summary = dict(units=len(r), max_abs_dlog10=float(r.max_abs_dlog10.max()), worst=r.loc[r.max_abs_dlog10.idxmax()].to_dict(),
               all_same_top=bool(r.same_top.all()), sim_seconds_999=el, n_partitions=len(G),
               sim_minp_quantiles=np.quantile(sims, [0.01, 0.05, 0.5]).tolist(), exceed_obs=int((sims <= p.min()).sum()))
(out / 'summary.json').write_text(json.dumps(summary, indent=2, default=str))
print(json.dumps(summary, indent=2, default=str))
