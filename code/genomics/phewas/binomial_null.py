"""Count-based (binomial-sampling) null for selected trait x chromosome units.

Latent strain truth y* ~ N(mu, vg*Kc + max(ve - ve_samp, 0)*D) from the fitted null
model, prevalence sin^2(y*) per strain (both sexes), mouse counts ~ Binomial(n_sex, p),
then the same Anscombe equal-sex transform and scan. Usage:
binomial_null.py --units FILE --task N --per-task K --sims B
"""
from pathlib import Path
import argparse, sys, hashlib
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent)); import fastlmm

a = argparse.ArgumentParser(); a.add_argument('--units', required=True); a.add_argument('--task', type=int, required=True)
a.add_argument('--per-task', type=int, default=1); a.add_argument('--sims', type=int, default=9999); a.add_argument('--tag', default='binomial')
args = a.parse_args()
W = Path('work'); out = W / 'phewas' / args.tag; out.mkdir(parents=True, exist_ok=True)
units = [l.split() for l in Path(args.units).read_text().splitlines() if l.strip()]
units = units[args.task * args.per_task:(args.task + 1) * args.per_task]
traits = pd.read_csv(W / 'phewas/traits.tsv', sep='\t'); cells = pd.read_csv(W / 'phewas/cells.tsv', sep='\t')
cov = pd.read_csv('code/data/genomics/metadata/strain_coverage.tsv', sep='\t'); to_vcf = dict(zip(cov.study_strain, cov.vcf_sample))
rows = []; npz = {}
for trait, c in units:
    c = int(c)
    tr = traits[traits.trait == trait].merge(cells[cells.age == trait[:3]], on='strain')
    fp = pd.read_csv(W / f'association/corrected/chr{c}/full_patterns.tsv', sep='\t', dtype=str)
    samples = pd.read_csv(W / f'association/corrected/chr{c}/sample_order.tsv', sep='\t')['sample'].tolist()
    D = np.array([[int(ch) for ch in s] for s in fp.dosages], dtype=np.int8)
    ids = pd.read_csv(W / f'kinship/loco{c}.rel.id', sep='\t'); iid = list(ids['IID'] if 'IID' in ids else ids['#IID'])
    K = np.loadtxt(W / f'kinship/loco{c}.rel')
    vcf = [to_vcf[s] for s in tr.strain]; sub = D[:, [samples.index(v) for v in vcf]]
    sub = sub[((sub == 0).sum(1) >= 5) & ((sub == 2).sum(1) >= 5)]
    canon = np.where(sub[:, :1] == 0, sub, 2 - sub); G = np.unique(canon, axis=0).astype(float)
    ki = [iid.index(v) for v in vcf]; Ks = K[np.ix_(ki, ki)]
    y = tr.y.to_numpy(); wr = tr.weight.to_numpy(); w = wr / wr.mean()
    p, l0, d0, S = fastlmm.scan(Ks, w, y, G)
    mu, ve = fastlmm.null_params(S, y, d0)
    ve_samp = wr.mean() / 4
    Kc = S['Kc']; n = len(y)
    cov_lat = ve * d0 * Kc + max(ve - ve_samp, 0) * np.diag(w)
    Lc = np.linalg.cholesky(cov_lat + 1e-12 * np.eye(n))
    rng = np.random.default_rng(int(hashlib.sha256(f'binom|{trait}|{c}'.encode()).hexdigest()[:12], 16))
    lat = mu + rng.standard_normal((args.sims, n)) @ Lc.T
    nF, nM = tr.nF.to_numpy().astype(np.int64), tr.nM.to_numpy().astype(np.int64)
    obs_pos = int((tr.raw > 0).sum()); obs_mice = float((tr.raw * (nF + nM)).sum())
    # Calibrate a latent shift c so simulated traits match the observed number of affected
    # strains (the Anscombe transform maps k=0 above zero, so sin^2(y) overstates prevalence).
    cal = mu + np.random.default_rng(1).standard_normal((500, n)) @ Lc.T
    def npos(c):
        pr = np.sin(np.clip(cal - c, 0, np.pi / 2)) ** 2
        return (1 - (1 - pr) ** (nF + nM)[None, :]).sum(1).mean()
    lo_c, hi_c = -0.5, 1.0
    for _ in range(50):
        mid = (lo_c + hi_c) / 2
        lo_c, hi_c = (mid, hi_c) if npos(mid) > obs_pos else (lo_c, mid)
    shift = (lo_c + hi_c) / 2
    prev = np.sin(np.clip(lat - shift, 0, np.pi / 2)) ** 2
    kF = rng.binomial(nF[None, :], prev); kM = rng.binomial(nM[None, :], prev)
    ys = 0.5 * np.arcsin(np.sqrt((kF + 3 / 8) / (nF + 3 / 4))) + 0.5 * np.arcsin(np.sqrt((kM + 3 / 8) / (nM + 3 / 4)))
    # draws with fewer than 5 positive strains could not have entered the scan; keep them (conservative) but count
    possum = ((kF + kM) > 0).sum(1)
    s = fastlmm.simulate_min_p(S, d0, G, None, rng, draws=ys)
    k = int((s <= p.min()).sum()); e = possum >= 5; ke = int((s[e] <= p.min()).sum())
    rows.append(dict(trait=trait, chrom=c, min_p=p.min(), sims=len(s), exceed=k, p_chrom=(k + 1) / (len(s) + 1),
                     sims_eligible=int(e.sum()), exceed_eligible=ke, p_chrom_eligible=(ke + 1) / (int(e.sum()) + 1),
                     obs_pos_strains=obs_pos, latent_shift=shift, obs_mice=obs_mice, sim_mice_median=float(np.median((kF + kM).sum(1))), sim_pos_strains_median=float(np.median(possum)),
                     frac_sims_ge5_pos=float((possum >= 5).mean())))
    npz[f'{trait}|{c}'] = s; npz[f'{trait}|{c}|eligible'] = e
    print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv(out / f'task_{args.task:05d}.tsv', sep='\t', index=False)
np.savez_compressed(out / f'task_{args.task:05d}.npz', **npz)
