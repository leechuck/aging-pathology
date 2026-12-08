"""Scan + parametric null calibration for a block of traits across 19 chromosomes.

Usage: run_task.py --task N --per-task K [--sims 999] [--seed-offset 0]
Reads work/phewas/traits.tsv; writes work/phewas/units/task_NNNN.{tsv,npz,hits.tsv}.
Seeds are deterministic per (trait index, chromosome, seed offset).
"""
from pathlib import Path
import argparse, sys, time, hashlib
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
import fastlmm

a = argparse.ArgumentParser()
a.add_argument('--task', type=int, required=True); a.add_argument('--per-task', type=int, default=5)
a.add_argument('--sims', type=int, default=999); a.add_argument('--seed-offset', type=int, default=0)
a.add_argument('--traits', default=None, help='optional file listing trait ids to run instead of blocks')
a.add_argument('--chroms', default=None, help='optional comma list of trait:chrom units (with --traits ignored)')
a.add_argument('--tag', default='units')
args = a.parse_args()

W = Path('work'); out = W / 'phewas' / args.tag; out.mkdir(parents=True, exist_ok=True)
traits = pd.read_csv(W / 'phewas/traits.tsv', sep='\t')
order = sorted(traits.trait.unique())
cov = pd.read_csv('code/data/genomics/metadata/strain_coverage.tsv', sep='\t')
to_vcf = dict(zip(cov.study_strain, cov.vcf_sample))

if args.chroms:
    units = [(u.rsplit(':', 1)[0], int(u.rsplit(':', 1)[1])) for u in Path(args.chroms).read_text().split()]
    units = units[args.task * args.per_task:(args.task + 1) * args.per_task]
else:
    block = order[args.task * args.per_task:(args.task + 1) * args.per_task]
    units = [(t, c) for t in block for c in range(1, 20)]
if not units:
    sys.exit(0)

cache = {}
def chrom_data(c):
    if c not in cache:
        fp = pd.read_csv(W / f'association/corrected/chr{c}/full_patterns.tsv', sep='\t', dtype=str)
        samples = pd.read_csv(W / f'association/corrected/chr{c}/sample_order.tsv', sep='\t')['sample'].tolist()
        D = np.array([[int(ch) for ch in s] for s in fp.dosages], dtype=np.int8)   # P x 24
        ids = pd.read_csv(W / f'kinship/loco{c}.rel.id', sep='\t')
        iid = list(ids['IID'] if 'IID' in ids else ids['#IID'])
        K = np.loadtxt(W / f'kinship/loco{c}.rel')
        cache.clear(); cache[c] = (fp.pattern.to_numpy(), D, samples, iid, K)
    return cache[c]

rows, hits, sims_out = [], [], {}
for trait, c in sorted(units, key=lambda u: u[1]):
    t0 = time.time()
    tr = traits[traits.trait == trait]
    pid, D, samples, iid, K = chrom_data(c)
    vcf = [to_vcf[s] for s in tr.strain]
    cols = [samples.index(v) for v in vcf]
    sub = D[:, cols]
    n0 = (sub == 0).sum(1); n2 = (sub == 2).sum(1)
    keep = (n0 >= 5) & (n2 >= 5)
    sub, sp = sub[keep], pid[keep]
    # exact partition dedup within the trait sample (canonical orientation)
    canon = np.where(sub[:, :1] == 0, sub, 2 - sub)
    _, first, inv = np.unique(canon, axis=0, return_index=True, return_inverse=True)
    G = canon[first].astype(float)
    ki = [iid.index(v) for v in vcf]
    y = tr.y.to_numpy(); w = tr.weight.to_numpy(); w = w / w.mean()
    p, l0, d0, S = fastlmm.scan(K[np.ix_(ki, ki)], w, y, G)
    seed = int(hashlib.sha256(f'{trait}|{c}|{args.seed_offset}'.encode()).hexdigest()[:12], 16)
    sims = fastlmm.simulate_min_p(S, d0, G, args.sims, np.random.default_rng(seed))
    obs = p.min()
    k = int((sims <= obs).sum())
    rows.append(dict(trait=trait, chrom=c, n_strains=len(y), n_partitions=len(G), min_p=obs, delta0=d0,
                     sims=args.sims, exceed=k, p_chrom=(k + 1) / (args.sims + 1), seconds=time.time() - t0))
    sims_out[f'{trait}|{c}'] = sims.astype(np.float64)
    # record partitions with p <= 1e-4 (and always the best), mapped back to full-panel patterns
    sel = np.where((p <= 1e-4) | (p == obs))[0]
    for j in sel:
        members = sp[inv.ravel() == j]
        hits.append(dict(trait=trait, chrom=c, partition=j, p=p[j], n_full_patterns=len(members),
                         full_patterns=';'.join(members[:50]),
                         carriers=';'.join(s for s, g in zip(tr.strain, G[j]) if g == 2)))
    print(rows[-1], flush=True)

stem = out / f'task_{args.task:05d}'
pd.DataFrame(rows).to_csv(stem.with_suffix('.tsv'), sep='\t', index=False)
pd.DataFrame(hits).to_csv(str(stem) + '.hits.tsv', sep='\t', index=False)
np.savez_compressed(stem.with_suffix('.npz'), **sims_out)
