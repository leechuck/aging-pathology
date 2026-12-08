"""Compare fastlmm null exceedances with the archived GEMMA 29,999-draw precision runs."""
from pathlib import Path
import gzip, json, sys
import numpy as np
sys.path.insert(0, str(Path(__file__).parent)); import fastlmm
# (chrom, phenotype, GEMMA exceedances of 29,999) from review/GENETIC_ASSOCIATION_RESULTS.md
ref = [(7, 'cardiac_fibrosis_20M', 6), (11, 'cardiac_fibrosis_20M', 9), (12, 'cardiac_fibrosis_20M', 20),
       (12, 'cardiac_fibrosis_12M', 26), (15, 'lymphoma_direct_20M', 39)]
res = []
for c, ph, k_ref in ref:
    f = Path(f'work/association/corrected/chr{c}/{ph}')
    G = np.array([np.asarray(l.rstrip().split(',')[3:], float) for l in gzip.open(f / 'genotypes.txt.gz', 'rt')])
    p, l0, d0, S = fastlmm.scan(np.loadtxt(f / 'kinship.txt'), np.loadtxt(f / 'weights.txt'), np.loadtxt(f / 'phenotype.txt'), G)
    s = fastlmm.simulate_min_p(S, d0, G, 29999, np.random.default_rng(c * 1000 + len(ph)))
    k = int((s <= p.min()).sum())
    res.append(dict(chrom=c, phenotype=ph, min_p=float(p.min()), exceed_fast=k, exceed_gemma=k_ref))
    print(res[-1], flush=True)
Path('work/phewas/validation/null_vs_gemma.json').write_text(json.dumps(res, indent=2))
