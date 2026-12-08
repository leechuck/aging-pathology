"""Strain-level traits for every PAMT class (with ontology closure), 12M and 20M.

Run from the repository root (local) or the IBEX project root (code/ synced).
Writes work/phewas/traits.tsv (long: trait x strain) and trait_index.tsv.
"""
from pathlib import Path
from collections import defaultdict
import hashlib
import numpy as np
import pandas as pd

root = Path.cwd()
out = root / 'work/phewas'; out.mkdir(parents=True, exist_ok=True)
def obo_parents(path):
    par, lab, cur = defaultdict(set), {}, None
    for line in open(path):
        line = line.strip()
        if line == '[Term]': cur = None
        elif line.startswith('id: '): cur = line[4:].replace(':', '_')
        elif line.startswith('name: ') and cur: lab[cur] = line[6:]
        elif line.startswith('is_a: ') and cur: par[cur].add(line[6:].split()[0].replace(':', '_'))
        elif line.startswith('relationship: part_of ') and cur: par[cur].add(line.split()[2].replace(':', '_'))
    return par, lab

def tsv_parents(edge_file, term_file):
    e = pd.read_csv(edge_file, sep='\t', header=None)
    par = defaultdict(set)
    for p, c in zip(e[2], e[3]): par[c].add(p)
    lab = {r[0]: r[1] for r in pd.read_csv(term_file, sep='\t', header=None, dtype=str).itertuples(index=False)}
    return par, lab

def closure(par):
    memo = {}
    def anc(t):
        if t not in memo:
            s = {t}
            for p in par.get(t, ()): s |= anc(p)
            memo[t] = s
        return memo[t]
    return anc

ma_par, ma_lab = obo_parents(root / 'code/data/ontology/ma.obo')
mp_par, mp_lab = tsv_parents(root / 'code/data/hierarchy_mpath_term2term.txt', root / 'code/data/hierarchy_mpath_term.txt')
ma_anc, mp_anc = closure(ma_par), closure(mp_par)
# Uninformative anatomy roots: whole organism and abstract upper-level classes.
MA_DROP = {'MA_0000001', 'MA_0002405', 'MA_0002433', 'MA_0003000', 'MA_0003001', 'MA_0002450'}
MP_DROP = {'MPATH_0'}

d = pd.read_csv(root / 'code/results/reanalysis/diagnoses.tsv', sep='\t', dtype={'mouse': str})
d = d[(d.exclusion == 'included') & d.MA.notna() & d.MPATH.notna()]
m = pd.read_csv(root / 'code/results/extensions/endpoints.tsv', sep='\t', dtype={'mouse': str})
cov = pd.read_csv(root / 'code/data/genomics/metadata/strain_coverage.tsv', sep='\t')
eligible = set(cov.loc[cov.primary_eligible == 1, 'study_strain']) - {'CAST/EiJ'}
m = m[m.strain.isin(eligible) & m.cohort.isin(['12M', '20M'])].copy()
d = d[d.mouse.isin(set(m.mouse))]

pos = defaultdict(set)  # (MA class or ANY, MPATH class or ANY) -> mice
direct = set(zip(d.MA, d.MPATH))
for mouse, a, l in set(zip(d.mouse, d.MA, d.MPATH)):
    A = (ma_anc(a) - MA_DROP) | {'ANY'}
    L = (mp_anc(l) - MP_DROP) | {'ANY'}
    for x in A:
        for y in L:
            pos[(x, y)].add(mouse)
pos.pop(('ANY', 'ANY'), None)
def label(c):
    a, l = c
    la = 'any site' if a == 'ANY' else ma_lab.get(a, a)
    ll = 'any lesion' if l == 'ANY' else mp_lab.get(l, l)
    return f'{ll} | {la}'
rows, index = [], []
for age in ['12M', '20M']:
    z = m[m.cohort == age]
    cells = z.groupby(['strain', 'sex']).mouse.apply(list)
    strains = sorted(s for s in z.strain.unique()
                     if all(len(cells.get((s, sx), [])) >= 3 for sx in ['F', 'M']))
    if len(strains) < 12:
        continue
    seen = {}
    for t, mice in sorted(pos.items()):
        ys, ws, raws, npos = [], [], [], 0
        for s in strains:
            y = w = r = 0.0; any_pos = False
            for sx in ['F', 'M']:
                mm = cells[(s, sx)]; n = len(mm); k = sum(x in mice for x in mm)
                y += 0.5 * np.arcsin(np.sqrt((k + 3 / 8) / (n + 3 / 4)))
                w += 0.25 / n; r += 0.5 * k / n; any_pos |= k > 0
            ys.append(y); ws.append(w); raws.append(r); npos += any_pos
        if npos < 5:
            continue
        key = hashlib.sha1(np.round(np.array(ys), 12).tobytes()).hexdigest()
        tid = f'{age}:{t[0]}x{t[1]}'
        if key in seen:
            index.append(dict(trait=tid, age=age, ma=t[0], mpath=t[1], label=label(t), direct=t in direct,
                              n_mice_pos=sum(x in mice for x in z.mouse), positive_strains=npos,
                              n_strains=len(strains), tested_as=seen[key]))
            continue
        seen[key] = tid
        index.append(dict(trait=tid, age=age, ma=t[0], mpath=t[1], label=label(t), direct=t in direct,
                          n_mice_pos=sum(x in mice for x in z.mouse), positive_strains=npos,
                          n_strains=len(strains), tested_as=tid))
        for s, y, w, r in zip(strains, ys, ws, raws):
            rows.append(dict(trait=tid, strain=s, y=y, weight=w, raw=r))

idx = pd.DataFrame(index)
pd.DataFrame(rows).to_csv(out / 'traits.tsv', sep='\t', index=False)
idx.to_csv(out / 'trait_index.tsv', sep='\t', index=False)
tested = idx[idx.trait == idx.tested_as]
print('eligible classes', len(idx), 'tested (deduplicated)', len(tested))
print(tested.groupby('age').size().to_string())
