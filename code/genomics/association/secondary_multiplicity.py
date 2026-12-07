"""Compute secondary per-phenotype (19x) and BH-FDR multiplicity summaries.

Preserves the prespecified 342x (19 autosomes x 18 planned phenotypes) study-wide
family-wise error threshold as primary, while exporting secondary per-phenotype
genome-wide probabilities (19x), Benjamini-Hochberg FDR across 18 planned
phenotypes and across 342 planned chromosome-phenotype units, effective phenotype
counts (Li & Ji 2005; Galwey 2009), and cardiac trait correlations.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.stats import beta

ROOT = Path(__file__).resolve().parents[3]
W = ROOT / "code/results/genomics/association/work"
OUT = W / "diagnostics-corrected"

cal = pd.read_csv(W / "calibration-corrected/chromosome_calibration.tsv", sep="\t")
assert len(cal) == 304 and not cal["extend_required"].any()

# Exact 95% binomial Monte Carlo intervals on chromosome-level probability
k = cal["exceedances"].to_numpy(int)
B = cal["replicates"].to_numpy(int)
chr_lo = np.where(k > 0, beta.ppf(0.025, k, B - k + 1), 0.0)
chr_hi = np.where(k < B, beta.ppf(0.975, k + 1, B - k), 1.0)

cal["gw19_p"] = np.minimum(1.0, 19.0 * cal["chromosome_p"])
cal["gw19_mc95_low"] = np.minimum(1.0, 19.0 * chr_lo)
cal["gw19_mc95_high"] = np.minimum(1.0, 19.0 * chr_hi)

# BH-FDR across all 342 planned chromosome-phenotype units (304 eligible + 38 ineligible with p=1)
p_all = np.concatenate([cal["chromosome_p"].to_numpy(float), np.ones(38)])
order = np.argsort(p_all)
ranks = np.arange(1, len(p_all) + 1)
q_sorted = np.minimum.accumulate((p_all[order] * len(p_all) / ranks)[::-1])[::-1]
q_all = np.empty_like(p_all)
q_all[order] = np.minimum(1.0, q_sorted)
cal["bh342_q"] = q_all[: len(cal)]

# Per-phenotype summary with BH-FDR across all 18 planned phenotypes (16 eligible + 2 ineligible with p=1)
pheno_rows = []
for pheno, grp in cal.groupby("phenotype"):
    best = grp.sort_values(["chromosome_p", "observed_min_p"]).iloc[0]
    pheno_rows.append(dict(
        phenotype=pheno,
        best_chrom=int(best.chrom),
        best_replicates=int(best.replicates),
        best_exceedances=int(best.exceedances),
        observed_min_p=float(best.observed_min_p),
        min_chr_p=float(best.chromosome_p),
        gw19_p=float(best.gw19_p),
        gw19_mc95_low=float(best.gw19_mc95_low),
        gw19_mc95_high=float(best.gw19_mc95_high),
        family342_p=float(best.family_p),
        family342_mc95_high=float(best.family_mc95_high),
    ))
pdf = pd.DataFrame(pheno_rows).sort_values(["gw19_p", "observed_min_p"]).reset_index(drop=True)
pp = np.concatenate([pdf["gw19_p"].to_numpy(float), np.ones(2)])
ordp = np.argsort(pp)
rp = np.arange(1, len(pp) + 1)
qp_sorted = np.minimum.accumulate((pp[ordp] * len(pp) / rp)[::-1])[::-1]
qp = np.empty_like(pp)
qp[ordp] = np.minimum(1.0, qp_sorted)
pdf["bh18_pheno_q"] = qp[: len(pdf)]

# Phenotype correlation matrix and effective number of independent traits across the 16 eligible phenotypes
ph = pd.read_csv(W / "phenotypes/strain_phenotypes.tsv", sep="\t")
piv = ph[(ph["sensitivity"] == "primary") & (ph["phenotype_eligible"])].pivot(
    index="strain", columns="phenotype", values="y"
)
corr = piv.corr()
eig = np.linalg.eigvalsh(corr.fillna(0.0).to_numpy())
eig = eig[eig > 0]
meff_liji = float(sum((1.0 if e >= 1.0 else 0.0) + (e - np.floor(e)) for e in eig))
meff_galwey = float((np.sum(np.sqrt(eig)) ** 2) / np.sum(eig))

cardiac_corr = {
    "cardiac_min_12M_vs_fib_12M": float(corr.loc["cardiac_mineralization_12M", "cardiac_fibrosis_12M"]),
    "cardiac_min_20M_vs_fib_20M": float(corr.loc["cardiac_mineralization_20M", "cardiac_fibrosis_20M"]),
    "cardiac_min_12M_vs_20M": float(corr.loc["cardiac_mineralization_12M", "cardiac_mineralization_20M"]),
    "cardiac_fib_12M_vs_20M": float(corr.loc["cardiac_fibrosis_12M", "cardiac_fibrosis_20M"]),
}

cal.sort_values(["chromosome_p", "observed_min_p"]).to_csv(
    OUT / "secondary_multiplicity_units.tsv", sep="\t", index=False
)
pdf.to_csv(OUT / "secondary_multiplicity_phenotypes.tsv", sep="\t", index=False)

summary = dict(
    primary_rule="342x study-wide FWER (19 autosomes x 18 planned phenotypes), upper 95% MC bound <= 0.05",
    n_primary_supported=int(((cal["replicates"] == 29999) & (cal["family_mc95_high"] <= 0.05)).sum()),
    n_bh18_phenotypes_q_le_005=int((pdf["bh18_pheno_q"] <= 0.05).sum()),
    n_gw19_precision_upper_le_005=int(((cal["replicates"] == 29999) & (cal["gw19_mc95_high"] <= 0.05)).sum()),
    n_999rep_units_gw19_mc_low_le_005=int(((cal["replicates"] == 999) & (cal["gw19_mc95_low"] <= 0.05)).sum()),
    meff_liji_2005=meff_liji,
    meff_galwey_2009=meff_galwey,
    cardiac_correlations=cardiac_corr,
)
(OUT / "secondary_multiplicity_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
print(json.dumps(summary, indent=2))
