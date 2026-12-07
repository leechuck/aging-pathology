"""Generate the genome-wide association calibration and chr12 haplotype figure."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parents[3]
W = ROOT / "code/results/genomics/association/work"
G = ROOT / "code/results/genomics"
OUT = G / "figures"
OUT.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.5,
    "axes.titlesize": 9.5,
    "axes.labelsize": 8.5,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "axes.spines.top": False,
    "axes.spines.right": False,
})

man = pd.read_csv(W / "diagnostics-corrected/cardiac_min_20M_manhattan_compact.tsv", sep="\t")
focus = pd.read_csv(W / "diagnostics-corrected/focus_candidates.tsv", sep="\t")
pdiag = pd.read_csv(W / "diagnostics-corrected/phenotype_diagnostics.tsv", sep="\t").set_index("phenotype")
sg = pd.read_csv(W / "candidates-corrected/strain_groups.tsv", sep="\t")
abcc6 = pd.read_csv(G / "Abcc6_genotypes.tsv", sep="\t").set_index("strain")
oop = pd.read_csv(W / "diagnostics-corrected/out_of_panel_strains.tsv", sep="\t")

focus["total_partitions"] = focus["phenotype"].map(pdiag["total_partitions"])
focus["p_bonf"] = np.minimum(1.0, focus["p_lrt"] * focus["total_partitions"] * 18.0)

LABELS = {
    ("cardiac_mineralization_20M", 12, "c12s861"): "Cardiac min. 20 mo, chr12",
    ("cardiac_fibrosis_20M", 7, "c7s1677"): "Cardiac fib. 20 mo, chr7*",
    ("cardiac_fibrosis_20M", 11, "c11s1943"): "Cardiac fib. 20 mo, chr11*",
    ("cardiac_fibrosis_20M", 12, "c12s861"): "Cardiac fib. 20 mo, chr12",
    ("cardiac_fibrosis_12M", 12, "c12s1040"): "Cardiac fib. 12 mo, chr12",
    ("lymphoma_direct_20M", 15, "c15s1922"): "Lymphoma 20 mo, chr15 (91 Mb)",
    ("lymphoma_direct_20M", 15, "c15s1968"): "Lymphoma 20 mo, chr15 (94 Mb)",
    ("lymphoma_direct_20M", 5, "c5s1701"): "Lymphoma 20 mo, chr5",
    ("extra_cardiac_mineralization_12M", 17, "c17s2230"): "Extracardiac min. 12 mo, chr17",
}
focus["label"] = [LABELS[(r.phenotype, int(r.chrom), r.rs)] for r in focus.itertuples()]
focus = focus.sort_values(
    ["calibration_supported", "p_calibrated_family", "mc95_family_low", "p_bonf"],
    ascending=[False, True, True, True],
).reset_index(drop=True)

fig = plt.figure(figsize=(10.8, 7.3))
# Two independent GridSpecs so Panel A spans full width while Panel B has generous left margin for labels
gs_top = GridSpec(1, 1, left=0.07, right=0.975, top=0.935, bottom=0.605)
gs_bot = GridSpec(1, 2, width_ratios=[1.0, 1.08], wspace=0.28, left=0.225, right=0.975, top=0.475, bottom=0.105)

# ---- Panel A: Manhattan plot for cardiac_mineralization_20M ----
axA = fig.add_subplot(gs_top[0, 0])
chr_max = man.groupby("chrom")["pos"].max().to_dict()
gap = 18e6
offset = {}
centers = {}
cur = 0.0
for ch in range(1, 20):
    offset[ch] = cur
    span = chr_max[ch]
    centers[ch] = cur + span / 2.0
    cur += span + gap

man["x"] = [offset[int(c)] + p for c, p in zip(man["chrom"], man["pos"])]
man["neglog10"] = -np.log10(man["p_lrt"])

non_peak = man[~((man["chrom"] == 12) & (man["rs"] == "c12s861"))]
peak = man[(man["chrom"] == 12) & (man["rs"] == "c12s861")]
non_peak_colors = ["#4a6a8a" if int(c) % 2 == 1 else "#9bb0c4" for c in non_peak["chrom"]]

axA.scatter(non_peak["x"], non_peak["neglog10"], c=non_peak_colors, s=11, alpha=0.85, linewidths=0)
axA.scatter(peak["x"], peak["neglog10"], c="#b2182b", s=46, zorder=5, edgecolors="white", linewidths=0.7)

bonf_thresh = -np.log10(0.05 / (57242 * 18))
axA.axhline(bonf_thresh, color="#666666", linestyle="--", linewidth=0.9, zorder=2)
axA.text(cur - gap, bonf_thresh + 0.25, "Analytical 18-phenotype Bonferroni ($p = 4.85\\times 10^{-8}$)",
         ha="right", va="bottom", fontsize=7.6, color="#555555")

px, py = float(peak["x"].iloc[0]), float(peak["neglog10"].iloc[0])
axA.annotate(
    "chr12: 25.47–26.96 Mb (64 SNPs)\n$p_{\\mathrm{LRT}}=7.9\\times 10^{-11}$, cal. family $p=0.0114$",
    xy=(px, py), xytext=(px + 1.45e8, py - 0.50),
    fontsize=8.0, color="#8c1020", fontweight="bold", va="center",
    arrowprops=dict(arrowstyle="->", color="#b2182b", lw=1.0, shrinkA=2, shrinkB=5),
)

axA.set_xticks([centers[c] for c in range(1, 20)])
axA.set_xticklabels([str(c) for c in range(1, 20)])
axA.set_xlim(-gap * 0.6, cur - gap * 0.4)
axA.set_ylim(0, 11.4)
axA.set_xlabel("Autosome (GRCm39)")
axA.set_ylabel("$-\\log_{10}(p_{\\mathrm{LRT}})$")
axA.set_title("A  Genome-wide scan for 20-month cardiac mineralisation (20 strains, 57,242 partitions)",
              loc="left", fontweight="bold", pad=8)

# ---- Panel B: Analytical Bonferroni vs calibrated family p ----
axB = fig.add_subplot(gs_bot[0, 0])
y_pos = np.arange(len(focus))[::-1]
axB.axvline(0.05, color="#666666", linestyle="--", linewidth=0.9, zorder=1)
axB.axvspan(0, 0.05, color="#f4ecec", alpha=0.65, zorder=0)

for idx, r in enumerate(focus.itertuples()):
    y = y_pos[idx]
    col = "#b2182b" if r.calibration_supported else "#355c7d"
    axB.scatter(r.p_bonf, y + 0.14, marker="s", s=26, facecolors="white", edgecolors="#444444", linewidths=1.0, zorder=4)
    axB.plot([r.mc95_family_low, r.mc95_family_high], [y - 0.12, y - 0.12], color=col, lw=1.8, zorder=3)
    axB.scatter(r.p_calibrated_family, y - 0.12, marker="o", s=34, color=col, zorder=5)

axB.set_yticks(y_pos)
axB.set_yticklabels(focus["label"], fontsize=7.9)
axB.set_xlim(-0.02, 1.04)
axB.set_ylim(-0.65, len(focus) - 0.35)
axB.set_xlabel("Family-adjusted probability (19 chromosomes $\\times$ 18 phenotypes)")
axB.set_title("B  Analytical versus parametric-null calibration", loc="left", fontweight="bold", pad=8)

leg_b = [
    Line2D([0], [0], marker="s", color="none", markerfacecolor="white", markeredgecolor="#444444", markersize=5.2, label="Analytical Bonferroni"),
    Line2D([0], [0], marker="o", color="#b2182b", lw=1.6, markersize=5.2, label="Calibrated (supported)"),
    Line2D([0], [0], marker="o", color="#355c7d", lw=1.6, markersize=5.2, label="Calibrated (not supported)"),
]
axB.legend(handles=leg_b, loc="upper right", frameon=True, facecolor="white", edgecolor="#dddddd", fontsize=7.3)
fig.text(0.07, 0.022, "*chr7 and chr11 share the identical five-strain genotype partition ($r^2=1.0$). Error bars in B are exact 95% Monte Carlo intervals.",
         fontsize=7.4, color="#555555")

# ---- Panel C: 20M cardiac mineralisation prevalence by chr12 haplotype ----
axC = fig.add_subplot(gs_bot[0, 1])
sg12 = sg[(sg["phenotype"] == "cardiac_mineralization_20M") & (sg["chrom"] == 12) & (sg["pattern"] == "c12s861")].copy()


def abcc6_status(s):
    if s not in abcc6.index:
        return "uncalled"
    v = abcc6.loc[s, "carrier"]
    if pd.isna(v):
        return "uncalled"
    return "AA" if int(v) == 1 else "GG"


sg12["abcc6_status"] = sg12["strain"].map(abcc6_status)
oop12 = oop[(oop["phenotype"] == "cardiac_mineralization_20M") & (oop["chrom"] == 12) & (oop["rs"] == "c12s861")].copy()

groups_x = [0.0, 1.05, 2.35]

g0 = sg12[sg12["partition_dosage"] == 0].sort_values(["raw", "abcc6_status", "strain"], ascending=[False, True, True]).reset_index(drop=True)
g2 = sg12[sg12["partition_dosage"] == 2].sort_values("raw", ascending=False).reset_index(drop=True)

# Spread MGP alt-haplotype strains cleanly
x0_offs = np.linspace(-0.28, 0.28, len(g0))
x0_map = {}
for j, r in enumerate(g0.itertuples()):
    xj = groups_x[0] + x0_offs[j]
    x0_map[r.strain] = (xj, r.raw * 100.0)
    if r.abcc6_status == "AA":
        axC.scatter(xj, r.raw * 100.0, marker="D", s=40, color="#d95f02", edgecolors="white", linewidths=0.7, zorder=5)
    elif r.abcc6_status == "uncalled":
        axC.scatter(xj, r.raw * 100.0, marker="o", s=34, facecolors="white", edgecolors="#4a6a8a", linewidths=1.1, zorder=4)
    else:
        axC.scatter(xj, r.raw * 100.0, marker="o", s=34, color="#4a6a8a", edgecolors="white", linewidths=0.6, zorder=4)
axC.hlines(g0["raw"].mean() * 100.0, groups_x[0] - 0.32, groups_x[0] + 0.32, colors="#222222", lw=1.9, zorder=6)

# Non-overlapping labels in alt-haplotype group
nx, ny = x0_map["NZO/H1LtJ"]
axC.annotate("NZO/H1LtJ", xy=(nx, ny), xytext=(nx + 0.14, ny + 4.5), fontsize=7.1, color="#333333",
             ha="left", va="center", arrowprops=dict(arrowstyle="-", color="#777777", lw=0.6))
sx, sy = x0_map["129S1/SvImJ"]
axC.annotate("129S1/SvImJ", xy=(sx, sy + 0.8), xytext=(-0.22, 30.5), fontsize=7.1, color="#b34d00",
             ha="center", va="bottom", arrowprops=dict(arrowstyle="-", color="#d95f02", lw=0.75))
cx, cy = x0_map["C3H/HeJ"]
axC.annotate("C3H/HeJ", xy=(cx, cy + 0.8), xytext=(0.24, 20.5), fontsize=7.1, color="#b34d00",
             ha="center", va="bottom", arrowprops=dict(arrowstyle="-", color="#d95f02", lw=0.75))

# MGP reference-haplotype strains (n = 5)
g2_layout = {
    "KK/HlJ": (-0.08, -0.07, 0.0, "right"),
    "BALB/cByJ": (0.04, -0.07, 0.0, "right"),
    "DBA/2J": (-0.12, -0.07, 3.0, "right"),
    "C57BL/10J": (0.08, 0.07, -1.5, "left"),
    "A/J": (-0.06, -0.07, 0.0, "right"),
}
axC.hlines(g2["raw"].mean() * 100.0, groups_x[1] - 0.30, groups_x[1] + 0.30, colors="#222222", lw=1.9, zorder=3)
for r in g2.itertuples():
    ox, tx, ty, ha = g2_layout[r.strain]
    xj = groups_x[1] + ox
    is_aa = r.abcc6_status == "AA"
    axC.scatter(xj, r.raw * 100.0, marker="D" if is_aa else "o", s=44,
                color="#d95f02" if is_aa else "#b2182b", edgecolors="white", linewidths=0.7, zorder=5)
    axC.text(xj + tx, r.raw * 100.0 + ty, r.strain, fontsize=7.2,
             color="#b34d00" if is_aa else "#8c1020", va="center", ha=ha)
axC.text(groups_x[1] + 0.31, g2["raw"].mean() * 100.0, "mean\n46.5%", fontsize=6.7, color="#333333", va="center", ha="left")

# Divider & out-of-panel Ren et al. strains
axC.axvline(1.75, color="#bbbbbb", linestyle=":", lw=1.0)
for st, lbl, ox, ty in [
    ("P/J", "P/J\n(43/43 ref, 0/16)", -0.22, 16.5),
    ("MRL/MpJ", "MRL/MpJ\n(32/43 ref, 0/15)", 0.22, 31.0),
]:
    row = oop12[oop12["strain"] == st].iloc[0]
    xj = groups_x[2] + ox
    axC.scatter(xj, row.equal_sex_prevalence * 100.0, marker="^", s=46, color="#2b8cbe", edgecolors="white", linewidths=0.7, zorder=5)
    axC.annotate(lbl, xy=(xj, 1.2), xytext=(xj, ty), fontsize=7.0, color="#1d5f82", ha="center", va="bottom",
                 arrowprops=dict(arrowstyle="-", color="#2b8cbe", lw=0.75))

axC.set_xticks(groups_x)
axC.set_xticklabels(["MGP alt.\nhaplotype\n(n = 15)", "MGP ref.\nhaplotype\n(n = 5)", "Out-of-panel\nlong-read\n(n = 2)"])
axC.set_xlim(-0.52, 2.92)
axC.set_ylim(-4.5, 78)
axC.set_ylabel("20-month cardiac mineralisation (%)")
axC.set_title("C  Strain prevalence by chr12 haplotype", loc="left", fontweight="bold", pad=8)

leg_c = [
    Line2D([0], [0], marker="D", color="none", markerfacecolor="#d95f02", markeredgecolor="white", markersize=5.8, label="Abcc6 A/A carrier"),
    Line2D([0], [0], marker="o", color="none", markerfacecolor="#b2182b", markeredgecolor="white", markersize=5.8, label="Abcc6 G/G (MGP ref. hap.)"),
    Line2D([0], [0], marker="o", color="none", markerfacecolor="#4a6a8a", markeredgecolor="white", markersize=5.8, label="Abcc6 G/G (MGP alt. hap.)"),
    Line2D([0], [0], marker="o", color="none", markerfacecolor="white", markeredgecolor="#4a6a8a", markersize=5.2, label="Abcc6 FI=0 (SM/J, MGP alt.)"),
    Line2D([0], [0], marker="^", color="none", markerfacecolor="#2b8cbe", markeredgecolor="white", markersize=5.8, label="Out-of-panel long-read"),
]
axC.legend(handles=leg_c, loc="upper right", frameon=True, facecolor="white", edgecolor="#dddddd", fontsize=6.7)

for ext in ("pdf", "png"):
    fig.savefig(OUT / f"gwas_calibration.{ext}", dpi=200,
                metadata={"CreationDate": None, "ModDate": None} if ext == "pdf" else None)
plt.close(fig)
print("Generated", OUT / "gwas_calibration.pdf")
