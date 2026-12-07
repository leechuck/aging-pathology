"""Post-calibration diagnostics for the corrected genome-wide association workflow.

Computes genome-wide inflation and null variance diagnostics across all 304
chromosome-phenotype models, and for every calibrated-supported, precision-
extended, or analytical candidate partition runs:
  1. Conventional per-variant GEMMA refits directly from filtered MGP BCF SNPs;
  2. Genome-wide cross-chromosome partition aliasing (exact and 1-strain LD);
  3. Profile-ML residual and normality diagnostics;
  4. Independent long-read SNP concordance (Ren et al., excluding disputed
     C57L/J and LP/J samples) plus descriptive out-of-panel MRL/MpJ and P/J
     genotypes paired with their fixed-age pathology;
  5. Pinned Ensembl 113 GRCm39 variant-to-gene/exon/CDS annotation and an
     explicit LD-aware enrichment estimability assessment.
"""
from pathlib import Path
import csv, gzip, json, os, re, subprocess
import numpy as np
import pandas as pd
from scipy.stats import chi2, shapiro
from weighted_gemma import prepare, run
from profile_lmm import fit_profile, lrt

os.environ["OPENBLAS_CORETYPE"] = "Barcelona"

ROOT = Path("work/association/corrected")
CAL = Path("work/calibration-corrected")
OUT = Path("work/diagnostics-corrected")
OUT.mkdir(parents=True, exist_ok=True)


def parse_gemma_log(path: Path) -> dict:
    txt = path.read_text()
    def val(key):
        m = re.search(r"^## " + re.escape(key) + r" =\s*([-+0-9.eE]+)", txt, re.M)
        return float(m[1]) if m else np.nan
    return dict(
        vg_null=val("vg estimate in the null model"),
        ve_null=val("ve estimate in the null model"),
        l_remle_null=val("remle log-likelihood in the null model"),
        l_mle_null=val("mle log-likelihood in the null model"),
    )


def compute_lambda_gc(pvals: np.ndarray) -> float:
    p = np.asarray(pvals, float)
    p = p[np.isfinite(p) & (p > 0) & (p <= 1)]
    if len(p) == 0:
        return float("nan")
    return float(np.median(chi2.isf(p, 1)) / chi2.ppf(0.5, 1))


def load_model_and_phenotype_diagnostics():
    cal = pd.read_csv(CAL / "chromosome_calibration.tsv", sep="\t")
    assert len(cal) == 304 and not cal.extend_required.any(), "Complete precision calibration first"
    analytical = pd.read_csv(ROOT / "summary/analytical_candidates_pending_calibration.tsv", sep="\t")
    calibrated = pd.read_csv(ROOT / "summary/calibrated_candidates.tsv", sep="\t")
    model_rows = []
    pheno_pvals = {}
    for u in cal.itertuples():
        folder = ROOT / f"chr{u.chrom}" / u.phenotype
        assoc = pd.read_csv(folder / "scan.assoc.txt", sep="\t")
        loginfo = parse_gemma_log(folder / "scan.log.txt")
        start = 1000 if u.replicates == 29999 else 0
        sim_meta = json.loads((folder / f"null_{start:06d}_{u.replicates:06d}" / "summary.json").read_text())
        pvals = assoc.p_lrt.to_numpy(float)
        pheno_pvals.setdefault(u.phenotype, []).append(pvals)
        model_rows.append(dict(
            phenotype=u.phenotype,
            chrom=int(u.chrom),
            n_strains=int(sim_meta["n_strains"]),
            n_partitions=len(assoc),
            lambda_gc=compute_lambda_gc(pvals),
            vg_null=loginfo["vg_null"],
            ve_null=loginfo["ve_null"],
            transformed_vg_share=loginfo["vg_null"] / (loginfo["vg_null"] + loginfo["ve_null"]),
            observed_min_p=float(u.observed_min_p),
            replicates=int(u.replicates),
            exceedances=int(u.exceedances),
            chromosome_p=float(u.chromosome_p),
            family_p=float(u.family_p),
            family_mc95_low=float(u.family_mc95_low),
            family_mc95_high=float(u.family_mc95_high),
            finer_grid_replicates=int(sim_meta.get("finer_grid_replicates", 0)),
            profile_recovery_tests=int(sim_meta.get("profile_recovery_tests", 0)),
            elapsed_seconds=float(u.elapsed_seconds),
        ))
    mdf = pd.DataFrame(model_rows)
    mdf.to_csv(OUT / "model_diagnostics.tsv", sep="\t", index=False)

    prows = []
    for pheno, grp in mdf.groupby("phenotype"):
        all_p = np.concatenate(pheno_pvals[pheno])
        n_ana = int((analytical.phenotype == pheno).sum()) if len(analytical) else 0
        n_cal = int((calibrated.phenotype == pheno).sum()) if len(calibrated) else 0
        best = grp.sort_values(["family_mc95_high", "family_p", "observed_min_p"]).iloc[0]
        prows.append(dict(
            phenotype=pheno,
            n_strains=int(best.n_strains),
            total_partitions=len(all_p),
            lambda_gc=compute_lambda_gc(all_p),
            median_chr_lambda_gc=float(grp.lambda_gc.median()),
            min_p_lrt=float(all_p.min()),
            best_chrom=int(best.chrom),
            best_replicates=int(best.replicates),
            best_exceedances=int(best.exceedances),
            best_family_p=float(best.family_p),
            best_family_mc95_low=float(best.family_mc95_low),
            best_family_mc95_high=float(best.family_mc95_high),
            n_precision_chroms=int((grp.replicates == 29999).sum()),
            n_analytical_candidates=n_ana,
            n_calibrated_supported=n_cal,
        ))
    pdf = pd.DataFrame(prows)
    pdf.to_csv(OUT / "phenotype_diagnostics.tsv", sep="\t", index=False)
    return cal, analytical, calibrated, mdf, pdf


def build_focus_set(cal, analytical, calibrated):
    rows = {}
    ana_keys = set(zip(analytical.phenotype, analytical.chrom.astype(int), analytical.rs)) if len(analytical) else set()
    cal_keys = set(zip(calibrated.phenotype, calibrated.chrom.astype(int), calibrated.rs)) if len(calibrated) else set()
    prec_units = cal[cal.replicates == 29999]

    def add_partition(pheno, chrom, rs, reason):
        key = (pheno, int(chrom), rs)
        if key in rows:
            rows[key]["selection_sources"].add(reason)
            return
        folder = ROOT / f"chr{int(chrom)}" / pheno
        cal_df = pd.read_csv(folder / "calibrated.assoc.tsv.gz", sep="\t")
        hit = cal_df[cal_df.rs == rs]
        assert len(hit) == 1, (key, len(hit))
        h = hit.iloc[0]
        rows[key] = dict(
            phenotype=pheno,
            chrom=int(chrom),
            rs=rs,
            beta=float(h.beta),
            se=float(h.se),
            p_lrt=float(h.p_lrt),
            p_wald=float(h.p_wald),
            l_remle=float(h.l_remle),
            l_mle=float(h.l_mle),
            bootstrap_replicates=int(h.bootstrap_replicates),
            null_exceedances=int(h.null_exceedances),
            p_calibrated_family=float(h.p_calibrated_family),
            mc95_family_low=float(h.mc95_family_low),
            mc95_family_high=float(h.mc95_family_high),
            calibration_supported=bool(h.calibration_supported),
            analytical_candidate=(key in ana_keys),
            precision_extended=(len(prec_units[(prec_units.phenotype == pheno) & (prec_units.chrom == int(chrom))]) > 0),
            selection_sources={reason},
        )

    for r in calibrated.itertuples():
        add_partition(r.phenotype, r.chrom, r.rs, "calibrated_supported")
    for r in analytical.itertuples():
        add_partition(r.phenotype, r.chrom, r.rs, "analytical_bonferroni")
    for u in prec_units.itertuples():
        folder = ROOT / f"chr{int(u.chrom)}" / u.phenotype
        assoc = pd.read_csv(folder / "scan.assoc.txt", sep="\t").sort_values("p_lrt")
        add_partition(u.phenotype, u.chrom, assoc.iloc[0].rs, "precision_unit_min")

    out_rows = []
    for k in sorted(rows):
        d = dict(rows[k])
        d["selection_sources"] = ";".join(sorted(d["selection_sources"]))
        out_rows.append(d)
    fdf = pd.DataFrame(out_rows)
    fdf.to_csv(OUT / "focus_candidates.tsv", sep="\t", index=False)
    return fdf


def extract_partition_variants(pheno: str, chrom: int, rs: str, beta: float) -> pd.DataFrame:
    folder = ROOT / f"chr{chrom}" / pheno
    pm = pd.read_csv(folder / "pattern_mapping.tsv", sep="\t")
    pm = pm[pm.tested_pattern == rs]
    lookup = pm.set_index("full_pattern").to_dict("index")
    rows = []
    with gzip.open(ROOT / f"chr{chrom}" / "loci.tsv.gz", "rt") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row["full_pattern"] not in lookup:
                continue
            m = lookup[row["full_pattern"]]
            row["pos"] = int(row["pos"])
            row["chrom"] = str(row["chrom"]).removeprefix("chr")
            row["phenotype"] = pheno
            row["pattern"] = rs
            row["alt_beta"] = beta * int(row["orientation"]) * int(m["orientation"])
            rows.append(row)
    assert rows, (pheno, chrom, rs)
    return pd.DataFrame(rows).sort_values("pos").reset_index(drop=True)


def run_per_variant_verification(fdf: pd.DataFrame):
    refit_root = OUT / "per_variant_refits"
    refit_root.mkdir(exist_ok=True)
    summary_rows = []
    all_variants = {}
    for r in fdf.itertuples():
        vdf = extract_partition_variants(r.phenotype, r.chrom, r.rs, r.beta)
        all_variants[(r.phenotype, r.chrom, r.rs)] = vdf
        folder = ROOT / f"chr{r.chrom}" / r.phenotype
        tab = pd.read_csv(folder / "phenotype_order.tsv", sep="\t")
        samples = tab.vcf_sample.tolist()
        K = np.loadtxt(folder / "kinship.txt")
        y = np.loadtxt(folder / "phenotype.txt")
        w = np.loadtxt(folder / "weights.txt")

        reg_file = refit_root / f"chr{r.chrom}_{r.phenotype}_{r.rs}.regions.tsv"
        with reg_file.open("w") as f:
            for pos in sorted(vdf.pos.unique()):
                f.write(f"{r.chrom}\t{pos}\n")
        bcf = f"work/mgp/chr{r.chrom}.bcf"
        cmd = ["bcftools", "query", "-s", ",".join(samples), "-R", str(reg_file),
               "-f", "%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n", bcf]
        out_txt = subprocess.check_output(cmd, text=True)
        wanted = {(str(row.chrom), int(row.pos), row.ref, row.alt): row for row in vdf.itertuples()}
        genos = {}
        expected_beta = {}
        for line in out_txt.splitlines():
            ch, pos, ref, alt, *gts = line.split("\t")
            key = (ch.removeprefix("chr"), int(pos), ref, alt)
            if key not in wanted:
                continue
            vid = f"chr{key[0]}_{key[1]}_{ref}_{alt}"
            dos = []
            for gt in gts:
                if gt in ("0/0", "0|0"):
                    dos.append(0.0)
                elif gt in ("1/1", "1|1"):
                    dos.append(2.0)
                else:
                    raise ValueError(f"Unexpected genotype {gt} at {vid}")
            genos[vid] = np.asarray(dos, float)
            expected_beta[vid] = float(wanted[key].alt_beta)
        assert len(genos) == len(wanted), (r.phenotype, r.chrom, r.rs, len(genos), len(wanted))
        work_dir = refit_root / f"chr{r.chrom}_{r.phenotype}_{r.rs}"
        prepare(work_dir, y, K, w / w.mean(), genos)
        run(work_dir, prefix="per_variant", mode=4, regions=100)
        res = pd.read_csv(work_dir / "per_variant.assoc.txt", sep="\t")
        assert len(res) == len(genos)
        p_rel = np.abs(res.p_lrt.to_numpy() - r.p_lrt) / max(r.p_lrt, 1e-300)
        exp_b = np.array([expected_beta[sid] for sid in res.rs])
        b_abs = np.abs(res.beta.to_numpy() - exp_b)
        passed = bool(
            np.allclose(res.p_lrt.to_numpy(), r.p_lrt, rtol=1e-5, atol=1e-12)
            and np.allclose(res.beta.to_numpy(), exp_b, rtol=1e-4, atol=1e-7)
        )
        assert passed, (r.phenotype, r.chrom, r.rs, float(p_rel.max()), float(b_abs.max()))
        summary_rows.append(dict(
            phenotype=r.phenotype,
            chrom=int(r.chrom),
            rs=r.rs,
            calibration_supported=bool(r.calibration_supported),
            n_variants_checked=len(res),
            partition_p_lrt=float(r.p_lrt),
            max_variant_p_rel_diff=float(p_rel.max()),
            max_variant_beta_abs_diff=float(b_abs.max()),
            all_variants_passed=passed,
        ))
    pvdf = pd.DataFrame(summary_rows)
    pvdf.to_csv(OUT / "per_variant_verification.tsv", sep="\t", index=False)
    return pvdf, all_variants


def run_cross_chromosome_aliasing(fdf: pd.DataFrame):
    alias_rows = []
    # Cache per-phenotype genotypes and assoc tables across chromosomes
    for pheno, grp in fdf.groupby("phenotype"):
        # Load strain order once
        first_chrom = int(grp.iloc[0].chrom)
        strains = pd.read_csv(ROOT / f"chr{first_chrom}" / pheno / "phenotype_order.tsv", sep="\t").strain.tolist()
        n = len(strains)
        targets = {}
        for r in grp.itertuples():
            folder = ROOT / f"chr{r.chrom}" / pheno
            with gzip.open(folder / "genotypes.txt.gz", "rt") as f:
                for line in f:
                    sid, a, b, *g = line.rstrip().split(",")
                    if sid == r.rs:
                        targets[(int(r.chrom), r.rs)] = np.array([int(x) for x in g], dtype=int)
                        break
        for ch in range(1, 20):
            folder = ROOT / f"chr{ch}" / pheno
            assoc = pd.read_csv(folder / "scan.assoc.txt", sep="\t").set_index("rs")
            pm = pd.read_csv(folder / "pattern_mapping.tsv", sep="\t")
            loci_df = None
            pm_by_pat = pm.groupby("tested_pattern")["full_pattern"].apply(set).to_dict()
            with gzip.open(folder / "genotypes.txt.gz", "rt") as f:
                for line in f:
                    sid, a, b, *g = line.rstrip().split(",")
                    vec = np.array([int(x) for x in g], dtype=int)
                    for (t_ch, t_rs), tvec in targets.items():
                        d_same = int(np.sum(vec != tvec))
                        d_flip = n - d_same
                        hdist = min(d_same, d_flip)
                        if hdist <= 1:
                            if loci_df is None:
                                loci_df = pd.read_csv(ROOT / f"chr{ch}" / "loci.tsv.gz", sep="\t", usecols=["pos", "full_pattern"])
                            fps = pm_by_pat[sid]
                            pos = loci_df.loc[loci_df.full_pattern.isin(fps), "pos"].astype(int)
                            r_corr = float(np.corrcoef(tvec, vec)[0, 1])
                            diff_strain = ""
                            if hdist == 1:
                                diff_idx = int(np.where((vec != tvec) if d_same == 1 else (vec == tvec))[0][0])
                                diff_strain = strains[diff_idx]
                            alias_rows.append(dict(
                                phenotype=pheno,
                                query_chrom=t_ch,
                                query_rs=t_rs,
                                match_chrom=ch,
                                match_rs=sid,
                                same_locus=(t_ch == ch and t_rs == sid),
                                hamming_distance=hdist,
                                r2=r_corr * r_corr,
                                differing_strain=diff_strain,
                                match_p_lrt=float(assoc.loc[sid, "p_lrt"]),
                                match_n_variants=int(len(pos)),
                                match_first_pos=int(pos.min()),
                                match_last_pos=int(pos.max()),
                            ))
    adf = pd.DataFrame(alias_rows).sort_values(["phenotype", "query_chrom", "query_rs", "hamming_distance", "match_chrom", "match_first_pos"])
    adf.to_csv(OUT / "cross_chromosome_aliasing.tsv", sep="\t", index=False)
    return adf


def run_residual_diagnostics(fdf: pd.DataFrame):
    diag_rows = []
    strain_rows = []
    for r in fdf.itertuples():
        folder = ROOT / f"chr{r.chrom}" / r.phenotype
        y = np.loadtxt(folder / "y.whitened.txt")
        C = np.loadtxt(folder / "covariates.whitened.txt", ndmin=2)
        U = np.loadtxt(folder / "eigenvectors.txt")
        d = np.loadtxt(folder / "eigenvalues.txt")
        tab = pd.read_csv(folder / "phenotype_order.tsv", sep="\t")
        g_white = None
        with (folder / "genotypes.whitened.txt").open() as f:
            for line in f:
                sid, a, b, *vals = line.rstrip().split(",")
                if sid == r.rs:
                    g_white = np.asarray(vals, float)
                    break
        assert g_white is not None
        raw_g = None
        with gzip.open(folder / "genotypes.txt.gz", "rt") as f:
            for line in f:
                sid, a, b, *vals = line.rstrip().split(",")
                if sid == r.rs:
                    raw_g = np.asarray(vals, int)
                    break
        null_fit = fit_profile(y, C, U, d)
        X_alt = np.column_stack([C, g_white])
        alt_fit = fit_profile(y, X_alt, U, d)
        res_lrt = lrt(y, C, g_white, U, d, null_fit=null_fit)
        assert np.isclose(res_lrt["p_lrt"], r.p_lrt, rtol=1e-4, atol=1e-12), (r.phenotype, r.rs, res_lrt["p_lrt"], r.p_lrt)
        # Standardized decorrelated residuals under alternative model
        h_alt = 1.0 + alt_fit["lambda_ratio"] * d
        r_dec = (U.T @ (y - X_alt @ alt_fit["beta"])) / np.sqrt(alt_fit["ve"] * h_alt)
        # Back-transformed whitened-space residuals per strain (for strain-level leverage/outlier inspection)
        # Also compute exact V^{-1/2} symmetric square root standardized residuals in strain order
        V_inv_half = (U / np.sqrt(alt_fit["ve"] * h_alt)) @ U.T
        r_sym = V_inv_half @ (y - X_alt @ alt_fit["beta"])
        sw_stat, sw_p = shapiro(r_dec)
        sw_sym_stat, sw_sym_p = shapiro(r_sym)
        diag_rows.append(dict(
            phenotype=r.phenotype,
            chrom=int(r.chrom),
            rs=r.rs,
            calibration_supported=bool(r.calibration_supported),
            gemma_p_lrt=float(r.p_lrt),
            profile_ml_p_lrt=float(res_lrt["p_lrt"]),
            profile_ml_lrt_stat=float(res_lrt["lrt"]),
            null_lambda=float(null_fit["lambda_ratio"]),
            alt_lambda=float(alt_fit["lambda_ratio"]),
            null_ve=float(null_fit["ve"]),
            alt_ve=float(alt_fit["ve"]),
            shapiro_dec_w=float(sw_stat),
            shapiro_dec_p=float(sw_p),
            shapiro_sym_w=float(sw_sym_stat),
            shapiro_sym_p=float(sw_sym_p),
            max_abs_std_resid_sym=float(np.abs(r_sym).max()),
            max_resid_strain=str(tab.iloc[int(np.argmax(np.abs(r_sym)))].strain),
        ))
        for i, trow in enumerate(tab.itertuples()):
            strain_rows.append(dict(
                phenotype=r.phenotype,
                chrom=int(r.chrom),
                rs=r.rs,
                strain=trow.strain,
                n_mice=int(trow.n),
                positive_mice=int(trow.positive),
                raw_value=float(trow.raw),
                transformed_y=float(trow.y),
                partition_dosage=int(raw_g[i]),
                std_resid_sym=float(r_sym[i]),
            ))
    rdf = pd.DataFrame(diag_rows)
    rdf.to_csv(OUT / "residual_diagnostics.tsv", sep="\t", index=False)
    pd.DataFrame(strain_rows).to_csv(OUT / "strain_residuals.tsv", sep="\t", index=False)
    return rdf


def run_long_read_concordance(fdf: pd.DataFrame, all_variants: dict):
    lr_cov = pd.read_csv("code/data/genomics/metadata/long_read_inference_coverage.tsv", sep="\t")
    eligible_lr = set(lr_cov.loc[lr_cov.eligible == 1, "study_strain"])
    order = pd.read_csv("code/results/genomics/snp-audit/snps_sample_order.tsv", sep="\t")
    lr_strains = order.strain.tolist()
    lr_idx = {s: i for i, s in enumerate(lr_strains)}

    # Gather all candidate keys needed from snps_eligible_markers.tsv.gz in one pass
    wanted_keys = set()
    for vdf in all_variants.values():
        for row in vdf.itertuples():
            wanted_keys.add((str(row.chrom), int(row.pos), row.ref, row.alt))

    lr_hits = {}
    with gzip.open("code/results/genomics/snp-audit/snps_eligible_markers.tsv.gz", "rt") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            key = (row["chrom"].removeprefix("chr"), int(row["pos"]), row["ref"], row["alt"])
            if key in wanted_keys:
                lr_hits[key] = row["dosages"]

    # Also build pathology summaries for out-of-panel exact Ren strains (MRL/MpJ, P/J)
    m = pd.read_csv("code/results/extensions/endpoints.tsv", sep="\t", dtype={"mouse": str})
    d_diag = pd.read_csv("code/results/reanalysis/diagnoses.tsv", sep="\t", dtype={"mouse": str})
    m["lymphoma_direct"] = m.mouse.isin(set(d_diag.loc[d_diag.MPATH == "MPATH_513", "mouse"])).astype(int)

    conc_rows = []
    oop_rows = []
    for r in fdf.itertuples():
        vdf = all_variants[(r.phenotype, r.chrom, r.rs)]
        folder = ROOT / f"chr{r.chrom}" / r.phenotype
        tab = pd.read_csv(folder / "phenotype_order.tsv", sep="\t")
        mgp_strains = tab.strain.tolist()
        shared_valid = sorted(set(mgp_strains) & eligible_lr & set(lr_strains))
        excluded_disputed = sorted(set(mgp_strains) & {"C57L/J", "LP/J"})

        # Get MGP dosage for each variant directly from BCF via per_variant_refits regions
        reg_file = OUT / "per_variant_refits" / f"chr{r.chrom}_{r.phenotype}_{r.rs}.regions.tsv"
        bcf = f"work/mgp/chr{r.chrom}.bcf"
        samples = tab.vcf_sample.tolist()
        out_txt = subprocess.check_output(
            ["bcftools", "query", "-s", ",".join(samples), "-R", str(reg_file),
             "-f", "%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n", bcf],
            text=True,
        )
        mgp_calls = {}
        for line in out_txt.splitlines():
            ch, pos, ref, alt, *gts = line.split("\t")
            key = (ch.removeprefix("chr"), int(pos), ref, alt)
            mgp_calls[key] = {s: (0 if gt in ("0/0", "0|0") else 2) for s, gt in zip(mgp_strains, gts)}

        n_matched_vars = 0
        n_calls = 0
        n_agree = 0
        n_alt_group_shared = set()
        n_ref_group_shared = set()
        oop_calls = {s: [] for s in ["MRL/MpJ", "P/J"]}
        for row in vdf.itertuples():
            key = (str(row.chrom), int(row.pos), row.ref, row.alt)
            if key not in lr_hits:
                continue
            n_matched_vars += 1
            dos = lr_hits[key]
            mc = mgp_calls[key]
            # Orientation of variant relative to phenotype high-risk allele (alt_beta > 0 means ALT=2 is risk)
            risk_gt = 2 if row.alt_beta > 0 else 0
            for s in shared_valid:
                lgt = int(dos[lr_idx[s]])
                mgt = mc[s]
                n_calls += 1
                if lgt == mgt:
                    n_agree += 1
                if mgt == risk_gt:
                    n_alt_group_shared.add(s)
                else:
                    n_ref_group_shared.add(s)
            for s in ["MRL/MpJ", "P/J"]:
                if s in lr_idx:
                    lgt = int(dos[lr_idx[s]])
                    oop_calls[s].append(1 if lgt == risk_gt else 0)

        conc_rows.append(dict(
            phenotype=r.phenotype,
            chrom=int(r.chrom),
            rs=r.rs,
            calibration_supported=bool(r.calibration_supported),
            n_mgp_variants=len(vdf),
            n_variants_in_eligible_longread=n_matched_vars,
            n_validated_shared_strains=len(shared_valid),
            excluded_disputed_strains=";".join(excluded_disputed),
            n_shared_risk_allele_strains=len(n_alt_group_shared),
            n_shared_nonrisk_allele_strains=len(n_ref_group_shared),
            total_genotype_comparisons=n_calls,
            exact_agreements=n_agree,
            concordance_rate=(n_agree / n_calls) if n_calls else np.nan,
        ))
        endpoint, age = r.phenotype.rsplit("_", 1)
        if age in ("12M", "20M"):
            for s in ["MRL/MpJ", "P/J"]:
                sub = m[(m.strain == s) & (m.cohort == age)]
                if endpoint == "bone_fibro_osseous":
                    sub = sub[sub.sex == "F"]
                n_f = int((sub.sex == "F").sum())
                n_m = int((sub.sex == "M").sum())
                prev_f = float(sub.loc[sub.sex == "F", endpoint].mean()) if n_f else np.nan
                prev_m = float(sub.loc[sub.sex == "M", endpoint].mean()) if n_m else np.nan
                eq_prev = float(np.nanmean([prev_f, prev_m])) if (n_f or n_m) else np.nan
                calls_list = oop_calls[s]
                oop_rows.append(dict(
                    phenotype=r.phenotype,
                    chrom=int(r.chrom),
                    rs=r.rs,
                    strain=s,
                    n_lr_variants_checked=len(calls_list),
                    frac_risk_haplotype=float(np.mean(calls_list)) if calls_list else np.nan,
                    n_female=n_f,
                    n_male=n_m,
                    female_prevalence=prev_f,
                    male_prevalence=prev_m,
                    equal_sex_prevalence=eq_prev,
                ))
    cdf = pd.DataFrame(conc_rows)
    cdf.to_csv(OUT / "long_read_concordance.tsv", sep="\t", index=False)
    odf = pd.DataFrame(oop_rows)
    odf.to_csv(OUT / "out_of_panel_strains.tsv", sep="\t", index=False)
    return cdf, odf


def run_gene_annotation_and_enrichment_audit(fdf: pd.DataFrame, all_variants: dict, adf: pd.DataFrame):
    genes = pd.read_csv("work/annotation/genes.tsv", sep="\t")
    genes["chrom_str"] = genes["chrom"].astype(str)
    # Collect exons and CDS intervals on relevant chromosomes in the candidate span +/- 5kb
    needed_spans = {}
    for vdf in all_variants.values():
        ch = str(vdf.chrom.iloc[0])
        needed_spans.setdefault(ch, []).append((int(vdf.pos.min()) - 1000, int(vdf.pos.max()) + 1000))

    exons = {}
    cds = {}
    with gzip.open("work/annotation/Mus_musculus.GRCm39.113.gtf.gz", "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.rstrip().split("\t")
            ch, feat, s, e = parts[0], parts[2], int(parts[3]), int(parts[4])
            if feat not in ("exon", "CDS") or ch not in needed_spans:
                continue
            if not any(s <= hi and e >= lo for lo, hi in needed_spans[ch]):
                continue
            m_gid = re.search(r'gene_id "([^"]+)"', parts[8])
            gid = m_gid[1] if m_gid else ""
            if feat == "exon":
                exons.setdefault(ch, []).append((s, e, gid))
            else:
                cds.setdefault(ch, []).append((s, e, gid))

    var_rows = []
    locus_rows = []
    for r in fdf.itertuples():
        vdf = all_variants[(r.phenotype, r.chrom, r.rs)]
        ch = str(r.chrom)
        ch_genes = genes[genes.chrom_str == ch]
        ch_exons = exons.get(ch, [])
        ch_cds = cds.get(ch, [])

        ov_genes_set = set()
        ov_pc_genes_set = set()
        conseq_counts = {}
        for row in vdf.itertuples():
            pos = int(row.pos)
            ov = ch_genes[(ch_genes.start <= pos) & (ch_genes.end >= pos)]
            in_cds = {gid for s, e, gid in ch_cds if s <= pos <= e}
            in_exon = {gid for s, e, gid in ch_exons if s <= pos <= e}
            if in_cds:
                cls = "CDS"
            elif in_exon:
                cls = "exon_noncoding_or_UTR"
            elif len(ov) and (ov.gene_biotype == "protein_coding").any():
                cls = "intronic_protein_coding"
            elif len(ov):
                cls = "noncoding_gene_body"
            else:
                cls = "intergenic"
            conseq_counts[cls] = conseq_counts.get(cls, 0) + 1
            for g in ov.itertuples():
                ov_genes_set.add((g.gene_id, str(g.gene_name) if pd.notna(g.gene_name) else g.gene_id, g.gene_biotype))
                if g.gene_biotype == "protein_coding":
                    ov_pc_genes_set.add((g.gene_id, str(g.gene_name) if pd.notna(g.gene_name) else g.gene_id))
            var_rows.append(dict(
                phenotype=r.phenotype,
                chrom=int(r.chrom),
                rs=r.rs,
                pos=pos,
                ref=row.ref,
                alt=row.alt,
                alt_beta=float(row.alt_beta),
                annotation_class=cls,
                overlapping_gene_ids=";".join(sorted(ov.gene_id.tolist())),
                overlapping_gene_names=";".join(sorted(str(x) if pd.notna(x) else gid for x, gid in zip(ov.gene_name, ov.gene_id))),
                overlapping_biotypes=";".join(sorted(set(ov.gene_biotype.tolist()))),
            ))

        # Flanking protein-coding genes within +/- 250kb of variant span
        lo, hi = int(vdf.pos.min()), int(vdf.pos.max())
        pc_ch = ch_genes[ch_genes.gene_biotype == "protein_coding"]
        near = pc_ch[(pc_ch.end >= lo - 250000) & (pc_ch.start <= hi + 250000)]
        # Also nearest protein-coding gene regardless of distance
        dists = np.where(pc_ch.end < lo, lo - pc_ch.end, np.where(pc_ch.start > hi, pc_ch.start - hi, 0))
        nearest_idx = int(np.argmin(dists))
        nearest_g = pc_ch.iloc[nearest_idx]
        nearest_dist = int(dists[nearest_idx])

        # Exact cross-chromosome aliases
        exact_aliases = adf[(adf.phenotype == r.phenotype) & (adf.query_chrom == r.chrom) & (adf.query_rs == r.rs) & (adf.hamming_distance == 0) & (~adf.same_locus)]
        locus_rows.append(dict(
            phenotype=r.phenotype,
            chrom=int(r.chrom),
            rs=r.rs,
            calibration_supported=bool(r.calibration_supported),
            n_variants=len(vdf),
            first_pos=lo,
            last_pos=hi,
            span_bp=hi - lo,
            consequence_summary=json.dumps(conseq_counts, sort_keys=True),
            n_overlapping_genes=len(ov_genes_set),
            overlapping_genes=";".join(sorted(f"{nm}({bt})" for _, nm, bt in ov_genes_set)),
            n_overlapping_protein_coding=len(ov_pc_genes_set),
            overlapping_protein_coding=";".join(sorted(nm for _, nm in ov_pc_genes_set)),
            flanking_250kb_protein_coding=";".join(sorted(str(x) for x in near.gene_name.dropna().unique())),
            nearest_protein_coding=f"{nearest_g.gene_name}({nearest_dist}bp)",
            exact_trans_aliases=";".join(f"chr{x.match_chrom}:{x.match_rs}" for x in exact_aliases.itertuples()),
        ))

    pd.DataFrame(var_rows).to_csv(OUT / "variant_gene_annotation.tsv", sep="\t", index=False)
    ldf = pd.DataFrame(locus_rows)
    ldf.to_csv(OUT / "locus_gene_summary.tsv", sep="\t", index=False)

    # Enrichment estimability assessment per phenotype using tested-gene background
    bg_sizes = pd.read_csv("work/tested-genes/summary/background_sizes.tsv", sep="\t").set_index("phenotype")["n_tested_genes"].to_dict()
    cal_only = ldf[ldf.calibration_supported]
    assessment = {}
    for pheno in sorted(bg_sizes):
        sub = cal_only[cal_only.phenotype == pheno]
        # Collapse exact trans-chromosomal aliases into single LD equivalence classes
        visited = set()
        ld_classes = []
        for row in sub.itertuples():
            key = f"chr{row.chrom}:{row.rs}"
            if key in visited:
                continue
            members = {key}
            if row.exact_trans_aliases:
                for al in row.exact_trans_aliases.split(";"):
                    members.add(al)
            visited |= members
            ld_classes.append(sorted(members))
        # Unique tested genes overlapping calibrated variants
        bg = set(pd.read_csv(f"work/tested-genes/summary/{pheno}.tsv", sep="\t").gene_id)
        cal_var_df = pd.DataFrame(var_rows)
        cal_var_df = cal_var_df[(cal_var_df.phenotype == pheno) & cal_var_df.rs.isin(set(sub.rs))]
        ov_tested_gids = set()
        for gstr in cal_var_df.overlapping_gene_ids.dropna():
            for gid in gstr.split(";"):
                if gid and gid in bg:
                    ov_tested_gids.add(gid)
        ov_pc_gids = set(genes.loc[genes.gene_id.isin(ov_tested_gids) & (genes.gene_biotype == "protein_coding"), "gene_id"])
        estimable = len(ld_classes) >= 3 and len(ov_pc_gids) >= 3
        reason = (
            "estimable_requires_locus_aware_enrichment"
            if estimable
            else (
                "no_calibrated_supported_loci"
                if len(ld_classes) == 0
                else f"insufficient_independent_loci_or_coding_genes ({len(ld_classes)} LD-resolved locus class(es), {len(ov_pc_gids)} overlapping protein-coding gene(s), {len(ov_tested_gids)} total overlapping tested gene(s))"
            )
        )
        assessment[pheno] = dict(
            tested_gene_background=int(bg_sizes[pheno]),
            n_calibrated_partitions=int(len(sub)),
            n_ld_resolved_locus_classes=len(ld_classes),
            ld_classes=ld_classes,
            n_overlapping_tested_genes=len(ov_tested_gids),
            n_overlapping_tested_protein_coding=len(ov_pc_gids),
            enrichment_estimable=estimable,
            reason=reason,
        )
    (OUT / "enrichment_assessment.json").write_text(json.dumps(assessment, indent=2) + "\n")
    return ldf, assessment


def main():
    cal, analytical, calibrated, mdf, pdf = load_model_and_phenotype_diagnostics()
    fdf = build_focus_set(cal, analytical, calibrated)
    pvdf, all_variants = run_per_variant_verification(fdf)
    adf = run_cross_chromosome_aliasing(fdf)
    rdf = run_residual_diagnostics(fdf)
    cdf, odf = run_long_read_concordance(fdf, all_variants)
    ldf, assessment = run_gene_annotation_and_enrichment_audit(fdf, all_variants, adf)
    summary = dict(
        models=len(mdf),
        phenotypes=len(pdf),
        focus_partitions=len(fdf),
        calibrated_supported_partitions=int(fdf.calibration_supported.sum()),
        per_variant_all_passed=bool(pvdf.all_variants_passed.all()),
        enrichment_estimable_phenotypes=[k for k, v in assessment.items() if v["enrichment_estimable"]],
    )
    (OUT / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
