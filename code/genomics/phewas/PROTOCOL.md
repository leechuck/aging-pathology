# Ontology-wide phenome scan (exploratory discovery analysis)

Fixed 8 December 2026, before any phenome-wide association result was computed. This extends, and does not replace, the 18-trait primary analysis in `../association/PROTOCOL.md`. It is hypothesis-generating; nothing here is a confirmed locus without independent replication.

## Traits

- Unit: one PAMT class (MA anatomy × MPATH lesion), from the archived, reasoned PAMT hierarchy (`code/data/hierarchy_pamt_term2term.txt`, parent → child).
- A mouse is positive for a class if any included diagnosis in `code/results/reanalysis/diagnoses.tsv` is that class or one of its descendants (ontology closure). Direct and aggregated classes are therefore both tested.
- Cohorts 12M and 20M separately, primary panel (24 MGP strains, CAST excluded), as in the primary analysis. Both sexes, except that a class whose positives are all of one sex is still analysed with both sexes (sex-specific traits are a later sensitivity analysis).
- Strain summary: Anscombe arcsine-square-root of each sex-specific proportion, equal-sex average, sampling weight Σ w²/n; at least three mice per sex; at least 12 strains.
- Eligibility: at least 5 strains with a positive mouse at that age. The root class (any lesion anywhere) is dropped because nearly every mouse is positive.
- Classes with identical strain-level trait vectors within an age are tested once; aliases are recorded.

## Model

Identical to the corrected primary model: y = μ + βg + u + e, Var = σg²·Kc + σe²·D, Kc the LOCO relatedness matrix centred in the phenotype sample, D the normalised sampling-variance weights. Profile maximum-likelihood ratio test, χ²₁. Genotype partitions: exact chromosome-specific strain partitions with at least five homozygous strains per allele in the phenotype sample. Implementation: a vectorised NumPy profile-likelihood (grid of 100 log-spaced variance ratios in [1e-5, 1e5] followed by golden-section refinement), validated against the archived GEMMA corrected scans for all 16 eligible primary phenotypes before use.

## Calibration and multiplicity

1. Per chromosome × trait unit: 999 parametric null simulations from the fitted LOCO null model; chromosome minimum p for each draw (grid statistic refined for the 20 best partitions per draw). Empirical chromosome p = (1 + exceedances)/(1 + draws). A Beta(a, b) distribution is fitted by maximum likelihood to the simulated minima (as in FastQTL) to extrapolate below 1/1000.
2. Per-trait genome-wide p = min(1, 19 × chromosome p) for the best chromosome (same rule as the primary analysis).
3. Across traits: Benjamini–Hochberg FDR over all tested (deduplicated) traits and both ages is the primary phenome-wide criterion (q ≤ 0.05); Bonferroni over the effective number of traits (Galwey) is reported as a stricter family-wise criterion. Units with zero exceedances in 999 draws and a Beta-extrapolated p that could change a decision receive 29,999 additional draws.

## Ontology aggregation (enrichment-style summary)

Significant or suggestive (genome-wide p ≤ 0.05) trait–partition hits are grouped into loci (same chromosome, overlapping or within 2 Mb, or identical partition). For each locus we report the set of ontology classes hit and whether hits concentrate in one branch (anatomy or lesion subtree) more than expected from the number of traits in that branch (hypergeometric, against all tested traits). This is descriptive.

## Robustness for any trait passing FDR

Per-variant refit, leave-one-strain-out, cross-chromosome aliases, and agreement with the 18-trait primary analysis where traits overlap. Known-locus comparison against MGI QTL records and the literature index follows.
