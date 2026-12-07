# Ageing mouse pathology — analysis code

Analysis code, protocols, dependency locks and Slurm workflows accompanying *The pathological landscape of the ageing laboratory mouse*.

This repository contains **code, protocols, environment locks and compact strain-mapping metadata only**; large input datasets, downloaded strain genomes and precomputed result archives are distributed separately (see [Data sources](#data-sources) below).

## Repository structure

- `code/reanalysis/` — Core pathology reanalysis across 1,713 mice from 31 inbred strains: data preparation, ontology semantic audit (`reasoner.groovy`, `semantics.py`), strain enrichment (`enrichment.py`, `enrichment_adjust.R` using FUNC/OntoFUNC), age-associated occurrence and ordinal severity (`age_severity.R`, `age_sensitivity.R`, `ordinal_diagnostics.R`), lesion counts and missing-grade burden bounds (`burden.R`), profile PERMANOVA/dispersion (`profiles.R`, `profile_sensitivity.R`), residual lesion co-occurrence (`cooccurrence.R`), CGD-MDA1 marker relatedness and Yuan2 held-out-strain lifespan prediction (`genotypes.py`, `genetics.R`, `lifespan.R`), tables, biological figures (`biological_figures.py`), validation checks (`validate.py`) and unified runner (`run.py`).
- `code/reanalysis/environment/` — Hash-locked Python (`requirements.lock`) and R (`R-packages.lock.json`, `restore_R.R`) dependency specifications.
- `code/reanalysis/extensions/` — Literature-motivated analyses: neoplastic versus nonneoplastic age decomposition and targeted cardiac/bone/amyloid lesion pairs (`age_pairs.R`), mortality-based relative-age and component-count lifespan validation (`lifespan_relative.R`), and aggregate/provisional individual links to six Mouse Phenome Database (MPD) physiological projects (`fetch.py`, `function_prepare.py`, `function_models.R`, `run.py`, `validate.py`).
- `code/genomics/` — Descriptive susceptibility-allele analyses (*Abcc6* rs32756904 across 23 fixed-age strains and the SJL/J *Hmga1b* structural-variant deletion and MPATH lymphoma scope: `candidate_prepare.py`, `candidate_figures.py`, `audit_sv.py`, `validate_candidates.py`, `replay_candidates.py`) plus retrieval scripts for public strain genomes (`download_*.py`).
- `code/genomics/association/` — Genome-wide common-variant linear mixed-model workflow across 16 eligible fixed-age phenotypes (18 planned families) in 24 MGP REL-2112-v8 GRCm39 strains: BCF filtering (`filter_mgp.py`), PLINK 2 LOCO kinship construction and numerical verification (`prepare_kinship.py`, `validate_kinship.py`), cross-source MGP versus Ren et al. sentinel concordance and CGD-MDA1 strain-identity adjudication (`check_concordance.py`, `resolve_strain_identity.py`), explicitly GLS-whitened and orthogonally rotated GEMMA v0.98.5 mixed models (`weighted_gemma.py`, `rescan_whitened.py`, `profile_lmm.py`), relatedness-aware parametric null calibration (`calibrate_corrected.py`, `summarize_corrected_calibration.py`, `select_calibrated_candidates.py`), robustness and leave-one-strain-out checks (`check_influence_corrected.py`), Ensembl release 113 tested-gene background construction (`prepare_gene_annotation.py`, `prepare_tested_genes.py`), isolated model and simulation replays (`replay_corrected_models.py`, `replay_corrected_simulations.py`), post-calibration diagnostics (`post_calibration_diagnostics.py`), secondary multiplicity summaries (`secondary_multiplicity.py`), and figure generation (`gwas_figure.py`).
- `code/data/genomics/metadata/` — Strain-name alias and inference-coverage tables (`strain_coverage.tsv`, `long_read_strain_coverage.tsv`, `long_read_inference_coverage.tsv`, `mgp_fixed_samples.txt`) and source checksum manifests (`download_manifest.json`, `long_read_manifest.json`, `*.md5`).
- `publication/package.py` and `reproducibility/verify_extract.py` — Packaging and SHA-256 verification scripts for the companion reproducibility ZIP archives.

## Installation

Analyses were executed on Linux using Python 3.11/3.13, R 4.5.0, Java 21, Groovy 4.0.21, PLINK 2 (`2.0.0-a.6.9LM`), `bcftools` 1.16, BEDTools 2.30.0, GEMMA v0.98.5, and the FUNC `category_test` executable from OntoFUNC.

Python environment:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install --require-hashes -r code/reanalysis/environment/requirements.lock
```

R packages:

```bash
Rscript code/reanalysis/environment/restore_R.R
```

## Data sources

Raw datasets and bulk genomes are excluded from this code-only repository and must be retrieved into `code/data/` using the included scripts and manifests:

1. **Pathology export and ontology hierarchies:** Deposited Jackson Laboratory ageing-mouse pathology export and MA, MPATH, and PAMT parent–child files (bundled in the companion manuscript reproducibility archive).
2. **Mouse Phenome Database (MPD):** `CGD-MDA1` marker calls (`code/reanalysis/fetch_genotypes.py`), `Yuan2` individual survival data (`code/reanalysis/fetch_mpd.py`), and six physiological projects (`Xing1`, `Ackert1`, `Korstanje1`, `Seburn2`, `Yuan1`, `Yuan3`; `code/reanalysis/extensions/fetch.py`).
3. **Whole-genome strain variants:** Mouse Genomes Project REL-2112-v8 GRCm39 SNPs and indels, PWD/PhJ NCBI assembly `GCA_029233825.1`, and Ren et al. (2026) long-read SNP/indel/SV calls (Zenodo DOI `10.5281/zenodo.15284878`); pinned URLs and checksums are in `code/data/genomics/metadata/download_manifest.json` and `long_read_manifest.json`.
4. **Gene annotation:** Ensembl release 113 GRCm39 GTF (`code/genomics/association/prepare_gene_annotation.py`).

## Running the workflows

Each stage documents its exact protocol, eligibility criteria and outputs in its local `PROTOCOL.md` and `README.md`:

- **Core pathology reanalysis:** `python3 code/reanalysis/run.py --all` (see `code/reanalysis/README.md`).
- **Literature-driven extensions:** `python3 code/reanalysis/extensions/run.py` (see `code/reanalysis/extensions/README.md`).
- **Descriptive genetic candidates:** `python3 code/genomics/run_candidates.py` (see `code/genomics/README.md`).
- **Genome-wide association and parametric null calibration (Slurm / HPC):** follow the ordered batch workflow in `code/genomics/association/README.md` (`ibex_verify.sbatch` through `ibex_corrected_precision.sbatch`, `ibex_corrected_select_calibrated.sbatch`, `ibex_corrected_simulation_replay.sbatch`, and `ibex_post_calibration_diagnostics.sbatch`), followed by `secondary_multiplicity.py` and `gwas_figure.py`.

## Scope and limitations

- All analyses are exploratory reanalyses of an existing multi-strain ageing survey.
- Per-mouse examined-tissue denominators, the original severity-grading rubric, exact PAMTv2 source axioms and individual pathology–survival linkages were unavailable in the public deposit; missing-grade bounds and sensitivity analyses are retained explicitly throughout.
- In genome-wide strain-panel scans, 20–24 inbred strains represent 20–24 independent genetic backgrounds; parametric null calibration, cross-chromosome aliasing audits and out-of-panel strain checks are integral parts of the workflow rather than optional post-processing.

## Citation

If you use this code, please cite the accompanying manuscript (*The pathological landscape of the ageing laboratory mouse*, Schofield, Sundberg et al.) and the upstream data and software resources (MPATH, MA, MPD, Mouse Genomes Project REL-2112-v8, GEMMA v0.98.5, PLINK 2, FUNC/OntoFUNC, and `vegan`).
