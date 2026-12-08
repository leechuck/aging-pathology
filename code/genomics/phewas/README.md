# Ontology-wide phenome scan (exploratory, December 2026)

Exploratory follow-up to the primary genetic analysis; not part of the v1.0.0 manuscript results. Every MA anatomy x MPATH lesion class (with is-a/part-of closure, "any site"/"any lesion" included) at 12 and 20 months, with at least 5 affected strains, is turned into a strain-level trait and scanned with the same corrected weighted mixed model as the primary analysis. The analysis plan is in `PROTOCOL.md`, fixed before results.

Outcome: 2,245 distinct traits; none passes false-discovery control. The chr12 cardiac locus of the primary analysis is the only robust signal.

## Files

- `prepare_traits.py`: builds `work/phewas/traits.tsv` and `trait_index.tsv` from the pathology diagnoses, the endpoint table, MA (`ma.obo`, release 2026-02-24, sha256 `08763431aa6e1bba2592d5a6cbd09d911e5f968e1bdcabda07e3beb6f18c1859`, from http://purl.obolibrary.org/obo/ma.obo, placed at `code/data/ontology/ma.obo`) and the archived MPATH hierarchy.
- `fastlmm.py`: vectorised NumPy reimplementation of the corrected GEMMA model (profile ML, LRT) and of the Gaussian parametric null.
- `validate_against_gemma.py`, `validate_null.py`: compare scans and null draws with the archived GEMMA runs (all 304 scans reproduced, max difference 0.06 log10 units).
- `run_task.py`: scan plus 999 null draws per trait x chromosome; run as a Slurm array with `ibex_scan.sbatch`.
- `summarize.py`: Beta-extrapolated chromosome and genome-wide p-values, BH across traits, Galwey effective number of traits, locus grouping.
- `binomial_null.py`: count-based null (kinship-correlated latent prevalence, binomial mouse counts) for the top traits.
- `ing3_check.py`: direct test of a fixed four-strain partition (BUB/BnJ, SM/J, SWR/J, WSB/EiJ) near *Ing3* on the disc traits.

Inputs not in this repository (pathology tables, MPATH hierarchy, genotype patterns, LOCO kinship) come from the Overleaf reproducibility archives and the primary association workflow (`work/association/corrected/`, `work/kinship/`). Run all scripts from the project root.
