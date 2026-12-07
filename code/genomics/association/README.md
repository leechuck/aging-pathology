# Reproducible genetic analysis of ageing pathology

**Current correction:** native GEMMA `-widv` results are invalidated after a
failed independent weight-contract test. Use `weighted_gemma.py` and
`rescan_whitened.py`, writing `work/association/corrected/`. The default fitting mode of `scan_chromosome.py` and the older null/influence
scripts are superseded. The workflow below names the corrected replacements. Do not interpret
`work/association/primary/` as valid inference or release held old null jobs.


This is an analysis in progress. Completed checks and job outcomes are documented
in `review/IBEX_GENETICS_STATUS.md`; no completed genome-wide discovery analysis
is claimed yet. `PROTOCOL.md` defines the phenotype families, exclusions,
statistical models and interpretation rules.

## Inputs and computation

All new statistical and genotype computations run as Slurm jobs on IBEX under
`/ibex/scratch/projects/c2014/aging-pathology-genetics`. The workstation supplies
previously downloaded, checksum-verified source files. `ibex_transfer.sh` copies
them without deleting destination files. `ibex_setup.sbatch` creates an isolated
Python environment and captures software versions. Python jobs must load the
Python module for its shared libraries and unset `PYTHONPATH` to avoid borrowing
global packages. Standard tools are bcftools 1.16, PLINK 2 and GEMMA 0.98.5.

`verify_inputs.py` checks hashes after transfer. `filter_mgp.py` uses bcftools to
mask low-confidence, heterozygous and missing calls before retaining completely
called polymorphic autosomal SNPs. Its fixture verifies these exclusions.
`prepare_phenotypes.py` exports equal-sex strain summaries, cell counts, variance
weights and explicit eligibility decisions for all 18 planned comparisons.

## Order of operations

1. Verify source files, prepare phenotypes, and run the GEMMA interface fixture.
2. Run the 19-chromosome `ibex_filter.sbatch` array. Each task also runs PLINK
   pruning through `prepare_kinship.py`.
3. Assemble genome-wide and leave-one-chromosome-out covariances with
   `ibex_kinship.sbatch`; validate all matrices numerically with
   `validate_kinship.py`. Existing jobs submitted before the validator was added
   use the separate `ibex_validate_kinship.sbatch` job.
4. Run `check_concordance.py` and `resolve_strain_identity.py` through their batch
   scripts. The primary scan requires independent array support for the MGP
   C57L/LP assignments. Disputed long-read identities are explicitly excluded in
   `long_read_inference_coverage.tsv`; original source labels remain unchanged.
5. Prepare raw model inputs with `scan_chromosome.py --chrom N --prepare-only`
   for chromosomes 1–19. **Always use `--prepare-only`:** the legacy default
   executes the invalidated native-weight model. The resulting raw phenotypes,
   genotypes, weights, kinships and locus mappings are valid inputs; old fitted
   outputs in `primary/` are not evidence. Preparation preserves every original
   eligible locus, allele orientation and exact sample order.
6. Run `ibex_whitening_test.sbatch` and `ibex_covariate_test.sbatch`; inspect their
   validation JSON. Run `ibex_corrected_scan.sbatch` first with the sbatch option
   `--array=19`, inspect the pilot, then submit `--array=1-18%8`. Corrected scans
   use explicit whitening, a fixed Barcelona BLAS kernel and GEMMA's 100-region
   search, retrying 1000 regions only for nonfinite likelihood probabilities.
7. After all 19 chromosomes succeed, run `ibex_corrected_summary.sbatch`. This
   checks completeness and creates the 304-unit calibration manifest. Run the
   independent likelihood audit through `ibex_profile_test.sbatch`; the null
   fallback requires its passing validation record.
8. Submit `ibex_corrected_null.sbatch` with `--array=0-303%32` after the corrected
   summary. Each unit requires 999 simulations, with all marker models refitted.
   `ibex_corrected_calibration_summary.sbatch` collects complete units and creates
   `work/calibration-corrected/extension_required.tsv`. Inspect failures and
   runtime before proceeding; never discard failed replicates.
9. If the extension table has N rows, submit `ibex_corrected_precision.sbatch`
   with array indices 0 through N-1. Each row uses 29,999 independent draws,
   indices 1000–30998. If N is zero, skip this step. Rerun the calibration summary,
   then `select_calibrated_candidates.py` on a compute node. Final probabilities
   use the precision run alone where available. A supported partition must have
   its family-adjusted upper Monte Carlo bound at or below 0.05; this numerical
   criterion alone does not establish a disease locus.
10. Run `ibex_corrected_influence.sbatch` with `--array=0-15%4`, followed by
    `ibex_corrected_influence_summary.sbatch`, and run
    `ibex_corrected_mapping.sbatch`. These select the union of analytical and
    calibrated candidates. Early runs made before calibration must be repeated
    for any additional calibrated candidates. Collection-year adjustment,
    leave-one-strain-out and alternative outcome/weight checks are conditional
    diagnostics, not independent replication. Preserve non-estimable comparisons.
11. Run `ibex_corrected_replay.sbatch` for all 304 models. Inspect every comparison
    in `work/replay-corrected/validation.json`; a single-chromosome replay or the
    superseded native-weight replay is not sufficient. Model replay does not
    itself validate upstream phenotype reconstruction or simulation replay.
12. Interpret loci only after calibration and robustness checks. Perform enrichment
    only if supported loci and the tested-gene background justify it; preserve
    explicit reasons when enrichment or variant-class analyses are not estimable.

Submit long computations using `sbatch`; use `afterok` dependencies to prevent
execution after failed prerequisites. Slurm captures submitted batch-script text,
so changing a local batch script does not change a queued job. Check `sacct` and
actual outputs before reusing or resubmitting jobs. No analysis runs on login nodes.

## Planned release contents

The final release must contain the exact model inputs, sample orders, genotype
partition/locus mappings, all results, simulation minima, source checksums,
software locks, scripts, and a tested replay command. Bulk public genome files
will be regenerable through pinned retrieval recipes and verified checksums;
compact model inputs will support an offline statistical replay. These release
requirements are not yet fulfilled. Do not describe this work as fully reproducible
until replay and archive verification complete.


## Required statistical replay payload

Retain the original and transformed model inputs for every eligible phenotype on
all 19 chromosomes, including the supplied covariance eigensystems, phenotype
orders, exact genotype partitions, both allele-orientation mappings and original
locus coordinates. Keep expected association outputs, executed command records,
GEMMA logs, phenotype eligibility tables and the complete replay validation.
These compact inputs allow model refitting without the bulk genome VCFs.

For each production simulation unit, retain `parameters.json`, `summary.json`
and `minima.tsv`, including replicate indices, optimisation regions and recovery
counts. Retain all nonfinite-fit diagnostics and independent-profile recovery
tables. Deterministic seeds plus saved covariance, fixed effects, marker inputs,
source hashes and software versions reconstruct every simulated outcome; these
must be verified by a separate simulation replay before release. The ten-draw
pilot predates the final checkpoint metadata and is not a production checkpoint.

Retain phenotype source tables, genotype QC and identity evidence, pruned-marker
lists, full kinship matrices, source retrieval recipes/checksums and software
locks for upstream reconstruction. Separate the invalidated model audit from
valid biological outputs. Split archives below Overleaf's per-file size limit,
with a cross-volume manifest and verified extraction; no release is complete
merely because individual ZIP files pass their checksums.
