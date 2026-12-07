# Reproducible literature-motivated extensions

Four analysis groups are implemented: neoplastic/nonneoplastic aging and longevity; five lesion pairs; pathology–function linkage; chronological versus survival-relative age. Read `PROTOCOL.md` before interpretation. The generated report is `review/EXTENSION_ANALYSIS_REPORT.md`. Main results are in `code/results/extensions/`; every ineligible or failed model remains documented. This workflow does not modify the paper.

## Reproduce from the standalone archive

Extract `reproducibility/aging-extensions.zip` into an empty directory. From that extracted root, verify all archived payloads with `python3 code/reanalysis/extensions/check_archive.py`. It checks SHA-256 hashes before execution. The archive contains the raw pathology export, ontology hierarchies, survival data, six physiological datasets and metadata, explicit mappings, analysis source, original dependency locks, output tables, figures and logs. The downloaded reference sources and reading index are included for context; private Mattermost message provenance is excluded. No literature PDF is needed to execute the models.

Use Linux, Python 3.13 and R 4.5.0 with the recorded dependencies. Python:

```bash
python3.13 -m venv .venv
. .venv/bin/activate
python -m pip install --require-hashes -r code/reanalysis/environment/requirements.lock
```

Restore R packages if needed (requires network access and system compilers):

```bash
Rscript code/reanalysis/environment/restore_R.R
export R_LIBS_USER="$PWD/code/vendor/Rlib"
```

The archived installed rrBLUP library is a convenience for the recorded platform; restore from the lock on another platform. Once dependencies are available, analysis is offline:

```bash
python code/reanalysis/extensions/run.py
```

On a Slurm cluster submit that command with `sbatch`. Locally use a background process or terminal session for long runs. The runner stops on an error, records commands and exit codes, regenerates prepared mouse records from the raw export, runs all four analysis groups, checks numerical invariants and produces the report and four figures. Raw downloads are a separate optional action, `python code/reanalysis/extensions/fetch.py`; do not redownload when reproducing this frozen release.

## Inputs and provenance

- `code/data/cleaned_with_pamt.tsv` and archived hierarchy files are the original analysis inputs. Deduplication and missing grades are handled by the existing preparation stage.
- `code/data/sources/Yuan2.csv` supplies individual censored survival records; Kaplan–Meier summaries are recomputed by this workflow.
- `code/data/sources/extensions/` contains the six public MPD datasets, protocols, measurement metadata and retrieval hashes. Physiological units and protocol ages are exported with each analysis. Some assays use 18-month measurements compared with 20-month pathology only in explicitly labelled aggregate analyses.
- `code/results/reanalysis/kinship_matrix.tsv` is a pinned derived input for sensitivity analyses. Its raw CGD-MDA1 genotype source and original `genotypes.py`/`genetics.R` reconstruction scripts are archived. Regenerating this input additionally requires the PLINK build and full original preparation/genetics workflow documented in the original reproducibility archive. The extension runner does not silently rebuild or substitute a new matrix.
- `provenance.json` hashes inputs and source; `run_manifest.json` records actual execution; R session files record package versions. The archive manifest also hashes documentation and generated artifacts.

## Verification

`validate.py` independently checks deduplicated endpoint counts, organ exclusions, the paired age contrast, BH families, retained ineligible tests, survival support, resampling, matching identifiers and assay ages. `compare.py ORIGINAL_ROOT REPLAY_ROOT` compares every scientific TSV after a clean extraction/replay, with exact string/missing-value matching and numeric tolerance of 1e-10. PDF metadata, logs, runtime timestamps and serialized fitted models are not claimed byte-identical across machines. The Showboat verification record captures real commands; a clean-workspace replay is stronger evidence than checks alone.

## Boundaries

The results are reproducible for the deposited records, not proof that those records are complete or correctly diagnosed. Explicit organ lists are operational mappings requiring specialist review. Individual physiology links are provisional exact-ID/strain/sex matches without assay dates or custodian confirmation. No normal tissue observation, individual causal ordering, cause of death, intervention effect, or disc severity grade was invented. Nail/CNS/new disc-score questions and benign/malignant subdivision remain blocked by missing diagnostic coverage or curation. Full fresh-OS dependency restoration has not been tested; the isolated replay uses the recorded installed environment.

Verified release: all 36 scientific TSV files matched a separate extracted-workspace replay at numeric tolerance 1e-10; all 41 checks passed. The Showboat record was also re-executed successfully. To replay its comparison block on a new machine, extract a second copy into `publication/extension-replay-v2`, run its workflow, and set `AGING_ANALYSIS_PYTHON` to the absolute path of your analysis Python executable.
