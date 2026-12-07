# Ageing mouse pathology reanalysis

This workflow replaces the inferential claims of the legacy scripts while preserving their inputs and outputs. The unit of observation is the mouse. Read `PROTOCOL.md` for the questions, testing families and sensitivity choices; `../../review/REANALYSIS_REPORT.md` summarizes the completed findings. Results are in `../results/reanalysis/`.

## Run

From the project root, on a machine without Slurm:

```bash
mkdir -p code/results/reanalysis
nohup env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 code/reanalysis/run.py --all > code/results/reanalysis/workflow.log 2>&1 &
```

The full profile permutation analyses are computationally expensive on a laptop. On a Slurm cluster submit the same entry point as a CPU batch job. No GPU is required. Each stage writes a separate log and the runner records commands, start/end timestamps and exit status. Failure stops subsequent stages. It does not silently reuse older outputs. For an individual stage, after its dependencies exist:

```bash
python3 code/reanalysis/run.py --stage validate
python3 code/reanalysis/run.py --stage figures --stage atlas
```

The supplied data downloads are local inputs. `fetch_mpd.py` and `fetch_genotypes.py` document their retrieval; routine reruns do not require re-downloading source data. Source versions and identifiers must remain pinned when reproducing this analysis.

## Dependencies

Python 3 with numpy, pandas, scipy, networkx, rdflib and matplotlib; R with brglm2, ordinal, mgcv, vegan, permute, sandwich, survival and rrBLUP; PLINK 2; Java and Groovy. rrBLUP is installed in `code/vendor/Rlib` for this environment; on another system install it into that project library or a standard R library. Version output and source hashes accompany the results. HermiT dependencies are declared in `reasoner.groovy` and are resolved by Groovy Grape; cache them before an offline run.

FUNC is the original C++ hypergeometric category test within the pinned OntoFUNC checkout. Build it if necessary (requires a C++ compiler and standalone Rmath):

```bash
make -C code/vendor/ontofunc/func/src/common overall_sign.o
make -C code/vendor/ontofunc/func/src/hypergeometric/category_test
```

The small random-set input required by the legacy FUNC executable is solely an interface requirement. Its randomization/FWER/FDR columns are not reported as inference. All tail probabilities are independently cross-checked, the smaller direction is doubled, and R performs the declared BH adjustment.

## Analysis sequence

Preparation preserves missing grades and exports binary direct and propagated memberships. Age models, anatomical scope, severity, burden, profiles and co-occurrence use these same mouse keys. The HermiT reconstruction audits a historical source OWL, not an asserted reconstruction of the unavailable PAMTv2. PLINK processes exact-name strains and computes a mean-centred, mean-imputed covariance matrix; rrBLUP uses its normalized form. Public survival records retain censoring. Entire strains are held out during lifespan prediction.

`validate.py` independently checks probabilities, null-test handling, anatomy restrictions, direct membership, sharp missing-grade bounds using linear programming, survival denominators/cohort separation, matrix positive semidefiniteness and reasoner entailments. These checks complement model convergence and sensitivity analyses; they do not establish completeness of the biological observations.

## Manuscript and outputs

`figures.py` regenerates scientific figures; `atlas.py` builds a self-contained searchable significant-enrichment catalogue. All tests remain available in the full TSV, including nonsignificant results. Rebuild the paper from `paper/`:

```bash
pdflatex -interaction=nonstopmode -halt-on-error main.tex
bibtex main
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
```

The paper's biological husbandry and ethics information is retained from the supplied author draft. The author list, funding, competing interests, contributions and final public deposition require author completion before submission. No publication or external submission has been performed.
