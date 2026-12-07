# Genetic analyses: candidate-stage protocol

Dated 5 December 2026, before genotype–phenotype summaries were computed. Resource and candidate selection is literature-driven and exploratory. Current download/header inspections are not blinded; this is not a prospective preregistration.

## Candidate family

- Abcc6 rs32756904: inspect sequence-confirmed genotypes against recorded cardiac mineralization, extracardiac mineralization and cardiac fibrosis. GRCm39 forward-strand allele A is the literature risk allele; MGI's T label is on the gene's reverse strand. Ensembl coordinate lookup must agree with the VCF REF/ALT. Only exact/documented strain matches and MGP FI=1 homozygous genotypes enter the sequence-confirmed analysis. Keep unresolved aliases and low-quality calls as missing; no default reference genotypes.
- Hmga1b: check the published SJL 1,641-bp deletion against the deposited structural-variant calls. Describe lymphoma diagnoses in SJL and other strains, with MPATH descendants used only when subclass semantics support the grouping. Generic lymphoma does not imply B-cell lineage, human AITL or an equivalent diagnosis.

Report strain-by-sex-by-cohort recorded-positive counts and denominators. Fixed 12M and 20M cohorts are primary; 6M and moribund/LONG cohorts remain descriptive and separate. Zero means no recorded endpoint in a necropsy, not known normal tissue. Use Wilson intervals only to describe uncertainty within each strain/cohort; they do not represent uncertainty in independent genetic replication.

A candidate association model requires at least five independent homozygous carrier and five noncarrier strains with usable phenotype data, and no coding/panel ambiguity. This is a conservative screening rule, not a guarantee of adequate power. If the threshold fails, export the gate failure and descriptive results; do not generate a per-mouse genetic p-value. In particular, a variant unique to SJL cannot be statistically separated from SJL background in this strain survey. Do not select different alleles/endpoints to recover significance.

Any future multi-variant association stage must additionally document callable-genome coverage, batch concordance, relatedness correction, minimum phenotype support, calibration under the fitted null, multiple-testing family and influence diagnostics before interpretation. Candidate-stage outputs do not establish genome-wide discovery. Do not claim independent replication of earlier publications that used this same pathology cohort.
