# ATG Paralog Atlas

Reproducible analysis of disease-associated changes in prespecified, signed human ATG paralog contrasts. The main question is whether shifts reproduce in comparable independent cohorts. Cross-disease comparisons are descriptive across disease–tissue contexts, not independent estimates of tissue specificity.

## Run the public metadata audit

From the project directory (tested with Python 3.14.9; standard library only):

```sh
python3 -m unittest discover -s tests -v
python3 -m atg_atlas.audit
```

The audit downloads public NCBI metadata, not human sequencing reads. It caches unmodified, read-only inputs under `data/raw/geo/`; subsequent runs reuse them. In `results/audit/`, `inputs.tsv` records URLs, byte sizes and SHA-256 digests, and `run.json` records the execution time, interpreter and config checksum. Use `--raw` and `--out` for alternate locations; use an empty raw cache if requesting a new snapshot. Do not run two downloads into the same empty cache concurrently. Generated files and input caches are gitignored. No GitHub remote is configured by this project.

| File | Meaning |
|---|---|
| `config/study.json` | Approved discovery strata, expected sample counts, panel and ordered contrasts |
| `sample_eligibility.tsv` | Sample-level inclusion, exclusion and label source; not a donor/QC manifest |
| `cohort_summary.tsv` | Sample counts prior to donor adjudication and expression QC |
| `nominal_gene_coverage.tsv` | Legacy symbol candidates, not evidence that probes are unique or detect expressed RNA |
| `nominal_pair_coverage.tsv` | Candidate availability for both members; none marked sequence-verified |

## Status and handoff

- Completed: public discovery metadata parser, curated GBM label reconciliation, eligibility tables, nominal annotation screens and regression tests (synthetic text fixtures only).
- Completed: project-local R and raw-CEL RMA for the three discovery GPL570 cohorts. The frozen sequence-informed [GPL28718 / Brainarray v23](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL28718) CDF contains 34 of 35 panel genes. BECN2 (Entrez 441925) has no probes in this CDF, so BECN1–BECN2 is untestable with this definition.
- Pending: for GPL4372, resolve oligo provenance or activate the prespecified alternative AD design. The external follow-up is separate from assay-eligibility and does not resolve the AD question.

## Reproduce the discovery models

The frozen model config retains flagged samples in the main fit (no individual flag established assay failure) and tests their omission as a sensitivity. Low-signal estimates remain exploratory. The primary endpoint is the case coefficient on the signed sample-level log2 difference (`gene A − gene B`), with HC3 standard errors and residual-df t intervals. BH and Holm are applied across all screen-eligible discovery cohort × pair tests. Gene coefficients use limma with moderated CIs and separately labeled panel and genome-wide BH values. The code checks that the direct pair coefficient equals the difference between the two gene coefficients; it does not subtract their standard errors. Model units are distinct GEO title-derived sample keys, not externally verified donor IDs.

```sh
sha256sum -c config/discovery-inputs.sha256
export OPENBLAS_NUM_THREADS=2
.local/r/bin/Rscript --vanilla tests/check_pair_statistics.R
.local/r/bin/Rscript --vanilla R/fit_discovery.R
.local/r/bin/Rscript --vanilla tests/check_discovery_outputs.R
```

Outputs: `results/discovery/pair_effects.tsv` lists all 24 planned main contrasts (including the unavailable AD rows), plus sensitivity rows; `gene_effects.tsv` lists the panel estimates; and each `*_design_rows.tsv` records the exact GSMs and model matrix. Sensitivities remove any QC-flagged arrays from the frozen normalized data (no re-normalization), remove curated-only GBM labels, or omit one colonic control at a time. Use `config/replication_targets.tsv` for the fixed positive directions from discovery; the candidate GEO studies still need review for independence, comparability and assay coverage. The Crohn’s and GBM contrasts are unadjusted and cannot establish disease specificity or causality.

## Reproduce the manuscript figure package

```sh
.local/r/bin/Rscript --vanilla R/plot_manuscript.R
.local/r/bin/Rscript --vanilla R/plot_external_forest.R
.local/r/bin/Rscript --vanilla tests/check_manuscript_figures.R
```

This produces four vector PDFs, 300 dpi PNG proofs and one plotted-data TSV per figure under `results/figures/`. See [captions and figure checks](docs/manuscript-figure-captions.md). Regenerate after changing model inputs; do not edit the plotted TSVs manually.

## Reproduce the external cohort follow-up

See [the replication audit](docs/replication-audit.md) for recruitment, comparator differences, repeat-specimen safeguards, and the Crohn’s platform failure and fallback. The originally screened GSE179285 cohort must not be fitted for WIPI because its WIPI1 probe also matches ARSG.

```sh
python3 -m unittest discover -s tests -v
python3 -m atg_atlas.replication_metadata
python3 -m atg_atlas.replication_probes
sha256sum -c config/replication-audit.sha256
python3 -m atg_atlas.crohn_fallback
sha256sum -c config/crohn-fallback-inputs.sha256
.local/r/bin/Rscript --vanilla R/fit_crohn_fallback.R
.local/r/bin/Rscript --vanilla tests/check_crohn_fallback.R
python3 -m atg_atlas.fetch_replication_cel
export R_LIBS="$PWD/.local/r-source-library" OPENBLAS_NUM_THREADS=2
.local/r/bin/Rscript --vanilla R/preprocess_gpl570.R GSE16011 results/replication/GSE16011 results/replication/GSE16011_manifest.tsv
.local/r/bin/Rscript --vanilla R/fit_replication.R
.local/r/bin/Rscript --vanilla tests/check_replication_outputs.R
```

The first Python steps use public GSE sample SOFT and GPL6480 platform SOFT from GEO, plus Ensembl release 115 cDNA and the deposited GSE193677 counts archive. See the input locks for local filenames and the audit note for source URLs. The external-cohort summary retains the rejected Agilent candidate as an explicitly untestable row. The three prespecified directions share one Holm family; replacing an assay-ineligible candidate does not add a test.

## Reproduce the GPL570 pre-model review

After the current `R/preprocess_gpl570.R` has regenerated the three cohorts (including `mas5_calls.tsv` and `pm_agreement.tsv`):

```sh
python3 -m atg_atlas.model_metadata
OPENBLAS_NUM_THREADS=2 .local/r/bin/Rscript --vanilla R/review_gpl570.R
.local/r/bin/Rscript --vanilla tests/check_model_readiness.R
```

The review exports `results/preprocess/model_readiness.tsv`, and per-series `candidate_model_manifest.tsv`, `array_qc_review.tsv`, `gene_signal_review.tsv`, and `pair_signal_review.tsv`. Title-derived keys screen for obvious repeats but cannot establish biological independence. The label-blind diagnostic flags absolute MAD-scaled deviations >3.5 in raw median PM or post-RMA IQR; overall expression distance is flagged separately because it may represent biology. No array is dropped on flags alone. The pooled MAS5-present fraction ≥0.50 for both genes is a pragmatic detection screen, not proof of expression or a statistical test. Median within-set raw PM Spearman is descriptive, not a significance threshold. Low-signal pairs remain explicitly listed as review/sensitivity targets, never replaced with other pairs.

The provisional islet design restricts to complete age/sex/BMI/batch records in batches containing both groups and checks rank for `~ group + age + sex + bmi + factor(batch)`. The unadjusted GBM and colonic Crohn candidate designs reflect limitations of deposited covariates, not an absence of confounding. Neither the candidate manifests nor the detection results establish replication.

## Reproduce the GPL570 preprocessing

See [the runtime and raw-input instructions](docs/gpl570-runtime.md). From the repository root, after preparing the frozen inputs and runtime:

```sh
sha256sum -c config/gpl570-inputs.sha256
export R_LIBS="$PWD/.local/r-source-library" OPENBLAS_NUM_THREADS=2
for gse in GSE4290 GSE76894 GSE16879; do
  .local/r/bin/Rscript --vanilla R/preprocess_gpl570.R "$gse" "results/preprocess/$gse" || exit 1
  .local/r/bin/Rscript --vanilla tests/check_gpl570_preprocess.R "$gse" || exit 1
done
```

Each output directory contains a log2 RMA matrix (`expression.rds`; feature rows keyed by Brainarray Entrez probe-set ID, columns keyed by GSM), array QC metrics (`array_qc.tsv`), gene and signed-pair CDF coverage tables, and R session info. These are pre-QC arrays: computed QC metrics are not a pass/fail decision and CDF presence is not a detection call.
- Figure acceptance criteria: regenerate from frozen estimates; reconcile directions, estimates, confidence limits, sample counts and missingness; visually check the final export at submission size. No inferential figures are emitted by the metadata audit.
