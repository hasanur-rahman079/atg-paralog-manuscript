# Disease-associated transcriptional shifts between autophagy paralogs in glioblastoma and colonic Crohn’s disease

**Working manuscript — Results and Methods for coauthor review**

## Results

### Assay and signal checks defined the set of estimable contrasts

We specified six signed paralog contrasts in each of four discovery contexts (24 planned tests; Fig. 1). Three Affymetrix cohorts could be processed using the same array definition. The Alzheimer’s cohort was not modeled because the public GPL4372 annotation did not establish oligo specificity for the intended paralog comparisons; it was not treated as a negative result.[2] The pinned Brainarray definition contained probes for 34 of the 35 panel genes. BECN2 was absent, making BECN1–BECN2 untestable in those three cohorts. Six further cohort–pair combinations did not meet the pooled detection threshold and were summarized as exploratory. Nine tests entered the primary multiplicity family (Fig. 3).

| Discovery context | GEO series | Eligible case / control arrays | Main model case / control arrays | Primary tests |
|---|---|---:|---:|---:|
| Historical glioblastoma vs epilepsy-derived non-tumor brain | GSE4290 [1] | 81 / 23 | 81 / 23 | 3 |
| Alzheimer’s vs non-demented BA9 | GSE33000 [2] | 310 / 157 | Not fitted | Not tested |
| Type 2 diabetes vs non-diabetic organ-donor islets | GSE76894 [3] | 19 / 84 | 16 / 47 | 3 |
| Active colonic Crohn’s before first infliximab vs non-IBD colon | GSE16879 [4] | 19 / 6 | 19 / 6 | 3 |

*Table 1. Discovery sample accounting.* Counts refer to GEO arrays, not independently verified donors. The islet model used complete covariates in batches containing both groups.

### Three discovery contrasts survived multiplicity correction

In glioblastoma, both ATG2A−ATG2B and WIPI1−WIPI2 were higher in cases than in controls; WIPI1−WIPI2 was also higher in colonic Crohn’s (Table 2; Figs. 3–4). All three passed both Benjamini–Hochberg (BH) and Holm correction. No eligible primary contrast passed BH correction in the adjusted islet model. The observed patterns were not identical at the gene level: in discovery, WIPI1 and WIPI2 changed by +0.802 and +0.078 log₂ units in glioblastoma, compared with +0.362 and −0.278 in colonic Crohn’s (Fig. 2). The positive pair coefficient therefore describes a relative shift, not a requirement for opposite changes in both genes.

| Discovery → external cohort | Ordered contrast | Discovery estimate (95% CI) | Discovery BH q | External case / control | External estimate (95% CI) | External Holm-adjusted one-sided p |
|---|---|---:|---:|---:|---:|---:|
| GSE4290 → GSE16011 | ATG2A−ATG2B | +0.604 (0.483, 0.726) | 1.20 × 10⁻¹⁵ | 147 / 8 | +0.569 (0.307, 0.831) | 3.10 × 10⁻⁵ |
| GSE4290 → GSE16011 | WIPI1−WIPI2 | +0.724 (0.522, 0.926) | 7.17 × 10⁻¹⁰ | 147 / 8 | +0.976 (0.705, 1.247) | 5.70 × 10⁻¹¹ |
| GSE16879 → GSE193677 | WIPI1−WIPI2 | +0.640 (0.297, 0.983) | 0.00236 | 51 / 21 | +0.262 (0.087, 0.437) | 0.00192 |

*Table 2. Discovery and external estimates for the three forwarded contrasts.* Intervals are approximate two-sided 95% HC3 t intervals. Positive values indicate a case-associated shift toward the first named paralog. Estimates are on the within-assay log₂ scale and were not pooled across platforms.

### All three external estimates supported the fixed directions

Both glioblastoma shifts were reproduced in the external brain series, and the WIPI1−WIPI2 shift was reproduced in a colonic Crohn’s RNA-seq cohort (Table 2; Fig. 4). The primary estimates remained positive when we retained all GBM specimens, removed technical-flagged arrays, or left out each GBM control in turn. Dropping every globally distant sample was not estimable because all eight external GBM controls triggered that flag. In the Crohn’s RNA-seq cohort the estimate remained positive when restricting to right colon (+0.199; 95% CI 0.009 to 0.390) and when varying the count offset. The planned GSE179285 microarray analysis was not fitted: the only target-matching WIPI1 60-mer matched WIPI1 cDNA in the forward orientation and ARSG cDNA in the reverse-complement orientation under the conservative sequence screen. This was an assay decision, not a test of the biological hypothesis.[17]

## Methods

### Public cohorts and analysis units

We analyzed public human GEO expression datasets at the specimen level. Historical grade-IV glioblastoma and epilepsy-derived non-tumor brain arrays were selected from GSE4290. Four blank sample-level histopathology fields were reconciled by exact GSM accession to the curated GDS1962 GBM subset; an explicit-label-only analysis was run as a sensitivity.[1][5] GSE76894 comprised organ-donor pancreatic islets; the discovery model excluded cases and controls outside shared processing batches or without complete age, sex, BMI and batch data.[3] In GSE16879 we compared inflamed colonic Crohn’s samples collected before the first infliximab dose with non-IBD colonic controls; ileal, ulcerative colitis and post-infliximab samples were not included. Before first infliximab does not imply treatment-naïve.[4] GSE33000 was audited for AD versus non-demented BA9 tissue, with Huntington’s disease excluded from that contrast, but was not modeled.[2] Within fitted discovery cohorts we checked uniqueness of title-derived specimen keys; available metadata did not establish independent donor identity for every specimen.

### Preprocessing, probe coverage and signal screening

Raw CEL files for the three discovery Affymetrix cohorts and the external GSE16011 cohort were normalized independently by series using robust multi-array average (RMA; background correction, quantile normalization and probe-set summarization) and the frozen Brainarray v23 Entrez CDF (GPL28718).[6] The panel was mapped from approved HGNC symbols to Entrez probe sets. Array diagnostics included raw median perfect-match (PM) intensity, post-RMA interquartile range and global expression distance; absolute MAD-scaled deviations exceeding 3.5 were flagged. Global distance was tracked separately from technical intensity flags because it can reflect biological differences. Flags were not automatic exclusions. For CDF sets with complete PM/MM pairing, MAS5 present calls were computed as a detection diagnostic, not as the expression estimator. A pair was eligible for primary analysis when both members were present in at least 50% of arrays pooled across group labels in the cohort’s assay screen. Median within-set PM Spearman correlation was reviewed descriptively. Low-signal but measurable pairs were reported without primary adjusted p-values; unmeasurable pairs had no estimate.

### Discovery models and multiplicity

The fixed ordered contrasts were ULK1−ULK2, ATG2A−ATG2B, ATG9A−ATG9B, BECN1−BECN2, ATG16L1−ATG16L2 and WIPI1−WIPI2. For each array, we subtracted the second gene’s log₂ expression from the first and fitted a linear model to that signed difference. The case coefficient represents the difference between the two gene-specific case–control effects under the same design, with uncertainty estimated directly from the paired within-array difference. We used HC3 standard errors and approximate two-sided residual-degrees-of-freedom t tests and intervals. GBM and colonic Crohn’s models were unadjusted; T2D included age, sex, BMI and processing batch. BH q < 0.05 across all nine eligible discovery cohort–pair tests defined targets for external follow-up; Holm was applied as a conservative sensitivity. Secondary gene-level models used limma empirical Bayes moderation on the measured feature universe and reported separate panel and genome-wide BH values.[7] Sensitivities used the frozen normalized data and omitted flagged arrays, GBM arrays without explicit GSM labels, or one Crohn’s control at a time, as applicable.

### External testing

For glioblastoma, GSE16011 contributed historical grade-IV tumors from the Erasmus MC archive and non-tumor adult brain from several sources, rather than a uniformly epilepsy-derived comparator. The source paper reports seven repeat tumors across the full glioma series. Because donor linkage was not available, we conservatively excluded GBM arrays with age-at-diagnosis/sex profiles shared with another glioma specimen in the series (12 exclusions), retaining 147 case and eight control arrays. This rule flags possible repeats; it does not identify or rule out shared donors. We compared the conservative analysis with all-specimen, technical-flag exclusion and leave-one-control fits.[8][15]

For colonic Crohn’s, GSE179285 (EMBARK) was rejected before fitting following the WIPI1 probe-sequence screen.[9][17] The fallback was the Mount Sinai Crohn’s and Colitis Registry biopsy cohort (GSE193677). We selected inflamed left/right colon biopsies in Crohn’s and noninflamed biopsies in controls, retaining one eligible biopsy per public participant key, prioritizing right colon and then the lowest biopsy key. We required complete age and sex and observed both groups within each side; 51 cases and 21 controls remained.[10][16] Deposited gene-level counts used STAR and GRCh37.75 featureCounts with multimappers discarded.[11] Both WIPI genes were at least 1 CPM in all selected biopsies, using the deposited gene-count sum as the denominator. The endpoint was log₂(WIPI1 count + 0.5) − log₂(WIPI2 count + 0.5), adjusted for age, sex and colon side. Sensitivities used offsets of 0.1 and 1, and right-colon-only analysis. For all external tests, the one-sided direction was locked from discovery, and Holm correction was applied across the three forwarded hypotheses, with the fallback occupying the original Crohn’s slot. No cross-platform meta-analysis was performed.

### Reproducibility and data availability

Public inputs are specified by accession above and in the project’s input checksum manifests. Analysis used Python 3.14.9 and R 4.5.3 with affy 1.88.0 and limma 3.68.5; package locks, exact model rows, effect tables, figure sources, and independently recomputed statistical checks are retained locally. A public code repository is not yet available. Add its verified URL and release at submission; do not imply deposition has already occurred.

## Interpretation and boundaries for the Discussion

Evolutionary studies have already described ATG paralog expression and functional divergence, and prior cross-disease transcriptomic studies have reported autophagy-related signals.[12][13] This study’s contribution is the assay-audited test of **ordered within-specimen paralog shifts** and their directional follow-up in separate human disease cohorts, including array-to-RNA-seq support for WIPI1−WIPI2 in colonic Crohn’s. It is not a claim that either gene has never been implicated in disease. The small and differently sourced GBM control arms, incomplete donor linkage, absent discovery covariates in GBM and Crohn’s, inflammation, and tissue composition limit inference. The repeated WIPI direction across two tissues does not establish tissue or disease specificity, compensation, a common mechanism, or altered autophagic flux.[14] Alzheimer’s was not tested; the absence of a significant T2D contrast is not evidence of equivalence.

## Coauthor review before submission

- Decide whether to retain the original GO/KEGG/Reactome and STRING workstreams as supporting analyses or explicitly narrow manuscript scope. No enrichment, network, ROC, or mechanistic result is implied in this draft.
- Confirm target journal, authorship, and its requirements for public-data ethics statements, figure files and code availability. Do not select or claim indexing for an unnamed journal.
- Audit trails: `docs/replication-audit.md`, `docs/manuscript-figure-captions.md`, `results/discovery/pair_effects.tsv`, and `results/replication/external_pair_effects.tsv`. Relevant searches were recorded in the protocol and replication audit; this was not a systematic novelty review.

## Sources

[1] https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE4290
[2] https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE33000
[3] https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE76894
[4] https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE16879
[5] https://www.ncbi.nlm.nih.gov/sites/GDSbrowser?acc=GDS1962
[6] https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL28718
[7] https://pmc.ncbi.nlm.nih.gov/articles/PMC4402510
[8] https://pubmed.ncbi.nlm.nih.gov/19920198
[9] https://pmc.ncbi.nlm.nih.gov/articles/PMC8525869
[10] https://pubmed.ncbi.nlm.nih.gov/36109152
[11] https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5976650
[12] https://pmc.ncbi.nlm.nih.gov/articles/PMC13020874
[13] https://www.nature.com/articles/s41598-019-39828-5
[14] https://pubmed.ncbi.nlm.nih.gov/33634751
[15] https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE16011
[16] https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE193677
[17] https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE179285
