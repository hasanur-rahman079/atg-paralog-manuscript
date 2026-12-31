# Relative expression of autophagy paralogs in glioblastoma and colonic Crohn’s disease

## Methods

### Discovery cohorts

We analyzed public human expression data from the NCBI Gene Expression Omnibus (GEO). In GSE4290, we compared historical grade IV glioblastoma (GBM) with non-tumor brain tissue from patients with epilepsy. Four records lacked sample-level histopathology; their GEO sample accessions matched the GBM subset of the curated GDS1962 record. We repeated the analysis using only tumors with explicit sample-level labels.[1][5] In GSE76894, we compared pancreatic islets from organ donors with and without type 2 diabetes (T2D). The adjusted model used samples with complete age, sex, body mass index (BMI) and batch data from batches containing both groups.[3] In GSE16879, we compared inflamed colonic mucosa collected from people with Crohn’s disease before their first infliximab infusion with non-IBD colonic controls. We excluded ileal biopsies, ulcerative colitis and post-infusion samples. The cases had received prior treatment and were not a treatment-naïve group.[4] For GSE33000, we evaluated the Alzheimer’s disease versus non-demented comparison in dorsolateral prefrontal cortex and excluded Huntington’s disease samples from that comparison.[2] GEO sample titles supplied specimen keys; unique keys do not establish that all specimens came from different donors.

### Microarray preprocessing and assay eligibility

We normalized raw CEL files separately within each fitted Affymetrix series using robust multi-array average (RMA) and the frozen Brainarray v23 Entrez chip definition file (CDF; GPL28718).[6] We linked approved HGNC symbols to Entrez probe sets. Array diagnostics included median raw perfect-match (PM) intensity on the log₂ scale, the interquartile range of RMA expression and median distance to the other arrays. We flagged absolute median absolute deviation–scaled deviations greater than 3.5. We recorded expression distance separately from technical intensity flags because global expression differences can reflect tissue composition or disease. No array was dropped on a flag alone.

For panel probe sets with complete PM/mismatch pairing, we used MAS5 present calls as a detection check; all expression estimates used RMA. A primary pair required both members to have present calls in at least 50% of arrays pooled across the two groups in that cohort’s assay screen. Median within-set PM Spearman correlation was descriptive. We reported estimates for measurable low-signal pairs as exploratory and did not calculate an estimate when a required probe set was unavailable.

### Discovery models

The six ordered pairs were ULK1−ULK2, ATG2A−ATG2B, ATG9A−ATG9B, BECN1−BECN2, ATG16L1−ATG16L2 and WIPI1−WIPI2. For each array, we subtracted the second gene’s log₂ expression from the first and fitted a linear model to the difference. A positive case coefficient indicates a shift toward the first gene relative to the second. We estimated uncertainty directly from the within-array difference using HC3 heteroskedasticity-consistent standard errors and approximate two-sided t intervals with residual degrees of freedom. GBM and colonic Crohn’s models were unadjusted; the T2D model included age, sex, BMI and batch.

We used Benjamini–Hochberg (BH) adjustment across assay-eligible discovery cohort–pair tests and forwarded contrasts with q < 0.05. We also applied Holm correction as a sensitivity check. Secondary gene-level models used limma empirical Bayes moderation across the measured feature set, with separate BH adjustments for the measured ATG panel and the full measured feature set.[7] Sensitivity fits reused the normalized matrices and, where applicable, omitted flagged arrays, restricted GBM to explicit labels or omitted each Crohn’s control in turn.

### External testing

GSE16011 provided historical grade IV glioblastoma samples from the Erasmus MC archive. The adult non-tumor controls came from Erasmus MC, the Dutch Brain Bank or a commercial supplier, unlike the epilepsy-derived controls in discovery.[8][15] The source study reports seven repeat tumors across its full glioma series.[8] Because public records did not link repeat specimens to donors, we omitted GBM arrays whose exact age-at-diagnosis and sex profile occurred more than once among all gliomas. This removed 12 case arrays without asserting that all omitted records were repeats. We used the same Brainarray CDF as in discovery and checked the main estimates against fits using all case specimens, omitting technical flags, and leaving out each control in turn.

The original Crohn’s candidate, GSE179285 (EMBARK), failed the WIPI1 probe specificity screen before effect fitting.[9][17] We used the Mount Sinai Crohn’s and Colitis Registry biopsy cohort (GSE193677) as the RNA-seq fallback.[10][16] We selected inflamed left or right colon biopsies in cases and noninflamed biopsies in controls. Where a participant had multiple eligible biopsies, we chose the right colon first, then the lowest biopsy key. We required complete age and sex and case–control representation on both sides. The deposited gene counts used STAR alignment and featureCounts quantification against GRCh37.75 gene features, with multimapping reads discarded.[11] We required at least 1 count per million deposited counts in at least half the selected biopsies for each WIPI gene. The model used log₂(WIPI1 count + 0.5) − log₂(WIPI2 count + 0.5), adjusted for age, sex and colon side. Sensitivity analyses used count offsets of 0.1 and 1 and a right-colon-only fit.

External tests used the direction fixed in discovery, HC3 variance and Holm adjustment across the three forwarded contrasts. We report two-sided 95% confidence intervals alongside the one-sided adjusted p-values. We did not pool effect sizes across assay types.

### Data and software

The input cohorts are publicly available in GEO under the accessions listed above. Analyses used Python 3.14.9 and R 4.5.3 with affy 1.88.0 and limma 3.68.5. The analysis workspace retains input checksums, package locks, exact model rows and figure source tables. The analysis code is not yet publicly deposited.

## Results

### Nine contrasts met the assay requirements

The study specified six contrasts in each of four discovery cohorts (24 planned comparisons; Figure 1 and Table 1). We did not model Alzheimer’s disease because the public GPL4372 annotation did not establish probe specificity for the intended paralog comparisons.[2] The Brainarray definition covered 34 of the 35 panel genes. It had no BECN2 probes, so we could not estimate BECN1−BECN2 in any of the three fitted cohorts. Six more comparisons missed the pooled detection threshold and were analyzed as exploratory. Nine comparisons entered the primary tests (Figures 2 and 3).

{{TABLE1}}

### Three discovery contrasts passed multiplicity correction

ATG2A−ATG2B and WIPI1−WIPI2 were higher in GBM than in non-tumor brain. WIPI1−WIPI2 was also higher in inflamed Crohn’s colon than in non-IBD controls. All three passed BH and Holm correction. No eligible primary contrast passed BH correction in the adjusted islet model. The GBM WIPI contrast reflected a larger increase in WIPI1 (+0.802 log₂ units) than in WIPI2 (+0.078). In Crohn’s colon, WIPI1 increased (+0.362) and WIPI2 decreased (−0.278).

### External cohorts reproduced the three directions

Both GBM contrasts and the Crohn’s WIPI1−WIPI2 contrast were positive in external cohorts and passed one-sided Holm correction (Table 2; Figure 4). The GBM estimates remained positive when we retained all case specimens, omitted technically flagged arrays or left out each control in turn. All eight GSE16011 controls exceeded the expression-distance threshold, so excluding every distance-flagged array left no comparator and that sensitivity could not be estimated.

The GSE193677 Crohn’s estimate was +0.262 log₂ units (95% CI 0.087 to 0.437). Both WIPI genes were detected at ≥1 count per million deposited counts in all selected biopsies. The shift remained positive in right colon alone (+0.199; 95% CI 0.009 to 0.390) and with either alternative count offset. In the original GSE179285 candidate, the only target-matching WIPI1 60-mer matched WIPI1 cDNA in the forward orientation and ARSG cDNA in the reverse-complement orientation in the Ensembl release 115 cDNA screen. We did not fit a WIPI contrast in that cohort; the sequence match does not establish cross-hybridization.[17]

{{TABLE2}}

The WIPI1−WIPI2 direction recurred in two disease settings, but these bulk-tissue comparisons cannot separate within-cell expression changes from changes in cell composition. They do not establish a shared mechanism or altered autophagic flux.[14]
