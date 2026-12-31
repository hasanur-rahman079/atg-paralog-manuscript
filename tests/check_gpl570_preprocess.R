# Integration check against the actual public discovery archives, not fixtures.
args <- commandArgs(trailingOnly = TRUE)
series_id <- if (length(args)) args[[1L]] else "GSE76894"
root <- file.path("results/preprocess", series_id)
x <- readRDS(file.path(root, "expression.rds"))
qc <- read.delim(file.path(root, "array_qc.tsv"))
cov <- read.delim(file.path(root, "cdf_coverage.tsv"), colClasses = "character")
expected <- read.delim("results/audit/sample_eligibility.tsv")
expected <- subset(expected, series == series_id & status %in% c("case", "control"))
stopifnot(is.matrix(x), all(is.finite(x)), nrow(x) > 10000L,
          ncol(x) == nrow(expected), !anyDuplicated(rownames(x)),
          identical(colnames(x), sort(expected$sample)), identical(qc$gsm, colnames(x)),
          nrow(cov) == 35L, !anyDuplicated(cov$entrez_id),
          all((as.integer(cov$pm_probes) > 0) == (cov$probe_set %in% rownames(x))),
          all(qc$raw_pm_median > 0), all(is.finite(qc$pc1)), all(is.finite(qc$pc2)))
cat(nrow(x), "rows x", ncol(x), "arrays;", sum(as.integer(cov$pm_probes) > 0),
    "of 35 panel genes found in frozen CDF; integration checks passed.\n")
