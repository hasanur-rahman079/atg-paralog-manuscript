# Independent QC and inference check using saved sample rows and group formulas.
root <- "results/replication"
read_tab <- function(path) read.delim(file.path(root, path), check.names = FALSE)
res <- read_tab("external_pair_effects.tsv")
rows <- read_tab("GSE16011_fit_rows.tsv")
coverage <- read_tab("GSE16011/cdf_coverage.tsv")
expr <- readRDS(file.path(root, "GSE16011/expression.rds"))
stopifnot(ncol(expr) == 167L, all(is.finite(expr)), !anyDuplicated(rownames(expr)))
fit <- subset(res, candidate_replication_series == "GSE16011" & is.finite(estimate))
for (i in seq_len(nrow(fit))) {
  r <- fit[i, ]
  m <- subset(rows, variant == r$variant)
  ids <- coverage$probe_set[match(c(r$gene_a, r$gene_b), coverage$symbol)]
  values <- expr[ids[1L], m$gsm] - expr[ids[2L], m$gsm]
  pieces <- split(values, m$group)
  expected <- mean(pieces$case) - mean(pieces$control)
  se <- sqrt(sum(vapply(pieces, function(y) var(y) / (length(y) - 1L), numeric(1))))
  df <- length(values) - 2L
  p <- pt(expected / se * ifelse(r$predicted_direction == "positive", 1, -1), df, lower.tail = FALSE)
  expected_ci <- expected + c(-1, 1) * qt(.975, df) * se
  stopifnot(length(pieces$case) == r$n_case, length(pieces$control) == r$n_control, df == r$df,
            max(abs(c(expected - r$estimate, se - r$se, p - r$directional_p, expected_ci - c(r$lower, r$upper)))) < 1e-8)
}
main <- subset(res, variant == "main")
tested <- is.finite(main$directional_p)
stopifnot(nrow(main) == if (file.exists(file.path(root, "GSE193677_external_effects.tsv"))) 4L else 3L)
stopifnot(any(tested), isTRUE(all.equal(main$directional_holm[tested],
                  p.adjust(main$directional_p[tested], "holm", n = 3L))))
blocked <- subset(main, candidate_replication_series == "GSE179285")
stopifnot(nrow(blocked) == 1L, is.na(blocked$estimate), blocked$analysis_status == "untestable_nonspecific_WIPI1_probe")
cat(nrow(fit), "external estimates, case/control counts, CIs and one-sided p-values verified; Holm family size 3.\n")
for (gene in unique(fit$gene_a)) {
  x <- subset(fit, gene_a == gene & variant != "main")
  cat(gene, "sensitivity effect range:", format(range(x$estimate), digits = 4),
      "; min lower CI:", format(min(x$lower), digits = 4), "\n")
}
