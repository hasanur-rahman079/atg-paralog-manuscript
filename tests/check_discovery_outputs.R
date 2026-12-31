# Independent output check against saved expression and exact fitted design rows.
read_tsv <- function(file) read.delim(file, check.names = FALSE)
path <- "results/discovery"
pair <- read_tsv(file.path(path, "pair_effects.tsv"))
main <- subset(pair, variant == "main")
stopifnot(nrow(main) == 24L, !anyDuplicated(main[c("series", "a", "b")]))
primary <- !is.na(main$q_primary)
stopifnot(sum(primary) == 9L, all(main$signal_screen[primary] == "both_pass_pooled_screen"),
          isTRUE(all.equal(main$q_primary[primary], p.adjust(main$p[primary], "BH"))),
          isTRUE(all.equal(main$p_holm_primary[primary], p.adjust(main$p[primary], "holm"))))
for (gse in unique(pair$series[is.finite(pair$estimate)])) {
  expr <- readRDS(file.path("results/preprocess", gse, "expression.rds"))
  cov <- read_tsv(file.path("results/preprocess", gse, "cdf_coverage.tsv"))
  rows <- read_tsv(file.path(path, paste0(gse, "_design_rows.tsv")))
  fit_rows <- subset(pair, series == gse & is.finite(estimate))
  for (i in seq_len(nrow(fit_rows))) {
    r <- fit_rows[i, ]
    m <- rows[rows$variant == r$variant, ]
    x <- as.matrix(m[, -(1:3)])
    stopifnot(sum(x[, "groupcase"]) == r$n_case, sum(1 - x[, "groupcase"]) == r$n_control)
    y_ids <- cov$probe_set[match(c(r$a, r$b), cov$symbol)]
    y <- expr[y_ids[1L], m$gsm] - expr[y_ids[2L], m$gsm]
    inv <- solve(crossprod(x))
    co <- inv %*% crossprod(x, y)
    resid <- y - drop(x %*% co)
    lever <- rowSums((x %*% inv) * x)
    se <- sqrt(diag(inv %*% crossprod(x * (resid / (1 - lever))) %*% inv))["groupcase"]
    stopifnot(max(abs(c(r$estimate - co["groupcase", 1L], r$se - se,
                        r$lower - (r$estimate - qt(0.975, r$df) * se),
                        r$upper - (r$estimate + qt(0.975, r$df) * se),
                        r$p - 2 * pt(-abs(r$estimate/se), r$df)))) < 1e-8)
  }
  cat(gse, ":", nrow(fit_rows), "HC3 estimates and confidence intervals verified\n")
}
hits <- subset(main, discovery_status == "discovery_hit")
for (i in seq_len(nrow(hits))) {
  r <- hits[i, ]
  sensitivity <- pair[pair$series == r$series & pair$a == r$a & pair$b == r$b & pair$variant != "main", ]
  cat(r$series, r$a, r$b, "sensitivity effect range:", format(range(sensitivity$estimate), digits = 4),
      "; all sensitivity CIs above zero:", all(sensitivity$lower > 0), "\n")
}
