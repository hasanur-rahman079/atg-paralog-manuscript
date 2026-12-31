# Independent sandwich check on the RNA-seq external cohort.
root <- "results/replication"
read_tab <- function(name) read.delim(file.path(root, name), check.names = FALSE)
values <- read_tab("GSE193677_wipi_counts.tsv")
rows <- read_tab("GSE193677_fit_rows.tsv")
results <- read_tab("GSE193677_external_effects.tsv")
stopifnot(nrow(results) == 4L, !anyDuplicated(values$participant_key),
          all(colMeans(values[c("wipi1", "wipi2")] / values$deposited_library_sum >= 1e-6) >= 0.5))
for (i in seq_len(nrow(results))) {
  record <- results[i, ]
  m <- subset(rows, variant == record$variant)
  stopifnot(length(unique(m$offset)) == 1L)
  x <- as.matrix(m[, -(1:3)])
  x <- x[, colSums(is.na(x)) == 0L, drop = FALSE]
  matched <- values[match(m$gsm, values$gsm), ]
  y <- log2((matched$wipi1 + m$offset) / (matched$wipi2 + m$offset))
  inverse <- solve(crossprod(x))
  beta <- drop(inverse %*% crossprod(x, y))
  names(beta) <- colnames(x)
  leverage <- rowSums((x %*% inverse) * x)
  errors <- (y - drop(x %*% beta)) / (1 - leverage)
  se <- sqrt(diag(inverse %*% crossprod(x * errors) %*% inverse))["groupcase"]
  df <- nrow(x) - ncol(x)
  estimate <- beta["groupcase"]
  intervals <- estimate + c(-1, 1) * qt(.975, df) * se
  stopifnot(sum(matched$group == "case") == record$n_case, sum(matched$group == "control") == record$n_control,
            max(abs(c(estimate - record$estimate, se - record$se, intervals - c(record$lower, record$upper),
                      pt(estimate / se, df, lower.tail = FALSE) - record$directional_p))) < 1e-8)
}
cat(nrow(results), "RNA-seq external estimates, group counts, CIs and one-sided p-values verified.\n")
