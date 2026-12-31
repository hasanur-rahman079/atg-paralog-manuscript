# External cohort fit: fixed directions, no selection on observed effects.
source("R/pair_statistics.R")
read_tab <- function(path) read.delim(path, check.names = FALSE)
write_tab <- function(x, path) write.table(x, path, sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
root <- "results/replication"
cohort <- "GSE16011"
base <- file.path(root, cohort)
ledger <- read_tab("config/replication_targets.tsv")
probes <- read_tab(file.path(root, "GPL6480_wipi_probe_specificity.tsv"))
stopifnot(sum(probes$symbol == "WIPI1" & probes$screen == "pass") == 0L)
meta <- read_tab(file.path(root, paste0(cohort, "_manifest.tsv")))
expr <- readRDS(file.path(base, "expression.rds"))
qc <- read_tab(file.path(base, "array_qc.tsv"))
map <- read_tab(file.path(base, "cdf_coverage.tsv"))
calls <- read_tab(file.path(base, "mas5_calls.tsv"))
meta <- meta[match(colnames(expr), meta$gsm), ]
stopifnot(identical(meta$gsm, qc$gsm), identical(meta$gsm, names(calls)[-1L]), all(meta$eligible),
          identical(meta$gsm, colnames(expr)), !anyDuplicated(meta$title_key))
robust_flag <- function(values) {
  scale <- mad(values)
  if (scale > 0) abs(values - median(values)) / scale > 3.5 else rep(FALSE, length(values))
}
meta$technical_flag <- robust_flag(log2(qc$raw_pm_median)) | robust_flag(qc$rma_iqr)
meta$distance_flag <- robust_flag(apply(as.matrix(dist(t(expr))), 1L, median))
main <- subset(meta, reason == "historical_brain_comparison")
stopifnot(sum(main$group == "case") == 147L, sum(main$group == "control") == 8L)
sets <- list(main = main, all_specimens = meta, exclude_qc_flags = subset(main, !technical_flag & !distance_flag),
             exclude_technical_flags = subset(main, !technical_flag))
for (id in main$gsm[main$group == "control"]) sets[[paste0("omit_", id)]] <- main[main$gsm != id, ]
write_tab(meta, file.path(root, "GSE16011_qc_adjudication.tsv"))

fit_target <- function(target, samples, variant) {
  target <- as.list(target)
  ids <- map$probe_set[match(c(target$gene_a, target$gene_b), map$symbol)]
  state <- calls[match(ids, calls$probe_set), main$gsm, drop = FALSE]
  fractions <- rowMeans(state == "P")
  fitted <- all(ids %in% rownames(expr)) && all(is.finite(fractions) & fractions >= 0.5)
  group <- factor(samples$group, levels = c("control", "case"))
  design <- model.matrix(~ group)
  inner <- setNames(rep(NA_real_, 6L), c("estimate", "se", "lower", "upper", "p", "df"))
  gene <- c(NA_real_, NA_real_)
  directional <- NA_real_
  estimable <- all(table(group) >= 3L) && qr(design)$rank == ncol(design)
  status <- if (!fitted) "low_or_unavailable_signal" else if (!estimable) "insufficient_comparator_overlap" else "external_cohort_estimate"
  if (fitted && estimable) {
    values <- expr[ids, samples$gsm, drop = FALSE]
    inner <- fit_delta_hc3(values[1, ] - values[2, ], design)
    gene <- lm.fit(design, t(values))$coefficients["groupcase", ]
    stopifnot(abs(inner["estimate"] - (gene[1] - gene[2])) < 1e-8)
    directional <- pt(inner["estimate"] / inner["se"] * ifelse(target$predicted_direction == "positive", 1, -1),
                      df = inner["df"], lower.tail = FALSE)
  }
  data.frame(target, variant, n_case = sum(group == "case"), n_control = sum(group == "control"),
             present_a = fractions[1L], present_b = fractions[2L], effect_a = unname(gene[1L]), effect_b = unname(gene[2L]),
             as.list(inner), directional_p = unname(directional),
             analysis_status = status)
}

gbm <- which(ledger$candidate_replication_series == cohort)
res <- do.call(rbind, lapply(names(sets), function(v) {
  do.call(rbind, lapply(gbm, function(j) fit_target(ledger[j, ], sets[[v]], v)))
}))
blocked <- res[NA_integer_, ]
blocked[names(ledger)] <- ledger[ledger$candidate_replication_series == "GSE179285", ]
blocked$variant <- "main"
blocked$analysis_status <- "untestable_nonspecific_WIPI1_probe"
res <- rbind(res, blocked)
fallback <- file.path(root, "GSE193677_external_effects.tsv")
if (file.exists(fallback)) {
  cr <- read_tab(fallback)
  stopifnot(identical(names(cr), names(res)), sum(cr$variant == "main") == 1L)
  res <- rbind(res, cr)
}
res$directional_holm <- NA_real_
primary <- res$variant == "main" & is.finite(res$directional_p)
res$directional_holm[primary] <- p.adjust(res$directional_p[primary], method = "holm", n = nrow(ledger))
write_tab(res, file.path(root, "external_pair_effects.tsv"))
fit_rows <- do.call(rbind, lapply(names(sets), function(v) data.frame(variant = v, gsm = sets[[v]]$gsm, group = sets[[v]]$group)))
write_tab(fit_rows, file.path(root, "GSE16011_fit_rows.tsv"))
print(subset(res, variant == "main", c("candidate_replication_series", "gene_a", "gene_b", "n_case", "n_control", "estimate", "lower", "upper", "directional_holm", "analysis_status")), row.names = FALSE)
