# Build pre-model QC and design summaries; never fit a disease effect here.
read_tsv <- function(base, name) {
  read.delim(file.path(base, name), check.names = FALSE, comment.char = "")
}
write_tsv <- function(x, base, name) {
  write.table(x, file.path(base, name), sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
}
robust_z <- function(x) {
  scale <- stats::mad(x)
  if (!is.finite(scale) || scale == 0) return(rep(NA_real_, length(x)))
  abs(x - stats::median(x)) / scale
}

signal_table <- function(cov, calls, agreement, expr) {
  states <- as.matrix(calls[, -1L, drop = FALSE])
  stopifnot(all(states %in% c("P", "M", "A")))
  assess <- match(cov$probe_set, calls$probe_set)
  present <- rowMeans(states == "P")
  set_median <- apply(expr, 1L, stats::median)
  cov$mas5_present_fraction <- present[assess]
  cov$median_rma <- unname(set_median[cov$probe_set])
  cov$median_pm_spearman <- agreement$median_pm_spearman[match(cov$probe_set, agreement$probe_set)]
  cov$signal_status <- ifelse(cov$pm_probes == 0, "absent_from_cdf",
                       ifelse(is.na(cov$mas5_present_fraction), "detection_unavailable",
                       ifelse(cov$mas5_present_fraction < 0.5, "low_pooled_detection", "pooled_detection_ge_50pct")))
  cov
}

inspect_cohort <- function(series, pairs) {
  base <- file.path("results/preprocess", series)
  meta <- read_tsv(base, "metadata_join.tsv")
  # read.delim's default NA marker is case-sensitive; GEO parser lowercases values.
  for (field in c("age", "bmi")) {
    values <- as.character(meta[[field]])
    values[tolower(values) %in% c("", "na", "n/a", "unknown")] <- NA_character_
    parsed <- suppressWarnings(as.numeric(values))
    if (any(is.na(parsed) & !is.na(values))) stop("Non-numeric ", field, " in ", series)
    meta[[field]] <- parsed
  }
  qc <- read_tsv(base, "array_qc.tsv")
  cov <- read_tsv(base, "cdf_coverage.tsv")
  calls <- read_tsv(base, "mas5_calls.tsv")
  agreement <- read_tsv(base, "pm_agreement.tsv")
  exp <- readRDS(file.path(base, "expression.rds"))
  stopifnot(identical(meta$gsm, qc$gsm), identical(qc$gsm, colnames(exp)),
            identical(qc$gsm, names(calls)[-1L]), !anyDuplicated(calls$probe_set),
            setequal(agreement$probe_set, cov$probe_set[cov$pm_probes > 0L]))
  signal <- signal_table(cov, calls, agreement, exp)
  write_tsv(signal, base, "gene_signal_review.tsv")
  pair <- do.call(rbind, lapply(pairs, function(pair) {
    sub <- signal[match(unlist(pair), signal$symbol), ]
    state <- if (any(sub$pm_probes == 0)) "unmeasurable_cdf" else
      if (anyNA(sub$mas5_present_fraction)) "detection_unavailable" else
      if (all(sub$mas5_present_fraction >= 0.5)) "both_pass_pooled_screen" else "low_signal_review"
    data.frame(a = sub$symbol[1L], b = sub$symbol[2L], present_a = sub$mas5_present_fraction[1L],
               present_b = sub$mas5_present_fraction[2L], rho_a = sub$median_pm_spearman[1L],
               rho_b = sub$median_pm_spearman[2L], signal_screen = state)
  }))
  write_tsv(pair, base, "pair_signal_review.tsv")

  # Technical flags are label blind. Global expression distance is not used
  # as a technical flag: it can reflect real case-control biology.
  qc$z_log_raw_pm <- robust_z(log2(qc$raw_pm_median))
  qc$z_rma_iqr <- robust_z(qc$rma_iqr)
  qc$median_rma_distance <- apply(as.matrix(stats::dist(t(exp))), 1L, stats::median)
  qc$z_rma_distance <- robust_z(qc$median_rma_distance)
  qc$technical_flag <- rowSums(qc[c("z_log_raw_pm", "z_rma_iqr")] > 3.5, na.rm = TRUE) > 0
  qc$distance_flag <- !is.na(qc$z_rma_distance) & qc$z_rma_distance > 3.5
  qc$qc_disposition <- ifelse(qc$technical_flag | qc$distance_flag, "manual_review_retain_for_now", "no_screen_flag")
  write_tsv(qc, base, "array_qc_review.tsv")

  manifest <- cbind(meta, qc[, c("technical_flag", "distance_flag", "qc_disposition")])
  model_rows <- rep(TRUE, nrow(meta))
  formula <- ~ group
  if (series == "GSE76894") {
    tab <- table(meta$batch, meta$group)
    write_tsv(as.data.frame.matrix(tab) |> transform(batch = rownames(tab)), base, "batch_support.tsv")
    shared <- rownames(tab)[apply(tab, 1L, function(n) all(n > 0L))]
    complete <- complete.cases(meta[, c("age", "sex", "bmi", "batch")])
    model_rows <- complete & meta$batch %in% shared
    manifest$complete_covariates <- complete
    manifest$shared_batch <- meta$batch %in% shared
    formula <- ~ group + age + sex + bmi + factor(batch)
  }
  manifest$design_candidate <- model_rows
  write_tsv(manifest, base, "candidate_model_manifest.tsv")
  d <- meta[model_rows, ]
  design <- model.matrix(formula, data = d)
  stopifnot(nrow(design) == nrow(d))
  counts <- table(d$group)
  data.frame(series = series, audit_n = nrow(meta), technical_flags = sum(qc$technical_flag),
             distance_flags = sum(qc$distance_flag), unparsed_title_keys = sum(meta$title_key_status == "unparsed"),
             repeated_title_keys = length(unique(meta$title_key[meta$title_key_status == "repeated"])),
             candidate_case = unname(counts["case"]), candidate_control = unname(counts["control"]),
             design_rank = qr(design)$rank, design_columns = ncol(design),
             residual_df = nrow(design) - qr(design)$rank, formula = paste(deparse(formula), collapse = ""),
             pairs_passing_signal_screen = sum(pair$signal_screen == "both_pass_pooled_screen"))
}

config <- jsonlite::fromJSON("config/study.json", simplifyVector = FALSE)
cohorts <- Filter(function(x) identical(x$platform, "GPL570"), config$discovery)
summary <- do.call(rbind, lapply(names(cohorts), inspect_cohort, pairs = config$primary_pairs))
write_tsv(summary, "results/preprocess", "model_readiness.tsv")
print(summary, row.names = FALSE)
