# Fit discovery effects from frozen QC outputs. No external cohort enters this step.
source("R/pair_statistics.R")
read_tab <- function(base, name) read.delim(file.path(base, name), check.names = FALSE)
write_tab <- function(x, out, file) {
  write.table(x, file.path(out, file), sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
}

make_variants <- function(main, variants) {
  sets <- list(main = main)
  if ("exclude_flags" %in% variants) sets$exclude_flags <- subset(main, !technical_flag & !distance_flag)
  if ("explicit_labels" %in% variants) sets$explicit_labels <- subset(main, explicit_label == 1L)
  if ("leave_one_control" %in% variants) {
    for (id in main$gsm[main$group == "control"]) sets[[paste0("omit_", id)]] <- main[main$gsm != id, ]
  }
  sets
}

fit_one <- function(series, variant, samples, expr, panel, pairs, formula) {
  if (anyDuplicated(samples$title_key) || anyNA(samples$title_key) ||
      !all(samples$title_key_status == "unique")) stop("Analysis unit linkage requires review: ", series)
  samples$group <- factor(samples$group, levels = c("control", "case"))
  counts <- table(samples$group)
  design <- model.matrix(formula, samples, na.action = na.fail)
  stopifnot(nrow(design) == nrow(samples), min(counts) >= 3L, qr(design)$rank == ncol(design),
            !anyDuplicated(samples$gsm), all(samples$gsm %in% colnames(expr)))
  e <- expr[, samples$gsm, drop = FALSE]
  fit <- limma::eBayes(limma::lmFit(e, design))
  tt <- limma::topTable(fit, coef = "groupcase", number = Inf, sort.by = "none", confint = TRUE)
  idx <- match(panel$probe_set, rownames(tt))
  genes <- data.frame(series, variant, symbol = panel$symbol, probe_set = panel$probe_set,
                      n_case = unname(counts["case"]), n_control = unname(counts["control"]),
                      log2fc = tt$logFC[idx], lower = tt$CI.L[idx], upper = tt$CI.R[idx],
                      p = tt$P.Value[idx], q_panel = p.adjust(tt$P.Value[idx], "BH"), q_genome = tt$adj.P.Val[idx])
  effects <- lapply(seq_len(nrow(pairs)), function(j) {
    pair <- pairs[j, ]
    g <- genes[match(c(pair$a, pair$b), genes$symbol), ]
    stat <- setNames(rep(NA_real_, 6L), c("estimate", "se", "lower", "upper", "p", "df"))
    if (all(g$probe_set %in% rownames(e))) {
      stat <- fit_delta_hc3(e[g$probe_set[1L], ] - e[g$probe_set[2L], ], design)
      stopifnot(isTRUE(all.equal(unname(stat["estimate"]), g$log2fc[1L] - g$log2fc[2L], tolerance = 1e-8)))
    }
    data.frame(series, variant, a = pair$a, b = pair$b, signal_screen = pair$signal_screen,
               n_case = unname(counts["case"]), n_control = unname(counts["control"]),
               effect_a = g$log2fc[1L], effect_b = g$log2fc[2L], as.list(stat))
  })
  design_rows <- cbind(data.frame(series, variant, gsm = samples$gsm), as.data.frame(design))
  list(genes = genes, effects = do.call(rbind, effects), design = design_rows)
}

main <- function() {
  cfg <- jsonlite::fromJSON("config/discovery_models.json", simplifyVector = FALSE)
  study <- jsonlite::fromJSON("config/study.json", simplifyVector = FALSE)
  out <- "results/discovery"
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  by_series <- lapply(names(cfg$models), function(series) {
    base <- file.path("results/preprocess", series)
    config <- cfg$models[[series]]
    m <- read_tab(base, "candidate_model_manifest.tsv")
    expr <- readRDS(file.path(base, "expression.rds"))
    panel <- read_tab(base, "cdf_coverage.tsv")
    pairs <- read_tab(base, "pair_signal_review.tsv")
    stopifnot(identical(pairs$a, vapply(study$primary_pairs, `[[`, character(1), 1L)),
              identical(pairs$b, vapply(study$primary_pairs, `[[`, character(1), 2L)),
              identical(m$gsm, colnames(expr)), is.logical(m$design_candidate))
    sets <- make_variants(subset(m, design_candidate), unlist(config$variants))
    runs <- lapply(names(sets), function(v) fit_one(series, v, sets[[v]], expr, panel, pairs, as.formula(config$formula)))
    write_tab(do.call(rbind, lapply(runs, `[[`, "design")), out, paste0(series, "_design_rows.tsv"))
    runs
  })
  runs <- unlist(by_series, recursive = FALSE)
  effects <- do.call(rbind, lapply(runs, `[[`, "effects"))
  genes <- do.call(rbind, lapply(runs, `[[`, "genes"))
  effects$q_primary <- effects$p_holm_primary <- NA_real_
  use <- effects$variant == cfg$primary_variant & effects$signal_screen == cfg$assay_status_primary
  stopifnot(all(is.finite(effects$p[use])))
  effects$q_primary[use] <- p.adjust(effects$p[use], "BH")
  effects$p_holm_primary[use] <- p.adjust(effects$p[use], "holm")
  effects$discovery_status <- ifelse(effects$variant != cfg$primary_variant, "sensitivity",
    ifelse(is.na(effects$p), "unavailable", ifelse(!use, "exploratory_low_signal",
      ifelse(effects$q_primary < cfg$discovery_fdr, "discovery_hit", "not_significant"))))
  absent <- lapply(names(cfg$unavailable_cohorts), function(series) {
    x <- effects[rep(NA_integer_, length(study$primary_pairs)), ]
    x$series <- series
    x$variant <- cfg$primary_variant
    x$a <- vapply(study$primary_pairs, `[[`, character(1), 1L)
    x$b <- vapply(study$primary_pairs, `[[`, character(1), 2L)
    x$signal_screen <- cfg$unavailable_cohorts[[series]]
    x$discovery_status <- "unavailable"
    x
  })
  effects <- do.call(rbind, c(list(effects), absent))
  write_tab(effects, out, "pair_effects.tsv")
  write_tab(genes, out, "gene_effects.tsv")
  capture.output(utils::sessionInfo(), file = file.path(out, "session-info.txt"))
  cat(sum(use), "eligible primary tests;", sum(effects$discovery_status == "discovery_hit"), "BH discoveries; no replication run.\n")
}
main()
