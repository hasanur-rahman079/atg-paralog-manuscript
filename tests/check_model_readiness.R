# Independent reconciliation of discovery QC outputs against saved input tables.
base <- "results/preprocess"
read_tab <- function(path) read.delim(path, check.names = FALSE)
summary <- read_tab(file.path(base, "model_readiness.tsv"))
for (i in seq_len(nrow(summary))) {
  row <- summary[i, ]
  path <- file.path(base, row$series)
  manifest <- read_tab(file.path(path, "candidate_model_manifest.tsv"))
  call_map <- read_tab(file.path(path, "mas5_calls.tsv"))
  pair <- read_tab(file.path(path, "pair_signal_review.tsv"))
  gene <- read_tab(file.path(path, "gene_signal_review.tsv"))
  expected <- apply(call_map[, -1L, drop = FALSE], 1L, function(values) sum(values == "P") / length(values))
  observed <- gene$mas5_present_fraction[match(call_map$probe_set, gene$probe_set)]
  stopifnot(isTRUE(all.equal(unname(expected), observed)),
            !anyDuplicated(manifest$gsm), nrow(manifest) == row$audit_n,
            sum(manifest$technical_flag) == row$technical_flags,
            sum(manifest$distance_flag) == row$distance_flags,
            sum(manifest$design_candidate & manifest$group == "case") == row$candidate_case,
            sum(manifest$design_candidate & manifest$group == "control") == row$candidate_control,
            row$design_rank == row$design_columns, nrow(pair) == 6L,
            sum(pair$signal_screen == "both_pass_pooled_screen") == row$pairs_passing_signal_screen,
            pair$signal_screen[pair$b == "BECN2"] == "unmeasurable_cdf")
  if (row$series == "GSE76894") {
    supported <- table(subset(manifest, design_candidate)[, c("batch", "group")])
    stopifnot(all(supported > 0L), sum(!manifest$complete_covariates) == 1L,
              identical(sort(rownames(supported)), c("1", "2", "3", "5")))
  }
  cat(row$series, ": QC, manifest and detection summaries reconciled\n", sep = "")
}
