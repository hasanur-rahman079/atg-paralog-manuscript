# Numerically reconcile figure source tables against the saved analysis outputs.
read_tsv <- function(file) read.delim(file, check.names = FALSE)
get_fig <- function(name) read_tsv(file.path("results/figures", paste0(name, "_source.tsv")))
equal <- function(a, b) isTRUE(all.equal(a, b, tolerance = 1e-12, check.attributes = FALSE))
key <- function(...) paste(..., sep = ":")
flow <- get_fig("fig1_design")
a <- read_tsv("results/audit/cohort_summary.tsv")
r <- read_tsv("results/preprocess/model_readiness.tsv")
a <- a[match(flow$series, a$series), ]; r <- r[match(flow$series, r$series), ]
stopifnot(nrow(flow) == 4L, !anyDuplicated(flow$series), equal(flow$deposited, a$case + a$control + a$excluded),
          identical(flow$platform, a$platform), equal(flow$eligible_cases, a$case), equal(flow$eligible_controls, a$control),
          equal(flow$modeled_cases, r$candidate_case), equal(flow$modeled_controls, r$candidate_control),
          equal(flow$primary_pairs, r$pairs_passing_signal_screen))

g <- get_fig("fig2_gene_effects")
gg <- subset(read_tsv("results/discovery/gene_effects.tsv"), variant == "main")
j <- match(key(g$series, g$symbol), key(gg$series, gg$symbol))
stopifnot(nrow(g) == 140L, sum(is.finite(g$log2fc)) == 102L, !anyDuplicated(key(g$series, g$symbol)),
          equal(g[c("log2fc", "lower", "upper", "q_panel", "n_case", "n_control")],
                gg[j, c("log2fc", "lower", "upper", "q_panel", "n_case", "n_control")]),
          all(is.na(g$log2fc[g$series == "GSE33000" | g$symbol == "BECN2"])))

p <- get_fig("fig3_pair_effects")
pp <- subset(read_tsv("results/discovery/pair_effects.tsv"), variant == "main")
i <- match(key(p$series, p$a, p$b), key(pp$series, pp$a, pp$b))
stopifnot(length(unique(i)) == 24L, !anyNA(i), nrow(p) == 24L,
          equal(p[names(pp)], pp[i, ]), sum(is.finite(p$q_primary)) == 9L,
          sum(p$discovery_status == "discovery_hit") == 3L)

f <- get_fig("external_forest")
h <- subset(pp, discovery_status == "discovery_hit")
e <- subset(read_tsv("results/replication/external_pair_effects.tsv"), variant == "main" & is.finite(estimate))
stopifnot(nrow(f) == 6L, sum(f$role == "Discovery") == 3L, sum(f$role == "External") == 3L)
for (i in seq_len(nrow(f))) {
  row <- f[i, ]; genes <- strsplit(row$pair, " - ", fixed = TRUE)[[1L]]
  x <- if (row$role == "Discovery") subset(h, series == row$gse & a == genes[1] & b == genes[2]) else
    subset(e, candidate_replication_series == row$gse & gene_a == genes[1] & gene_b == genes[2])
  fields <- c("estimate", "lower", "upper", "n_case", "n_control")
  q <- if (row$role == "Discovery") x$q_primary else x$directional_holm
  stopifnot(nrow(x) == 1L, equal(row[fields], x[fields]), equal(row$adjusted_p, q))
}
cat("Verified 4 design rows, 140 gene cells, 24 planned discovery contrasts and 6 external-figure rows.\n")
