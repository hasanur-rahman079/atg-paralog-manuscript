# Draw the discovery and external contrasts directly from locked result tables.
read_tsv <- function(file) read.delim(file, check.names = FALSE)
write_tsv <- function(x, file) write.table(x, file, sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
main <- subset(read_tsv("results/discovery/pair_effects.tsv"), variant == "main" & discovery_status == "discovery_hit")
ext <- subset(read_tsv("results/replication/external_pair_effects.tsv"), variant == "main" & is.finite(estimate))
key <- function(s, a, b) paste(s, a, b, sep = "_")
ix <- match(key(main$series, main$a, main$b), key(ext$discovery_series, ext$gene_a, ext$gene_b))
stopifnot(!anyNA(ix), !anyDuplicated(ix), length(ix) == nrow(ext))
ext <- ext[ix, ]
source <- data.frame(panel = rep(seq_len(nrow(main)), each = 2L),
  context = rep(c("Glioblastoma", "Glioblastoma", "Colonic Crohn's"), each = 2L),
  pair = rep(paste(main$a, main$b, sep = " - "), each = 2L),
  role = rep(c("Discovery", "External"), nrow(main)),
  gse = c(rbind(main$series, ext$candidate_replication_series)),
  assay = c(rbind(rep("Array", nrow(main)), ifelse(ext$candidate_replication_series == "GSE193677", "RNA-seq", "Array"))),
  estimate = c(rbind(main$estimate, ext$estimate)), lower = c(rbind(main$lower, ext$lower)),
  upper = c(rbind(main$upper, ext$upper)), n_case = c(rbind(main$n_case, ext$n_case)),
  n_control = c(rbind(main$n_control, ext$n_control)), adjusted_p = c(rbind(main$q_primary, ext$directional_holm)))
stopifnot(all(source$lower < source$estimate & source$estimate < source$upper))
out <- "results/figures"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
write_tsv(source, file.path(out, "external_forest_source.tsv"))

plot_forest <- function() {
  par(mar = c(4.4, 17.1, 1, 6), family = "sans", las = 1, fg = "#263447", col.axis = "#263447")
  y <- c(8, 7, 5, 4, 2, 1)
  limits <- range(c(0, source$lower, source$upper))
  padding <- diff(limits) * 0.1
  plot.new()
  plot.window(xlim = limits + c(-padding, padding), ylim = c(0.35, 9.35), ylab = "", xlab = "")
  axis(1, cex.axis = .86)
  abline(v = 0, lty = 2, col = "#8693a3")
  abline(h = c(6.45, 3.45), col = "#dde4ec")
  colours <- ifelse(source$role == "Discovery", "#405569", "#087e73")
  segments(source$lower, y, source$upper, y, lwd = 2, col = colours)
  points(source$estimate, y, pch = ifelse(source$role == "Discovery", 19, 18), cex = 1.24, col = colours)

  mtext("Case-control shift in signed log2 expression difference (95% CI)", side = 1, line = 2.45, cex = .94)
  for (i in seq_len(nrow(source))) {
    r <- source[i, ]
    mtext(sprintf("%s  %s  |  %s  |  %d / %d", r$role, r$gse, r$assay, r$n_case, r$n_control),
          side = 2, at = y[i], line = .65, adj = 1, cex = .82, col = colours[i])
    p <- formatC(r$adjusted_p, format = "g", digits = 2)
    mtext(p, side = 4, at = y[i], line = .8, adj = 0, cex = .82, col = colours[i])
  }
  headings <- source[source$role == "Discovery", ]
  mtext(paste(headings$context, headings$pair, sep = "  |  "), side = 2, at = y[c(1, 3, 5)] + .66,
        line = .65, adj = 1, cex = .87, font = 2)
  mtext("Adjusted P", side = 4, at = 8.66, line = .8, adj = 0, cex = .82, font = 2)
}

png(file.path(out, "external_forest.png"), width = 3000, height = 1720, res = 300, type = "cairo", bg = "white")
plot_forest()
invisible(dev.off())
cairo_pdf(file.path(out, "external_forest.pdf"), width = 10, height = 1720 / 300)
plot_forest()
invisible(dev.off())
