# Normalize public GPL570 CEL files with the frozen GPL28718 (Brainarray v23) CDF.
# Group labels are used only for the already-frozen inclusion rules, not for QC.
write_tsv <- function(x, path) {
  write.table(x, path, sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
}

copy_gzip <- function(source, target) {
  from <- gzfile(source, "rb")
  on.exit(close(from))
  to <- file(target, "wb")
  on.exit(close(to), add = TRUE)
  repeat {
    bytes <- readBin(from, "raw", n = 1048576L)
    if (!length(bytes)) break
    writeBin(bytes, to)
  }
}

extract_arrays <- function(archive, wanted, scratch) {
  members <- utils::untar(archive, list = TRUE)
  valid <- grepl("^GSM[0-9]+[A-Za-z0-9_.-]*[.](CEL|CHP)([.]gz)?$", members, ignore.case = TRUE)
  ancillary <- members == "GPL8542_Hs133P_Hs_ENTREZG.cdf.gz"
  if (!length(members) || !all(valid | ancillary)) stop("Unexpected CEL archive member names")
  members <- members[grepl("[.]CEL([.]gz)?$", members, ignore.case = TRUE)]
  gsm <- sub("^(GSM[0-9]+).*", "\\1", members)
  if (anyDuplicated(gsm) || !all(wanted %in% gsm)) stop("Duplicate or missing GSM in CEL archive")
  selected <- members[match(wanted, gsm)]
  stopifnot(utils::untar(archive, files = selected, exdir = scratch) == 0L)
  paths <- file.path(scratch, selected)
  stopifnot(all(file.exists(paths)))
  paths
}

panel_coverage <- function(panel, hgnc_file, cdf, probe_file) {
  hgnc <- read.delim(hgnc_file, colClasses = "character", quote = "", comment.char = "")
  hgnc <- hgnc[hgnc$status == "Approved" & hgnc$symbol %in% panel, ]
  stopifnot(!anyDuplicated(hgnc$symbol), all(panel %in% hgnc$symbol))
  hgnc <- hgnc[match(panel, hgnc$symbol), ]
  stopifnot(all(grepl("^[0-9]+$", hgnc$entrez_id)))
  ids <- paste0(hgnc$entrez_id, "_at")
  pm_count <- vapply(ids, function(id) {
    if (!exists(id, envir = cdf, inherits = FALSE)) return(0L)
    sum(!is.na(get(id, envir = cdf, inherits = FALSE)[, 1L]))
  }, integer(1))
  probes <- read.delim(gzfile(probe_file), colClasses = "character", check.names = FALSE)
  sequences <- split(toupper(probes[["Probe Sequence"]]), probes[["Probe Set Name"]])
  counts <- vapply(ids, function(id) length(unique(sequences[[id]])), integer(1))
  data.frame(symbol = panel, hgnc_id = hgnc$hgnc_id, entrez_id = hgnc$entrez_id,
             ensembl_id = hgnc$ensembl_gene_id, probe_set = ids, pm_probes = unname(pm_count),
             published_unique_sequences = unname(counts),
             cdf_status = ifelse(pm_count > 0L, "present_in_frozen_cdf", "absent_from_frozen_cdf"))
}

main <- function(args) {
  if (!length(args) %in% c(2L, 3L)) stop("Usage: preprocess_gpl570.R GSE_ACCESSION OUTPUT_DIR [EQUIVALENT_ARRAY_MANIFEST]")
  series_id <- args[[1L]]
  stopifnot(grepl("^GSE[0-9]+$", series_id))
  out <- args[[2L]]
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  config <- jsonlite::fromJSON("config/study.json", simplifyVector = FALSE)
  if (length(args) == 3L) {
    elig <- read.delim(args[[3L]])
    stopifnot(is.logical(elig$eligible))
    gsm <- sort(elig$gsm[elig$eligible])
  } else {
    stopifnot(identical(config$discovery[[series_id]]$platform, "GPL570"))
    elig <- read.delim("results/audit/sample_eligibility.tsv")
    gsm <- sort(elig$sample[elig$series == series_id & elig$status %in% c("case", "control")])
  }
  stopifnot(length(gsm) >= 3L, !anyDuplicated(gsm))
  scratch <- tempfile("atg-cel-")
  dir.create(scratch)
  on.exit(unlink(scratch, recursive = TRUE), add = TRUE)
  paths <- extract_arrays(file.path("data/raw/cel", paste0(series_id, "_RAW.tar")), gsm, scratch)

  cdf_base <- "data/raw/cdf/GPL28718_HGU133Plus2_Hs_ENTREZG"
  unpacked <- file.path(scratch, "GPL28718.cdf")
  copy_gzip(paste0(cdf_base, ".cdf.gz"), unpacked)
  cdf_name <- "brainarrayv23atgcdf"
  cdf <- makecdfenv::make.cdf.env(basename(unpacked), dirname(unpacked), verbose = FALSE)
  cdf_lookup <- new.env(parent = emptyenv())
  assign(cdf_name, cdf, envir = cdf_lookup)
  settings <- getOption("BioC")
  settings$affy$probesloc <- list(list(what = "environment", where = cdf_lookup))
  previous <- options(BioC = settings)
  on.exit(options(previous), add = TRUE)

  physical <- affyio::read.celfile.header(paths[[1L]])$cdfName
  if (!identical(physical, "HG-U133_Plus_2")) stop("Unexpected physical array type: ", physical)
  cov <- panel_coverage(unlist(config$panel), "data/raw/annotation/hgnc_complete_set.txt",
                        cdf, paste0(cdf_base, "_probe_tab.txt.gz"))
  # MAS5 is an orthogonal PM/MM diagnostic, not the expression estimator.
  # Only test panel sets with complete PM/MM pairing in the pinned CDF.
  present <- cov$probe_set[cov$pm_probes > 0L]
  matched <- vapply(present, function(id) {
    idx <- get(id, envir = cdf, inherits = FALSE)
    ncol(idx) >= 2L && all(!is.na(idx[, 1:2, drop = FALSE]))
  }, logical(1))
  panel_cdf <- list2env(mget(present[matched], envir = cdf, inherits = FALSE),
                        parent = emptyenv())
  diagnostics <- lapply(split(seq_along(gsm), ceiling(seq_along(gsm) / 24)), function(i) {
    arr <- affy::ReadAffy(filenames = paths[i], sampleNames = gsm[i], cdfname = cdf_name)
    stopifnot(identical(affy::getCdfInfo(arr), cdf))
    raw <- apply(affy::pm(arr), 2L, stats::median)
    panel_pm <- lapply(present, function(id) affy::pm(arr, id))
    assign(cdf_name, panel_cdf, envir = cdf_lookup)
    mas5 <- tryCatch(Biobase::exprs(affy::mas5calls(arr, verbose = FALSE)),
                      finally = assign(cdf_name, cdf, envir = cdf_lookup))
    list(raw = raw, pm = panel_pm, calls = mas5)
  })
  raw_median <- unlist(lapply(diagnostics, `[[`, "raw"), use.names = FALSE)
  calls <- do.call(cbind, lapply(diagnostics, `[[`, "calls"))
  stopifnot(identical(colnames(calls), gsm), setequal(rownames(calls), present[matched]),
            !anyNA(calls), all(calls %in% c("P", "M", "A")))
  # Probe agreement uses uncorrected PMs: rank correlation across arrays for
  # all pairs within a set. Shared sample-level intensity can inflate it.
  agreement <- vapply(seq_along(present), function(j) {
    probes <- do.call(cbind, lapply(diagnostics, function(d) d$pm[[j]]))
    if (nrow(probes) < 2L) return(NA_real_)
    r <- suppressWarnings(stats::cor(t(probes), method = "spearman"))
    z <- r[upper.tri(r) & is.finite(r)]
    if (length(z)) stats::median(z) else NA_real_
  }, numeric(1))
  write_tsv(data.frame(probe_set = rownames(calls), calls, check.names = FALSE),
            file.path(out, "mas5_calls.tsv"))
  write_tsv(data.frame(probe_set = present, median_pm_spearman = unname(agreement)),
            file.path(out, "pm_agreement.tsv"))
  # Keep normalization cohort-wide; only the per-array diagnostic input is batched.
  invisible(gc())
  expr <- Biobase::exprs(affy::justRMA(filenames = basename(paths), celfile.path = scratch,
                                      sampleNames = gsm, cdfname = cdf_name, verbose = TRUE, destructive = TRUE))
  stopifnot(identical(colnames(expr), gsm), all(is.finite(expr)), !anyDuplicated(rownames(expr)))
  pca <- stats::prcomp(t(expr), center = TRUE, scale. = FALSE, rank. = 2L)
  qc <- data.frame(gsm = gsm, raw_pm_median = unname(raw_median),
                   rma_median = apply(expr, 2L, stats::median),
                   rma_iqr = apply(expr, 2L, stats::IQR),
                   pc1 = pca$x[, 1L], pc2 = pca$x[, 2L])
  pairs <- do.call(rbind, lapply(config$primary_pairs, function(pair) {
    counts <- cov$pm_probes[match(unlist(pair), cov$symbol)]
    data.frame(gene_a = pair[[1L]], gene_b = pair[[2L]], pm_a = counts[[1L]], pm_b = counts[[2L]],
               cdf_status = if (all(counts > 0L)) "both_in_frozen_cdf" else "incomplete_in_frozen_cdf",
               signal_status = "not_adjudicated")
  }))
  stopifnot(all(cov$probe_set[cov$pm_probes > 0L] %in% rownames(expr)))
  saveRDS(expr, file.path(out, "expression.rds"))
  write_tsv(qc, file.path(out, "array_qc.tsv"))
  write_tsv(cov, file.path(out, "cdf_coverage.tsv"))
  write_tsv(pairs, file.path(out, "cdf_pair_coverage.tsv"))
  capture.output(utils::sessionInfo(), file = file.path(out, "session-info.txt"))
  message(nrow(expr), " normalized features across ", ncol(expr), " arrays. No disease effects fitted.")
}

main(commandArgs(trailingOnly = TRUE))
