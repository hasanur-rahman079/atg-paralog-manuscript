# Apply the frozen fallback design to the deposited count-like matrix.
source("R/pair_statistics.R")
root <- "results/replication"
read_tab <- function(name) read.delim(file.path(root, name))
write_tab <- function(x, name) write.table(x, file.path(root, name), sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
x <- read_tab("GSE193677_wipi_counts.tsv")
stopifnot(!anyDuplicated(x$participant_key), !anyDuplicated(x$gsm), all(x$deposited_library_sum > 0),
          all(complete.cases(x)), all(table(x$group, x$site) > 0L))
x$group <- factor(x$group, levels = c("control", "case"))
frac <- colMeans(x[c("wipi1", "wipi2")] / x$deposited_library_sum >= 1e-6)
stopifnot(all(frac >= 0.5))

fit_one <- function(data, variant, offset, formula) {
  design <- model.matrix(formula, data)
  y_a <- log2(data$wipi1 + offset)
  y_b <- log2(data$wipi2 + offset)
  stat <- fit_delta_hc3(y_a - y_b, design)
  # CPM offsets cancel from the within-sample difference once logs are taken;
  # individual component slopes instead include the deposited library divisor.
  components <- lm.fit(design, cbind(y_a, y_b) - log2(data$deposited_library_sum))$coefficients["groupcase", ]
  stopifnot(abs(stat["estimate"] - (components[1] - components[2])) < 1e-8)
  rows <- cbind(data.frame(variant, gsm = data$gsm, offset), as.data.frame(design))
  result <- data.frame(discovery_series = "GSE16879", gene_a = "WIPI1", gene_b = "WIPI2",
    predicted_direction = "positive", candidate_replication_series = "GSE193677",
    replication_status = "fallback_rna_seq", variant, n_case = sum(data$group == "case"),
    n_control = sum(data$group == "control"), present_a = unname(frac[1]), present_b = unname(frac[2]),
    effect_a = unname(components[1]), effect_b = unname(components[2]), as.list(stat),
    directional_p = unname(pt(stat["estimate"] / stat["se"], df = stat["df"], lower.tail = FALSE)),
    analysis_status = "external_cohort_estimate")
  list(rows = rows, result = result)
}
formula <- ~ group + age + sex + site
runs <- list(fit_one(x, "main", 0.5, formula), fit_one(x, "offset_0.1", 0.1, formula),
             fit_one(x, "offset_1.0", 1, formula),
             fit_one(subset(x, site == "rightcolon"), "right_colon_only", 0.5, ~ group + age + sex))
results <- do.call(rbind, lapply(runs, `[[`, "result"))
rows <- do.call(rbind, lapply(runs, function(run) {
  cols <- run$rows
  if (!"siterightcolon" %in% names(cols)) cols$siterightcolon <- NA_real_
  cols
}))
write_tab(results, "GSE193677_external_effects.tsv")
write_tab(rows, "GSE193677_fit_rows.tsv")
print(results[c("variant", "n_case", "n_control", "present_a", "present_b", "estimate", "lower", "upper", "directional_p")], row.names = FALSE)
