# Synthetic regression tests. No biological inference.
source("R/pair_statistics.R")
g <- factor(rep(c("control", "case"), each = 4L), levels = c("control", "case"))
a <- c(1, 2, 4, 5, 5, 8, 8, 9)
b <- c(3, 3, 4, 8, 1, 7, 9, 6)
design <- model.matrix(~ g)
y <- a - b
out <- fit_delta_hc3(y, design, "gcase")
# For a two-group design, HC3 variance is the sum of s_g^2/(n_g-1).
expected_se <- sqrt(sum(vapply(split(y, g), function(z) var(z)/(length(z)-1), numeric(1))))
stopifnot(isTRUE(all.equal(unname(out["estimate"]), mean(y[g == "case"]) - mean(y[g == "control"]))),
          isTRUE(all.equal(unname(out["se"]), expected_se)),
          isTRUE(all.equal(unname(out["estimate"]), -unname(fit_delta_hc3(-y, design, "gcase")["estimate"]))),
          out["lower"] < out["estimate"], out["upper"] > out["estimate"], out["df"] == 6L)
cat("Synthetic HC3, orientation, CI and df checks passed\n")
