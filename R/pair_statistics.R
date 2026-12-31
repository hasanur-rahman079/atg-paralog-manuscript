# HC3 covariance for independent analysis units; t approximation with residual df.
fit_delta_hc3 <- function(y, design, term = "groupcase") {
  stopifnot(is.numeric(y), all(is.finite(y)), length(y) == nrow(design), term %in% colnames(design))
  fit <- lm.fit(design, y)
  if (fit$rank != ncol(design) || fit$df.residual < 1L) stop("Unestimable design")
  q <- qr.Q(fit$qr)
  leverage <- rowSums(q^2)
  if (any(leverage >= 1 - sqrt(.Machine$double.eps))) stop("HC3 undefined for unit leverage")
  # The selected row of (X'X)^-1 X' weights the HC3 residuals.
  weights <- qr.coef(fit$qr, diag(nrow(design)))[term, ]
  se <- sqrt(sum((weights * fit$residuals / (1 - leverage))^2))
  estimate <- unname(fit$coefficients[term])
  if (!is.finite(se) || se <= 0) stop("Invalid HC3 SE")
  critical <- qt(0.975, df = fit$df.residual)
  c(estimate = estimate, se = se, lower = estimate - critical * se,
    upper = estimate + critical * se, p = 2 * pt(-abs(estimate / se), df = fit$df.residual),
    df = fit$df.residual)
}
