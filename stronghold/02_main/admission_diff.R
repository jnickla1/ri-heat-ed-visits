# admission_diff.R -- p99 minus 18 C difference in standardized admission probability, with
# delta-method 95% CI (the "+4.5 percentage points (1.8 to 7.2)" numbers in the paper).
# Run right after figure3_conditional_admission_continuous_sparse_ci.R in the same session.
stopifnot(exists("conditional_models"), exists("constant_basis"), exists("percentile_temperatures"))
library(data.table)
adm_diff <- rbindlist(lapply(c("all_cause", "renal", "fluid"), function(o) {
  r <- conditional_models[[o]]; m <- r$model; b <- r$basis
  X <- model.matrix(m); beta <- coef(m); V <- vcov(m); w <- m$prior.weights; W <- sum(w)
  bc <- grep("^basis", colnames(X)); oc <- setdiff(seq_len(ncol(X)), bc)
  eta0 <- as.numeric(X[, oc, drop = FALSE] %*% beta[oc]); if (!is.null(m$offset)) eta0 <- eta0 + m$offset
  pg <- function(t) {
    bn <- as.numeric(constant_basis(b, t)); p <- plogis(eta0 + sum(bn * beta[bc])); dp <- p * (1 - p)
    g <- numeric(length(beta)); g[oc] <- colSums(X[, oc, drop = FALSE] * (w * dp)) / W; g[bc] <- bn * sum(w * dp) / W
    list(p = sum(w * p) / W, g = g)
  }
  a <- pg(18); z <- pg(percentile_temperatures[4]); d <- z$p - a$p; gd <- z$g - a$g
  se <- sqrt(drop(t(gd) %*% V %*% gd))
  data.table(outcome = o, p_18C = 100 * a$p, p_p99 = 100 * z$p, diff_pp = 100 * d,
             lo_pp = 100 * (d - 1.96 * se), hi_pp = 100 * (d + 1.96 * se))
}))
print(adm_diff, digits = 3)
