## =====================================================================
## attrib_backward_range.R
## ---------------------------------------------------------------------
## Backward-perspective attribution BY EXPOSURE RANGE (Gasparrini & Leone
## 2014, BMC Med Res Methodol 14:55, `range` argument of attrdl; used for
## moderate vs extreme temperature in Gasparrini et al. 2015, Lancet 386:369).
##
## For each ZCTA-day, take the lag 0-10 temperature history and set every
## temperature OUTSIDE [lo, hi) to the reference (CEN = 18 C). Then
##     AN = sum_t y_t * (1 - exp(-eta_t))
## is the burden caused by exposure inside [lo, hi), whatever the temperature
## was on the visit day. No change to the model, lags, reference or draws.
##
## RUN ON STRONGHOLD, in the same R session, AFTER Part A of
## manuscript_numbers(2).R (at least section A3). Needs these objects:
##   M1, DW, LAGCOLS, YCOL, N_SIM, N_YEARS, OUTCOMES, CEN, SEED, OUT_DIR,
##   build_W, cb_coef, q025, q975, share_ge   (all created by that script)
## and uses ATT (from A3) for the forward numbers; if ATT is missing it
## calls attrib() to rebuild it.
##
## Writes to OUT_DIR:
##   attrib_backward_range_shares.csv               threshold table (below)
##   fig2_attributable_backward_range_by_1C.csv     bins [k, k+1), k = 18..32
##   fig2_attributable_backward_range_binsum_check.csv   sum of bins / total
##   fig2_attributable_backward_range_thresholds.csv     median and 85% temp
## Small cells: a row is flagged flag_lt11 = TRUE when fewer than 11 observed
## visits sit behind it (visits on ZCTA-days whose 0-10 day history contains
## at least one temperature in the range). The observed count is only
## printed, never written to the CSVs. Counts in the CSVs are model-derived
## per-season sums, not patient counts.
## =====================================================================

## ----------------------------- CONFIG --------------------------------
BR_THR <- c(heat_median = 26.3, p95 = 25.6, advisory = 26.7,
            ridoh_extreme = 27.3, p99 = 27.5, warning = 28.3)   # deg C
BR_BINS    <- 18:30           # exposure bins [k, k+1) for k = 18..29; the last one is open-ended [30, Inf)
BR_HI      <- c(19:30, Inf)   # upper edges; 30+ pooled so no bin rests on < 11 visits
BR_WIDTH   <- c(rep(1, length(BR_BINS) - 1L), 3)   # nominal width of 30+ (max exposure ~32), only used to interpolate median/85%
BR_CHUNK   <- 50L             # coefficient draws per matrix product (memory)
BR_MIN_CELL <- 11L            # RIDOH rule: < 11 -> flag
## ---------------------------------------------------------------------

need <- c("M1", "DW", "LAGCOLS", "YCOL", "N_SIM", "N_YEARS", "OUTCOMES", "CEN",
          "SEED", "OUT_DIR", "build_W", "cb_coef", "q025", "q975", "share_ge")
miss <- need[!vapply(need, exists, logical(1))]
if (length(miss))
  stop("Run Part A of manuscript_numbers(2).R first in this session. Missing: ",
       paste(miss, collapse = ", "))

if (!exists("ATT") || length(ATT) < length(OUTCOMES)) {
  cat("ATT not found: rebuilding the forward numbers with attrib() (a few minutes)\n")
  ATT <- list()
  for (nm in names(OUTCOMES)) ATT[[nm]] <- attrib(M1[[nm]], DW, YCOL[[nm]])
}

## burden for one exposure range [lo, hi); returns point estimate, draws and
## the number of observed visits behind it
br_range <- function(Xp, yp, basis, Wcen, lo, hi, theta_hat, TH) {
  inr  <- Xp >= lo & Xp < hi
  rows <- which(rowSums(inr) > 0)
  if (!length(rows)) return(list(est = 0, sims = rep(0, nrow(TH)), n_obs = 0))
  Xr <- Xp[rows, , drop = FALSE]
  Xr[!inr[rows, , drop = FALSE]] <- CEN          # outside the range -> reference
  Dr <- sweep(build_W(Xr, basis), 2, as.numeric(Wcen))
  yr <- yp[rows]
  est <- sum(yr * (1 - exp(-as.numeric(Dr %*% theta_hat))))
  sims <- numeric(nrow(TH))
  for (i in seq(1L, nrow(TH), by = BR_CHUNK)) {
    j <- i:min(i + BR_CHUNK - 1L, nrow(TH))
    E <- Dr %*% t(TH[j, , drop = FALSE])
    sims[j] <- colSums(yr * (1 - exp(-E)))
  }
  list(est = est, sims = sims, n_obs = sum(yr))
}

## temperature at which the cumulative (non-negative) burden reaches fraction q,
## interpolating linearly inside the bin
br_cum_temp <- function(an, lower, q, width = BR_WIDTH) {
  an <- pmax(an, 0); tot <- sum(an)
  if (!is.finite(tot) || tot <= 0) return(NA_real_)
  cs <- cumsum(an) / tot
  i  <- which(cs >= q - 1e-12)[1]
  before <- if (i == 1L) 0 else cs[i - 1L]
  lower[i] + width[i] * (q - before) / (an[i] / tot)
}

BR_SHARES <- list(); BR_BINS_OUT <- list(); BR_CHECK <- list(); BR_THRESH <- list()
sci <- function(x) sprintf("%.1f", x)

for (nm in names(OUTCOMES)) {
  cat("\n---- backward range:", OUTCOMES[[nm]], "----\n")
  fit   <- M1[[nm]]
  basis <- fit$basis
  cc    <- cb_coef(fit)
  X <- as.matrix(DW[, ..LAGCOLS]); y <- as.numeric(DW[[YCOL[[nm]]]])
  ok  <- complete.cases(X) & is.finite(y)
  pos <- which(ok & y > 0)
  Xp <- X[pos, , drop = FALSE]; yp <- y[pos]
  ## the rebuilt cross-basis must equal the model's own rows (same check as attrib)
  Bm <- unclass(basis)[pos, , drop = FALSE]
  err <- max(abs(build_W(Xp, basis) - Bm)) / max(abs(Bm)); rm(Bm)
  if (!is.finite(err) || err > 1e-6) stop("rebuilt cross-basis differs from the model's: ", err)
  Wcen <- build_W(matrix(CEN, 1, length(LAGCOLS)), basis)
  set.seed(SEED)                                   # same draws as attrib()
  TH <- MASS::mvrnorm(N_SIM, cc$b, cc$V)

  tot <- br_range(Xp, yp, basis, Wcen, CEN, Inf, cc$b, TH)
  if (abs(tot$est - ATT[[nm]]$back) > 1e-6 * max(1, abs(ATT[[nm]]$back)) ||
      max(abs(tot$sims - ATT[[nm]]$back_sim)) > 1e-6 * max(1, abs(ATT[[nm]]$back)))
    stop("unrestricted total does not reproduce attrib() (A3.1) for ", nm,
         ": ", tot$est, " vs ", ATT[[nm]]$back)
  cat(sprintf("  unrestricted total = %.1f per season (matches A3.1)\n", tot$est / N_YEARS))

  ## ---- threshold shares: exposure >= thr --------------------------------
  a <- ATT[[nm]]
  rows <- lapply(names(BR_THR), function(tn) {
    thr <- BR_THR[[tn]]
    r <- br_range(Xp, yp, basis, Wcen, thr, Inf, cc$b, TH)
    sh_hat <- 100 * r$est / tot$est
    sh_sim <- 100 * r$sims / tot$sims               # same draws, numerator and denominator
    fw_hat <- 100 * share_ge(a$fbins, a$bin_lower, thr)
    fw_sim <- 100 * apply(a$fbins_sim, 1, share_ge, lower = a$bin_lower, thr = thr)
    data.table(outcome = nm, threshold_name = tn, threshold_C = thr,
               forward_pct = fw_hat, forward_lo = q025(fw_sim), forward_hi = q975(fw_sim),
               backward_range_pct = sh_hat, backward_range_lo = q025(sh_sim),
               backward_range_hi = q975(sh_sim),
               flag_lt11 = r$n_obs < BR_MIN_CELL, n_obs_console = r$n_obs)
  })
  sh <- rbindlist(rows)
  BR_SHARES[[nm]] <- sh
  cat("  threshold table (% of attributable presentations; 95% CI)\n")
  for (i in seq_len(nrow(sh)))
    cat(sprintf("    %-14s %5.1f C   forward %5.1f (%5.1f to %5.1f)   backward-range %5.1f (%5.1f to %5.1f)%s\n",
                sh$threshold_name[i], sh$threshold_C[i],
                sh$forward_pct[i], sh$forward_lo[i], sh$forward_hi[i],
                sh$backward_range_pct[i], sh$backward_range_lo[i], sh$backward_range_hi[i],
                if (sh$flag_lt11[i]) "   [<11 observed visits]" else ""))

  ## ---- 1 C exposure bins [k, k+1) ---------------------------------------
  est <- numeric(length(BR_BINS)); sims <- matrix(0, length(BR_BINS), N_SIM); nobs <- numeric(length(BR_BINS))
  for (b in seq_along(BR_BINS)) {
    r <- br_range(Xp, yp, basis, Wcen, BR_BINS[b], BR_HI[b], cc$b, TH)
    est[b] <- r$est; sims[b, ] <- r$sims; nobs[b] <- r$n_obs
  }
  bins <- data.table(outcome = nm, T_from = BR_BINS, T_to = BR_HI,   # T_to = Inf (blank in R's CSV as Inf) for the 30+ bin
                     AN_per_season = est / N_YEARS,
                     lo = apply(sims, 1, q025) / N_YEARS, hi = apply(sims, 1, q975) / N_YEARS,
                     flag_lt11 = nobs < BR_MIN_CELL)
  BR_BINS_OUT[[nm]] <- bins
  if (any(bins$flag_lt11))
    cat("  bins with < 11 observed visits (flagged, not suppressed):",
        paste(bins$T_from[bins$flag_lt11], collapse = ", "), "\n")
  ## sum of bins vs the unrestricted total (not equal: the curve is nonlinear)
  ratio_sim <- colSums(sims) / tot$sims
  BR_CHECK[[nm]] <- data.table(outcome = nm, sum_bins_per_season = sum(est) / N_YEARS,
                               total_per_season = tot$est / N_YEARS,
                               ratio = sum(est) / tot$est,
                               ratio_lo = q025(ratio_sim), ratio_hi = q975(ratio_sim))
  cat(sprintf("  sum of 1 C bins = %.1f vs total %.1f per season: ratio %.3f (%.3f to %.3f)\n",
              sum(est) / N_YEARS, tot$est / N_YEARS, sum(est) / tot$est,
              q025(ratio_sim), q975(ratio_sim)))

  ## ---- median and 85th-percentile temperature of the backward-range burden --
  th <- rbindlist(lapply(c(median = 0.50, p85 = 0.85), function(q) {
    d <- apply(sims, 2, br_cum_temp, lower = BR_BINS, q = q)
    data.table(outcome = nm, fraction = q, temperature_C = br_cum_temp(est, BR_BINS, q),
               lo = q025(d), hi = q975(d))
  }))
  BR_THRESH[[nm]] <- th
  cat(sprintf("  backward-range median %.1f C (%.1f to %.1f); 85%% of burden by %.1f C (%.1f to %.1f)\n",
              th$temperature_C[1], th$lo[1], th$hi[1], th$temperature_C[2], th$lo[2], th$hi[2]))
}

shares_all <- rbindlist(BR_SHARES)
fwrite(shares_all[, !"n_obs_console"], file.path(OUT_DIR, "attrib_backward_range_shares.csv"))
fwrite(rbindlist(BR_BINS_OUT), file.path(OUT_DIR, "fig2_attributable_backward_range_by_1C.csv"))
fwrite(rbindlist(BR_CHECK), file.path(OUT_DIR, "fig2_attributable_backward_range_binsum_check.csv"))
fwrite(rbindlist(BR_THRESH), file.path(OUT_DIR, "fig2_attributable_backward_range_thresholds.csv"))

## 3-column summary per outcome: threshold, forward %, backward-range %
cat("\n================ SUMMARY (threshold | forward % | backward-range %) ================\n")
for (nm in names(OUTCOMES)) {
  s <- BR_SHARES[[nm]]
  cat("\n", OUTCOMES[[nm]], "\n", sep = "")
  cat(sprintf("  %-14s %-8s %-24s %-24s\n", "threshold", "C", "forward % (95% CI)", "backward-range % (95% CI)"))
  for (i in seq_len(nrow(s)))
    cat(sprintf("  %-14s %-8.1f %-24s %-24s\n", s$threshold_name[i], s$threshold_C[i],
                sprintf("%.1f (%.1f-%.1f)", s$forward_pct[i], s$forward_lo[i], s$forward_hi[i]),
                sprintf("%.1f (%.1f-%.1f)", s$backward_range_pct[i], s$backward_range_lo[i], s$backward_range_hi[i])))
}
cat("\nWrote 4 CSVs to ", OUT_DIR, "\n", sep = "")
