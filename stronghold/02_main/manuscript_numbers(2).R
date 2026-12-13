## Zenodo release: ROOT is the folder holding RIDOH_data/, RIDOH_scripts_current/, RIDOH_scripts_sensitivity/, SB-DLNM/ and AnnalsED_figures/ (see README).
ROOT <- path.expand(Sys.getenv("RI_HEAT_ROOT", "~/Desktop"))
## =====================================================================
## manuscript_numbers.R
## ---------------------------------------------------------------------
## Collates the numbers still missing from the Annals EM heat-ED draft,
## plus extra numbers behind the outline's main points. Every number is
## printed as it is computed and saved under a key that matches the
## placeholders in the outline doc ([A3.6], [B1.3], ...).
##
## PART A  (Stronghold)
##   Run at the END of ridoh_dlnm_shared_core1combined.R, in the same
##   session: it needs combined_models_one_knot, combined_models_two_knots,
##   df_warm_season, fit_ridoh_dlnm and holiday_part.
##   A1-A4 only READ the fitted models; nothing about the primary models
##   changes. A5b and A6 fit NEW models (a conditional admission model and
##   disposition-specific DLNMs). They are switched on below and labelled
##   as new models in the output.
##   Runtime: A1-A4 a few minutes; A5b about 5-10 min; A6 about 6 DLNM fits.
##
## PART B  (local Mac)
##   Run after hawkins_components_fluids_v6.R. Reads the *_trend1 CSVs.
##   B3 also needs objects from that script's session (see CONFIG).
##
## Each section runs inside run_section(): if one fails it prints why and
## the script moves on. Output files go to OUT_DIR:
##   manuscript_numbers_partA.csv / _partB.csv   every number, with CIs
##   fig2_attributable_by_1C.csv                  Figure 2 check (A3)
##   fig3_admission_curve.csv                     Figure 3 check (A5b)
##   fig3_observed_admission_by_1C.csv            raw data points for Figure 3
## Filled-in draft sentences are printed at the end of each part.
## Everything exported is aggregated; check the RIDOH small-cell rule for
## the overlap counts (A4) before taking them out of Stronghold.
## =====================================================================

## ----------------------------- CONFIG --------------------------------
PART <- if (exists("combined_models_one_knot") && exists("df_warm_season")) "A" else "B"
## PART <- "A"                       # uncomment to force a part

OUT_DIR_A <- file.path(ROOT, "AnnalsED_figures")
OUT_DIR_B <- path.expand(Sys.getenv("RI_HEAT_PROJECT", "."))
B_ROOT    <- path.expand(Sys.getenv("RI_HEAT_PROJECT", "."))     # folder with the *_trend1 CSVs

OUTCOMES <- c(all_cause = "All-cause", intmed = "Renal",
              fluid = "Fluid/electrolyte", heat = "Explicit heat illness")
CEN      <- 18        # reference temperature (deg C), as in the models
LAG_MAX  <- 10
N_SIM    <- 1000      # coefficient draws for attribution CIs
N_SIM_ADM <- 200      # draws for the admission-model CIs
SEED     <- 20261014
HEAT_MEDIAN_DRAFT <- 24.8   # value quoted in the current draft, for comparison
ALT_CEN  <- 20        # A3.8: sensitivity of attributable totals to the reference

## A4: record-level tables (one row per ED encounter, already restricted to
## the analysis cohort: adults, May-Sep 2005-2019, resolvable ZIP) and the
## 0/1 or logical flag column for each category. Leave the list empty and the
## script prints candidate objects and column names, then skips A4.
OVERLAP_TABLES <- list()      # e.g. list(release = ed_late, inpatient = ip_late)
OVERLAP_FLAGS  <- c(intmed = "flag_intmed", fluid = "flag_fluid", heat = "flag_heat")

## A5/A6: ZCTA-day counts of ED-origin ADMISSIONS per category. NULL = build them
## in section A0 from ed_admit_component (made by ridoh_dlnm_shared_core1inpt.R).
## NOTE: n_intmed_admit is NOT an admission count. It is renal defined from the
## admitting-diagnosis field, a different case definition. Never use it here.
ADMIT_COLS <- NULL

## A5a: your own fitted admission models (the ones behind Figure 3), if they
## are in the workspace: object names, plus a regex that picks out their
## temperature terms. NULL = skip A5a and rely on the A5b model.
ADMIT_MODEL_OBJS <- NULL      # e.g. c(all_cause = "adm_all", intmed = "adm_renal", fluid = "adm_fluid")
ADMIT_TERM_REGEX <- "b0|temp|tmean|basis|cb"
RUN_A5_FALLBACK  <- TRUE      # NEW quasi-binomial admission model
RUN_A6           <- TRUE      # NEW admitted vs treat-and-release DLNMs

## B3: objects in the hawkins_components_fluids_v6.R session
DAILY_T_OBJ <- "tday"     # data.table with scenario, model, (member), Year, T = statewide daily mean
RR_FUN_OBJ  <- "rr_fit"   # function(T): cumulative RR vs 18 C, including the >32.1 C extension
T_EXTRAP    <- 32.1
## ---------------------------------------------------------------------

suppressPackageStartupMessages({
  library(data.table)
  library(splines)
  if (PART == "A") library(dlnm)
})

## ---------------------------- helpers --------------------------------
NUMS <- list()

fmt <- function(x, digits = 3) {
  if (length(x) == 0 || is.na(x) || !is.finite(x)) return("NA")
  if (x != 0 && abs(x) < 1e-3) return(format(signif(x, digits), scientific = TRUE))
  formatC(x, digits = digits, format = "fg", big.mark = ",")
}
fmt_p <- function(p) {
  if (length(p) == 0 || is.na(p) || !is.finite(p)) return("=NA")
  if (p < 0.001) return("<.001")
  paste0("=", sub("^0", "", formatC(p, format = "f", digits = if (p < 0.01) 3 else 2)))
}
fmt_pct <- function(x, digits = 1) {
  if (length(x) == 0 || is.na(x) || !is.finite(x)) return("NA")
  formatC(x, format = "f", digits = digits)
}

add_num <- function(key, label, value, lo = NA_real_, hi = NA_real_, note = "",
                    digits = 3, int = FALSE) {
  value <- as.numeric(value)[1]; lo <- as.numeric(lo)[1]; hi <- as.numeric(hi)[1]
  NUMS[[length(NUMS) + 1L]] <<- data.table(id = key, label = label, value = value,   # not "key=": data.table() reserves it
                                           lo = lo, hi = hi, note = note)
  f <- if (int) function(v, d) { if (is.finite(v)) as.character(round(v)) else "NA" } else fmt
  ci <- if (is.finite(lo) && is.finite(hi)) paste0(" (", f(lo, digits), " to ", f(hi, digits), ")") else ""
  cat(sprintf("  [%s] %s: %s%s%s\n", key, label, f(value, digits), ci,
              if (nzchar(note)) paste0("   <- ", note) else ""))
  invisible(value)
}
nums_dt <- function() if (length(NUMS)) rbindlist(NUMS) else data.table()
getv <- function(k, col = "value") {
  d <- nums_dt()
  if (!nrow(d) || !(k %in% d$id)) return(NA_real_)
  d[[col]][match(k, d$id)]
}

run_section <- function(name, expr) {
  cat("\n========== ", name, " ==========\n", sep = "")
  t0 <- proc.time()[["elapsed"]]
  ok <- tryCatch({ expr; TRUE },
                 error = function(e) { message("  !! ", name, " stopped: ", conditionMessage(e)); FALSE })
  cat(sprintf("  -- %s (%.0f s)\n", if (ok) "done" else "SKIPPED/FAILED",
              proc.time()[["elapsed"]] - t0))
  invisible(ok)
}

wald_test <- function(b, V) {
  keep <- is.finite(b)
  b <- b[keep]; V <- V[keep, keep, drop = FALSE]
  W <- as.numeric(crossprod(b, solve(V, b)))
  list(W = W, df = length(b), p = pchisq(W, length(b), lower.tail = FALSE))
}

say <- function(fmt_string, ...) {
  s <- tryCatch(sprintf(fmt_string, ...), error = function(e) paste("(sentence failed:", conditionMessage(e), ")"))
  cat(strwrap(s, width = 92, prefix = "  "), "", sep = "\n")
}


## =====================================================================
## PART A  (Stronghold)
## =====================================================================
if (PART == "A") {

  OUT_DIR <- OUT_DIR_A
  dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

  M1 <- combined_models_one_knot
  M2 <- if (exists("combined_models_two_knots")) combined_models_two_knots else NULL
  DW <- copy(as.data.table(df_warm_season))   # same rows, same order; new columns stay off the original
  LAGCOLS <- paste0("b", 0:LAG_MAX)
  YCOL    <- setNames(paste0("n_", names(OUTCOMES)), names(OUTCOMES))
  stopifnot(all(names(OUTCOMES) %in% names(M1)),
            all(LAGCOLS %in% names(DW)),
            all(YCOL %in% names(DW)),
            all(c("ZCTAA", "Year", "Date") %in% names(DW)),
            nrow(M1$all_cause$basis) == nrow(DW))
  N_YEARS <- uniqueN(DW$Year)
  USE     <- complete.cases(as.matrix(DW[, ..LAGCOLS]))
  T_PCT   <- setNames(quantile(DW$b0[USE], c(.85, .95, .99), names = FALSE),
                      c("p85", "p95", "p99"))
  cat(sprintf("Percentiles of ZCTA-day temperature (model rows): p85 %.2f, p95 %.2f, p99 %.2f C\n",
              T_PCT[1], T_PCT[2], T_PCT[3]))
  cat("Table 1 uses 23.8 / 25.6 / 27.5 C. If these differ, see the weighted version printed in A2.\n")

  ## ---- small model helpers ----------------------------------------------
  cb_coef <- function(fit) {
    m <- fit$model
    i <- grep("^basis", names(coef(m)))
    if (length(i) != ncol(fit$basis)) stop("cross-basis coefficients not found in the model")
    list(b = coef(m)[i], V = vcov(m)[i, i, drop = FALSE])
  }
  rr_at <- function(red, x) {
    c(rr = exp(approx(red$predvar, log(red$RRfit),  xout = x)$y),
      lo = exp(approx(red$predvar, log(red$RRlow),  xout = x)$y),
      hi = exp(approx(red$predvar, log(red$RRhigh), xout = x)$y))
  }
  qaic <- function(m, phi) {
    y <- m$y; mu <- m$fitted.values
    ll <- sum(ifelse(y > 0, y * log(mu), 0) - mu - lgamma(y + 1))   # works for fractional counts
    -2 * ll / phi + 2 * sum(!is.na(coef(m)))
  }

  ## ---- basis reconstruction (for attribution) ---------------------------
  BASIS_ARGS <- c("fun", "degree", "knots", "Boundary.knots", "intercept")
  argvar_of <- function(basis) { a <- attr(basis, "argvar"); a[intersect(names(a), BASIS_ARGS)] }
  arglag_of <- function(basis) { a <- attr(basis, "arglag"); a[intersect(names(a), BASIS_ARGS)] }
  vbasis <- function(x, basis) {
    B <- do.call(onebasis, c(list(x = x), argvar_of(basis)))
    matrix(as.vector(B), nrow = length(x))
  }
  lbasis <- function(basis) {
    lg <- attr(basis, "lag")
    L  <- do.call(onebasis, c(list(x = seq(lg[1], lg[2])), arglag_of(basis)))
    matrix(as.vector(L), nrow = diff(lg) + 1)
  }
  ## cross-basis rows for an exposure-history matrix (column j = lag j-1);
  ## column order v1.l1, v1.l2, ..., as in dlnm::crossbasis
  build_W <- function(Xm, basis) {
    Lb <- lbasis(basis); nl <- ncol(Lb)
    stopifnot(ncol(Xm) == nrow(Lb))
    W <- NULL
    for (j in seq_len(ncol(Xm))) {
      Bv <- vbasis(Xm[, j], basis)
      Wj <- Bv[, rep(seq_len(ncol(Bv)), each = nl), drop = FALSE] *
            rep(rep(Lb[j, ], times = ncol(Bv)), each = nrow(Xm))
      W <- if (is.null(W)) Wj else W + Wj
    }
    W
  }
  ## forward 11-day mean count (days t..t+10) within the same ZCTA-season
  fwd_mean_vec <- function(data, ycol, L = LAG_MAX) {
    tmp <- data.table(i = seq_len(nrow(data)), z = data$ZCTAA, yr = data$Year,
                      d = as.Date(data$Date), y = as.numeric(data[[ycol]]))
    setorder(tmp, z, yr, d)
    gap <- tmp[, max(c(1, as.numeric(diff(d)))), by = .(z, yr)][, max(V1)]
    if (gap > 1) warning("days are not contiguous within ZCTA-season; forward means skip the gaps")
    tmp[, Fwd := {
      s   <- shift(y, n = 0:L, type = "lead")
      num <- Reduce(`+`, lapply(s, function(v) fifelse(is.na(v), 0, v)))
      den <- Reduce(`+`, lapply(s, function(v) as.numeric(!is.na(v))))
      num / den
    }, by = .(z, yr)]
    setorder(tmp, i)
    tmp$Fwd
  }

  ## Heat-attributable presentations (Gasparrini & Leone 2014), heat side only.
  ##  backward: AN_t = y_t * (1 - exp(-eta_t)), eta_t from the day's own 0-10 day
  ##            history with lagged temperatures below cen set to cen
  ##  forward : AN_t = mean(y_t..y_t+10) * (1 - 1/RR_overall(x_t)), x_t > cen,
  ##            used to place the burden on the same-day temperature scale
  ## CIs: draws of the cross-basis coefficients; forward uses the same draws,
  ## reduced to the overall cumulative curve.
  attrib <- function(fit, data, ycol, cen = CEN, nsim = N_SIM, seed = SEED) {
    basis <- fit$basis
    cc <- cb_coef(fit)
    if (!is.null(colnames(basis)) && !identical(sub("^basis", "", names(cc$b)), colnames(basis)))
      stop("coefficient names do not match the cross-basis columns")
    X  <- as.matrix(data[, ..LAGCOLS])
    y  <- as.numeric(data[[ycol]])
    ok <- complete.cases(X) & is.finite(y)
    ## 1. the rebuilt basis must equal the model's own rows: proves the data
    ##    rows, column order and basis attributes all line up
    Bm  <- unclass(basis)[ok, , drop = FALSE]
    err <- max(abs(build_W(X[ok, , drop = FALSE], basis) - Bm)) / max(abs(Bm))
    if (!is.finite(err) || err > 1e-6)
      stop(sprintf("rebuilt cross-basis differs from the model's (relative error %.2g): data rows or basis attributes have changed since the fit", err))
    rm(Bm)
    ## 2. backward
    Wcen <- build_W(matrix(cen, 1, length(LAGCOLS)), basis)
    pos  <- which(ok & y > 0)
    Dh   <- sweep(build_W(pmax(X[pos, , drop = FALSE], cen), basis), 2, as.numeric(Wcen))
    yb   <- y[pos]
    ## 3. forward
    bcen <- as.numeric(vbasis(cen, basis))
    nv   <- length(bcen)
    Lb   <- lbasis(basis)
    Mred <- kronecker(diag(nv), matrix(colSums(Lb), ncol = 1))   # cross-basis -> overall curve
    red  <- fit$reduced
    rc   <- as.numeric(crossprod(Mred, cc$b))
    if (max(abs(rc - red$coefficients)) > 1e-6 * max(1, abs(rc)))
      warning("reduced coefficients differ from crossreduce(); check the lag range used in crossreduce")
    if (is.null(red$cen) || abs(red$cen - cen) < 1e-9) {
      chk <- max(abs(as.numeric(sweep(vbasis(red$predvar, basis), 2, bcen) %*% rc) - log(red$RRfit)))
      if (chk > 1e-6) warning(sprintf("forward curve differs from crossreduce RRfit by %.2g (log scale)", chk))
    }
    Fm   <- fwd_mean_vec(data, ycol)
    x0   <- data$b0
    fpos <- which(ok & is.finite(Fm) & Fm > 0 & x0 > cen)
    Bf   <- sweep(vbasis(x0[fpos], basis), 2, bcen)
    Ff   <- Fm[fpos]
    ## 0.1 C bins (0-40 C) for medians, thresholds and the Figure 2 histogram
    NB   <- 401L
    k    <- pmin(pmax(floor(x0[fpos] * 10 + 1e-9), 0), NB - 1) + 1
    ord  <- order(k)
    ends <- cumsum(tabulate(k, nbins = NB)); prev <- c(0L, ends[-NB])
    bin_sum <- function(w) { cs <- c(0, cumsum(w[ord])); cs[ends + 1] - cs[prev + 1] }
    one_draw <- function(theta) {
      list(back  = sum(yb * (1 - exp(-as.numeric(Dh %*% theta)))),
           fbins = bin_sum(Ff * (1 - exp(-as.numeric(Bf %*% crossprod(Mred, theta))))))
    }
    est <- one_draw(cc$b)
    set.seed(seed)
    TH   <- MASS::mvrnorm(nsim, cc$b, cc$V)
    sims <- lapply(seq_len(nsim), function(s) one_draw(TH[s, ]))
    list(n_obs = sum(y[ok]), cen = cen,
         back = est$back, back_sim = vapply(sims, function(z) z$back, numeric(1)),
         fbins = est$fbins, fbins_sim = do.call(rbind, lapply(sims, function(z) z$fbins)),
         bin_lower = (seq_len(NB) - 1) / 10)
  }
  wq_bins  <- function(b, lower, q) { cw <- cumsum(b) / sum(b); lower[which(cw >= q)[1]] + 0.05 }
  share_ge <- function(b, lower, thr) sum(b[lower + 0.05 >= thr - 1e-9]) / sum(b)
  q025 <- function(x) quantile(x, 0.025, names = FALSE, na.rm = TRUE)
  q975 <- function(x) quantile(x, 0.975, names = FALSE, na.rm = TRUE)


  ## --------------------------------------------------------------------
  run_section("A1  Overall association, RRs at percentiles, QAIC, lag shape", {
    for (nm in names(OUTCOMES)) {
      for (spec in c("one", "two")) {
        mods <- if (spec == "one") M1 else M2
        if (is.null(mods)) next
        red <- mods[[nm]]$reduced
        w <- wald_test(red$coefficients, red$vcov)
        add_num(sprintf("A1.%d_%s", if (spec == "one") 1L else 2L, nm),
                sprintf("%s, %s-knot model: P, overall cumulative curve (Wald, %d df)", OUTCOMES[nm], spec, w$df),
                w$p, note = sprintf("chi2 = %.1f", w$W))
      }
      cc <- cb_coef(M1[[nm]])
      wf <- wald_test(cc$b, cc$V)
      add_num(paste0("A1.3_", nm),
              sprintf("%s: P, full cross-basis (Wald, %d df; tests any temperature-lag pattern)", OUTCOMES[nm], wf$df),
              wf$p, note = sprintf("chi2 = %.1f", wf$W))
      for (pp in names(T_PCT)) {
        r <- rr_at(M1[[nm]]$reduced, T_PCT[[pp]])
        add_num(sprintf("RR_%s_%s", pp, nm),
                sprintf("%s: RR at %s (%.1f C), one-knot", OUTCOMES[nm], pp, T_PCT[[pp]]),
                r[["rr"]], r[["lo"]], r[["hi"]])
      }
    }
    if (!is.null(M2)) for (nm in names(OUTCOMES)) {
      phi <- summary(M2[[nm]]$model)$dispersion        # common dispersion
      q1 <- qaic(M1[[nm]]$model, phi); q2 <- qaic(M2[[nm]]$model, phi)
      add_num(paste0("A1.4_", nm), sprintf("%s: QAIC two-knot minus one-knot (negative favours two knots)", OUTCOMES[nm]),
              q2 - q1, note = sprintf("one = %.1f, two = %.1f", q1, q2))
    }
    for (nm in names(OUTCOMES)) {
      cc <- cb_coef(M1[[nm]])
      basis <- M1[[nm]]$basis
      cp <- crosspred(basis, coef = cc$b, vcov = cc$V, model.link = "log",
                      cen = CEN, at = round(T_PCT[["p95"]], 1), bylag = 1)
      lf <- as.numeric(cp$matfit[1, ])
      add_num(paste0("A1.5_", nm), sprintf("%s: share of cumulative log-RR at p95 falling in lags 0-1", OUTCOMES[nm]),
              sum(lf[1:2]) / sum(lf), note = sprintf("lags 0-3: %.2f", sum(lf[1:4]) / sum(lf)))
    }
  })

  ## --------------------------------------------------------------------
  run_section("A2  Cohort counts and temperature distribution", {
    tot_all <- sum(DW[[YCOL[["all_cause"]]]], na.rm = TRUE)
    for (nm in names(OUTCOMES)) {
      n <- sum(DW[[YCOL[[nm]]]], na.rm = TRUE)
      add_num(paste0("A2.2_", nm), sprintf("%s: presentations in df_warm_season", OUTCOMES[nm]), n,
              note = sprintf("%.2f%% of all-cause; %.1f per season", 100 * n / tot_all, n / N_YEARS))
    }
    for (pp in names(T_PCT))
      add_num(paste0("A2.3_", pp), sprintf("Temperature %s, ZCTA-days (C)", pp), T_PCT[[pp]])
    add_num("A2.3_max", "Maximum ZCTA-day mean temperature (C)", max(DW$b0, na.rm = TRUE))
    if ("expected_ed" %in% names(DW)) {
      st <- DW[is.finite(b0) & is.finite(expected_ed), .(T = sum(b0 * expected_ed) / sum(expected_ed)), by = Date]
      for (pp in names(T_PCT))
        add_num(paste0("A2.3_days_", pp),
                sprintf("Statewide (visit-weighted) days per season at or above %s (%.1f C)", pp, T_PCT[[pp]]),
                sum(st$T >= T_PCT[[pp]]) / N_YEARS)
      dd <- DW[USE & is.finite(expected_ed), .(b0, expected_ed)][order(b0)]
      cw <- cumsum(dd$expected_ed) / sum(dd$expected_ed)
      wq <- dd$b0[findInterval(c(.85, .95, .99), cw) + 1]
      cat(sprintf("  visit-weighted p85/p95/p99: %.2f / %.2f / %.2f C (Table 1: 23.8 / 25.6 / 27.5)\n",
                  wq[1], wq[2], wq[3]))
    }
    cat("  [A2.1] unresolvable ZIPs: take from the cohort script (unknown-location tally), not df_warm_season.\n")
  })

  ## --------------------------------------------------------------------
  ATT <- list()
  THR_HEAT <- NA_real_
  run_section("A3  Heat-attributable presentations and where they fall on the temperature scale", {
    for (nm in names(OUTCOMES)) {
      cat("  attributing", nm, "...\n")
      ATT[[nm]] <- attrib(M1[[nm]], DW, YCOL[[nm]])
    }
    ny <- N_YEARS
    for (nm in names(ATT)) {
      a <- ATT[[nm]]
      add_num(paste0("A3.1_", nm), sprintf("%s: heat-attributable presentations per season (backward)", OUTCOMES[nm]),
              a$back / ny, q025(a$back_sim) / ny, q975(a$back_sim) / ny)
      fs <- rowSums(a$fbins_sim)
      add_num(paste0("A3.1f_", nm), sprintf("%s: same, forward perspective (should be close)", OUTCOMES[nm]),
              sum(a$fbins) / ny, q025(fs) / ny, q975(fs) / ny)
      add_num(paste0("A3.2_", nm), sprintf("%s: attributable fraction, %% of warm-season presentations", OUTCOMES[nm]),
              100 * a$back / a$n_obs, 100 * q025(a$back_sim) / a$n_obs, 100 * q975(a$back_sim) / a$n_obs)
    }
    coded_heat <- ATT$heat$n_obs / ny
    add_num("A3.0_coded_heat", "Coded explicit-heat presentations per season (observed)", coded_heat)
    a <- ATT$all_cause
    add_num("A3.3", "All-cause attributable presentations per coded heat presentation",
            a$back / ny / coded_heat, q025(a$back_sim) / ny / coded_heat, q975(a$back_sim) / ny / coded_heat,
            note = sprintf("per attributable explicit-heat presentation: %.1f", a$back / ATT$heat$back))
    set.seed(SEED); rf <- ATT$intmed$back_sim + sample(ATT$fluid$back_sim)   # 2026-12-13: shuffle so the two models' draws are independent
    add_num("A3.4", "Renal + fluid/electrolyte attributable presentations per coded heat presentation",
            (ATT$intmed$back + ATT$fluid$back) / ny / coded_heat, q025(rf) / ny / coded_heat, q975(rf) / ny / coded_heat)
    for (nm in names(ATT)) {
      a <- ATT[[nm]]
      ms <- apply(a$fbins_sim, 1, wq_bins, lower = a$bin_lower, q = 0.5)
      add_num(paste0("A3.5_", nm), sprintf("%s: median temperature of attributable presentations (C)", OUTCOMES[nm]),
              wq_bins(a$fbins, a$bin_lower, 0.5), q025(ms), q975(ms))
      s85 <- apply(a$fbins_sim, 1, wq_bins, lower = a$bin_lower, q = 0.85)
      add_num(paste0("A3.5b_", nm), sprintf("%s: temperature above which 15%% of attributable presentations occur (C)", OUTCOMES[nm]),
              wq_bins(a$fbins, a$bin_lower, 0.85), q025(s85), q975(s85))
    }
    THR_HEAT <- wq_bins(ATT$heat$fbins, ATT$heat$bin_lower, 0.5)
    thr <- c(heat_median = THR_HEAT, draft_24.8 = HEAT_MEDIAN_DRAFT, T_PCT[c("p95", "p99")])
    for (nm in setdiff(names(ATT), "heat")) {
      a <- ATT[[nm]]
      for (tn in names(thr)) {
        ss <- apply(a$fbins_sim, 1, share_ge, lower = a$bin_lower, thr = thr[[tn]])
        key <- switch(tn, heat_median = "A3.6_", draft_24.8 = "A3.6u_", p95 = "A3.7_p95_", p99 = "A3.7_p99_")
        add_num(paste0(key, nm),
                sprintf("%s: %% of attributable presentations on days at or above %.1f C (%s)", OUTCOMES[nm], thr[[tn]], tn),
                100 * share_ge(a$fbins, a$bin_lower, thr[[tn]]), 100 * q025(ss), 100 * q975(ss))
      }
    }
    if ("expected_ed" %in% names(DW)) for (tn in names(thr)) {
      ex <- DW[USE & is.finite(expected_ed), sum(expected_ed[b0 >= thr[[tn]]]) / sum(expected_ed)]
      add_num(paste0("A3.7_exposure_", tn), sprintf("Share of expected visits on ZCTA-days at or above %.1f C (%%)", thr[[tn]]), 100 * ex)
    }
    f2 <- rbindlist(lapply(names(ATT), function(nm) {
      a <- ATT[[nm]]; g <- floor(a$bin_lower + 1e-9)
      cb <- tapply(a$fbins, g, sum) / N_YEARS
      sb <- apply(a$fbins_sim, 1, function(r) tapply(r, g, sum)) / N_YEARS
      data.table(outcome = nm, T_from = as.numeric(names(cb)), AN_per_season = as.numeric(cb),
                 lo = apply(sb, 1, q025), hi = apply(sb, 1, q975))
    }))
    f2 <- f2[AN_per_season > 0 | hi > 0]
    fwrite(f2, file.path(OUT_DIR, "fig2_attributable_by_1C.csv"))
    cat("  wrote fig2_attributable_by_1C.csv (per-season attributable presentations by 1 C bin of same-day temperature)\n")
    ## sensitivity to the counterfactual temperature
    a20 <- attrib(M1$all_cause, DW, YCOL[["all_cause"]], cen = ALT_CEN, nsim = 200)
    add_num("A3.8", sprintf("All-cause attributable presentations per season with a %g C counterfactual", ALT_CEN),
            a20$back / N_YEARS, q025(a20$back_sim) / N_YEARS, q975(a20$back_sim) / N_YEARS,
            note = sprintf("share at or above %.1f C: %.1f%%", THR_HEAT, 100 * share_ge(a20$fbins, a20$bin_lower, THR_HEAT)))
  })

  ## --------------------------------------------------------------------
  run_section("A4  Overlap between categories", {
    ## first choice: ZCTA-day overlap columns already in df_warm_season
    ## (n_fluid_heat exists; n_intmed_heat if you build it the same way)
    ov <- intersect(c("n_fluid_heat", "n_intmed_heat"), names(DW))
    for (cl in ov) {
      key <- if (cl == "n_fluid_heat") "A4_fluid_heat" else "A4_intmed_heat"
      add_num(key, sprintf("Encounters counted in %s (df_warm_season)", cl), sum(DW[[cl]], na.rm = TRUE), int = TRUE,
              note = "check the small-cell rule before export")
    }
    if ("n_intmed_heat" %in% ov) cat("  both overlaps came from df_warm_season; record-level step not needed\n")
    if (!("n_intmed_heat" %in% ov) && !length(OVERLAP_TABLES)) {
      cat("  OVERLAP_TABLES is empty. Data frames in the workspace with likely flag columns:\n")
      for (o in ls(globalenv())) {
        x <- get(o, envir = globalenv())
        if (is.data.frame(x) && nrow(x) > 1e4) {
          h <- grep("heat|fluid|intmed|renal|flag", names(x), value = TRUE, ignore.case = TRUE)
          if (length(h)) cat(sprintf("    %s (%s rows): %s\n", o, format(nrow(x), big.mark = ","),
                                     paste(head(h, 12), collapse = ", ")))
        }
      }
      stop("set OVERLAP_TABLES and OVERLAP_FLAGS at the top, then rerun this section")
    }
    tot <- NULL
    if (!("n_intmed_heat" %in% ov)) for (src in names(OVERLAP_TABLES)) {
      d <- as.data.table(OVERLAP_TABLES[[src]])
      f <- lapply(OVERLAP_FLAGS, function(cl) {
        v <- d[[cl]]
        if (is.null(v)) stop("no column ", cl, " in ", src)
        v <- if (is.character(v)) toupper(v) %in% c("1", "TRUE", "T", "Y", "YES") else as.logical(v)
        v & !is.na(v)
      })
      cnt <- c(intmed_heat = sum(f$intmed & f$heat), fluid_heat = sum(f$fluid & f$heat),
               intmed_fluid = sum(f$intmed & f$fluid), heat = sum(f$heat))
      cat(sprintf("  %s: %s\n", src, paste(names(cnt), cnt, sep = " = ", collapse = "; ")))
      tot <- if (is.null(tot)) cnt else tot + cnt
    }
    if (!is.null(tot)) {
    add_num("A4_intmed_heat", "Encounters in both renal and explicit heat", tot[["intmed_heat"]], int = TRUE,
            note = "check the small-cell rule before export")
    add_num("A4_fluid_heat", "Encounters in both fluid/electrolyte and explicit heat", tot[["fluid_heat"]], int = TRUE,
            note = "draft says 188")
    add_num("A4_intmed_fluid", "Encounters in both renal and fluid/electrolyte", tot[["intmed_fluid"]], int = TRUE,
            note = "expected 0 (both by principal diagnosis)")
    add_num("A4_heat_total", "Explicit-heat encounters in these tables", tot[["heat"]], int = TRUE,
            note = "should match A2.2_heat; if not, the tables are not restricted to the cohort")
    }
  })

  ## --------------------------------------------------------------------
  run_section("A0  Admitted counts from ed_admit_component", {
    if (!is.null(ADMIT_COLS)) stop("ADMIT_COLS set by hand; skipping")
    if (!exists("ed_admit_component")) stop("ed_admit_component not in the workspace")
    nz <- if (exists("norm_zip")) norm_zip else function(x) sprintf("%05d", as.integer(as.character(x)))
    adm <- as.data.table(ed_admit_component)[, .(Zc = nz(ZCTAA), Date = as.Date(Date),
                                                  a1 = n_all_cause, a2 = n_intmed, a3 = n_fluid, a4 = n_heat)]
    if (anyDuplicated(adm, by = c("Zc", "Date"))) stop("ed_admit_component has duplicate ZCTA-days")
    DW[, Zc_ := nz(as.character(ZCTAA))]
    DW[adm, on = .(Zc_ = Zc, Date),
       `:=`(n_all_cause_inpt = i.a1, n_intmed_inpt = i.a2, n_fluid_inpt = i.a3, n_heat_inpt = i.a4)]
    for (cl in c("n_all_cause_inpt", "n_intmed_inpt", "n_fluid_inpt", "n_heat_inpt"))
      set(DW, which(is.na(DW[[cl]])), cl, 0)
    DW[, Zc_ := NULL]
    for (nm in names(OUTCOMES)) {
      a <- sum(DW[[paste0(YCOL[[nm]], "_inpt")]]); t <- sum(DW[[YCOL[[nm]]]])
      cat(sprintf("  %-10s admitted %9s of %9s (%.1f%%)\n", nm, format(round(a), big.mark = ","),
                  format(round(t), big.mark = ","), 100 * a / t))
      if (any(DW[[paste0(YCOL[[nm]], "_inpt")]] > DW[[YCOL[[nm]]]] + 1e-6)) stop("admitted > total for ", nm)
    }
    cat("  Table 1 says admitted: all-cause 642,803; renal 22,470; fluid 6,000; heat 219\n")
  })

  guess_admit_cols <- function() {
    out <- character(0)
    for (nm in c("all_cause", "intmed", "fluid")) {
      cands <- paste0(YCOL[[nm]], c("_inpt", "_inp", "_ip", "_ipt", "_hosp"))   # not "_admit": see CONFIG
      hit <- cands[cands %in% names(DW)]
      if (length(hit)) out[nm] <- hit[1]
    }
    out
  }
  AC <- if (is.null(ADMIT_COLS)) guess_admit_cols() else ADMIT_COLS
  cat("\nAdmitted-count columns for A5/A6: ",
      if (length(AC)) paste(names(AC), AC, sep = " = ", collapse = ", ") else "none found", "\n", sep = "")
  if (!length(AC))
    cat("  Columns that might hold admissions: ",
        paste(grep("inp|adm|hosp|ipt", names(DW), value = TRUE, ignore.case = TRUE), collapse = ", "),
        "\n  Set ADMIT_COLS at the top to use them.\n", sep = "")

  run_section("A5a Your own admission models: Wald test on their temperature terms", {
    if (is.null(ADMIT_MODEL_OBJS)) stop("ADMIT_MODEL_OBJS not set (fine: A5b fits its own model)")
    for (nm in names(ADMIT_MODEL_OBJS)) {
      m <- get(ADMIT_MODEL_OBJS[[nm]], envir = globalenv())
      cf <- coef(m); idx <- grep(ADMIT_TERM_REGEX, names(cf))
      if (!length(idx)) stop("no coefficients match ADMIT_TERM_REGEX in ", ADMIT_MODEL_OBJS[[nm]])
      cat("  ", nm, ": testing ", paste(names(cf)[idx], collapse = ", "), "\n", sep = "")
      w <- wald_test(cf[idx], vcov(m)[idx, idx, drop = FALSE])
      add_num(paste0("A5.1x_", nm), sprintf("%s: P for temperature terms in YOUR admission model (Wald, %d df)", OUTCOMES[nm], w$df), w$p)
    }
  })

  ADM <- list(); OBSADM <- list()
  run_section("A5b Conditional admission model (NEW quasi-binomial model)", {
    if (!RUN_A5_FALLBACK) stop("RUN_A5_FALLBACK = FALSE")
    if (!length(AC)) stop("no admitted-count columns; set ADMIT_COLS")
    hol <- if (exists("holiday_part")) holiday_part else
           if (exists("holiday_terms")) paste(holiday_terms, collapse = " + ") else NULL
    kn <- quantile(DW$b0, 0.5, na.rm = TRUE, names = FALSE)
    bk <- range(DW$b0, na.rm = TRUE)
    bs_ref <- bs(bk, degree = 2, knots = kn, Boundary.knots = bk)   # basis object for predict()
    grid  <- c(ref = CEN, T_PCT)
    curve <- seq(15, 30, by = 0.5)
    for (nm in names(AC)) {
      cat("  fitting admission models for", nm, "...\n")
      d <- DW[is.finite(b0) & get(YCOL[[nm]]) > 0]
      d[, `:=`(adm_ = as.numeric(get(AC[[nm]])), tot_ = as.numeric(get(YCOL[[nm]])))]
      if (any(d$adm_ > d$tot_ + 1e-6)) stop("admitted > total for ", nm, ": check ADMIT_COLS")
      d[, rel_ := pmax(tot_ - adm_, 0)]
      rhs <- paste("dow + ns(yday, df = 6) + ns(Date, df = 5) + ZCTAA", if (!is.null(hol)) paste("+", hol) else "")
      ms <- glm(as.formula(paste("cbind(adm_, rel_) ~ bs(b0, degree = 2, knots = kn, Boundary.knots = bk) +", rhs)),
                family = quasibinomial, data = d)
      ml <- glm(as.formula(paste("cbind(adm_, rel_) ~ b0 +", rhs)),
                family = quasibinomial, data = d)
      cf <- coef(ms); okc <- !is.na(cf)
      ib <- grep("^bs\\(b0", names(cf))
      w  <- wald_test(cf[ib], vcov(ms)[ib, ib, drop = FALSE])
      add_num(paste0("A5.1_", nm), sprintf("%s: P, temperature spline in admission model (Wald, %d df)", OUTCOMES[nm], w$df), w$p)
      bl <- coef(ml)[["b0"]]; sl <- sqrt(vcov(ml)["b0", "b0"])
      add_num(paste0("A5.4_", nm), sprintf("%s: odds ratio of admission per 5 C (linear model)", OUTCOMES[nm]),
              exp(5 * bl), exp(5 * (bl - 1.96 * sl)), exp(5 * (bl + 1.96 * sl)),
              note = sprintf("P%s", fmt_p(2 * pnorm(-abs(bl / sl)))))
      ## marginal standardization: every presentation re-scored at each temperature,
      ## averaged with presentation-count weights. Temperature enters only through
      ## the spline, so eta(T) = eta_other + bs(T) %*% beta_bs.
      X  <- model.matrix(ms)
      inb <- setdiff(which(okc), ib)
      Xn <- X[, inb, drop = FALSE]; rm(X)
      wts <- ms$prior.weights / sum(ms$prior.weights)
      std_p <- function(b, temps) {
        e  <- as.numeric(Xn %*% b[inb])
        cg <- as.numeric(predict(bs_ref, temps) %*% b[ib])
        vapply(cg, function(c0) sum(wts * plogis(e + c0)), numeric(1))
      }
      cf0 <- cf; cf0[!okc] <- 0
      est <- setNames(std_p(cf0, grid), names(grid))
      set.seed(SEED)
      dr  <- MASS::mvrnorm(N_SIM_ADM, cf[okc], vcov(ms)[okc, okc])
      sims <- t(apply(dr, 1, function(v) { b <- cf0; b[okc] <- v; std_p(b, grid) }))
      colnames(sims) <- names(grid)
      for (g in names(grid))
        add_num(sprintf("A5.2_%s_%s", nm, g),
                sprintf("%s: standardized P(admit) at %s (%.1f C), %%", OUTCOMES[nm], g, grid[[g]]),
                100 * est[[g]], 100 * q025(sims[, g]), 100 * q975(sims[, g]))
      dsim <- 100 * (sims[, "p99"] - sims[, "ref"])
      add_num(paste0("A5.3_", nm), sprintf("%s: difference in P(admit), p99 minus 18 C (percentage points)", OUTCOMES[nm]),
              100 * (est[["p99"]] - est[["ref"]]), q025(dsim), q975(dsim))
      ADM[[nm]] <- data.table(outcome = nm, T = curve, p_admit = std_p(cf0, curve))
      ob <- d[, .(n_presentations = sum(tot_), n_admitted = sum(adm_)), by = .(T_from = floor(b0))][order(T_from)]
      ob[, `:=`(outcome = nm, p_admit_observed = n_admitted / n_presentations)]
      OBSADM[[nm]] <- ob
    }
    fwrite(rbindlist(ADM), file.path(OUT_DIR, "fig3_admission_curve.csv"))
    oa <- rbindlist(OBSADM)
    oa[, small_cell := n_admitted < 11 | (n_presentations - n_admitted) < 11]
    fwrite(oa, file.path(OUT_DIR, "fig3_observed_admission_by_1C.csv"))
    cat("  wrote fig3_observed_admission_by_1C.csv (raw admitted share by 1 C bin; small_cell flags bins to suppress or merge before export)\n")
    cat("  wrote fig3_admission_curve.csv (central curve only; compare with Figure 3)\n")
  })

  ## --------------------------------------------------------------------
  run_section("A6  Admitted vs treat-and-release DLNMs, attributable admissions (NEW models)", {
    if (!RUN_A6) stop("RUN_A6 = FALSE")
    if (!length(AC)) stop("no admitted-count columns; set ADMIT_COLS")
    DX <- copy(DW)
    se_log <- function(r) (log(r[["hi"]]) - log(r[["lo"]])) / (2 * qnorm(0.975))
    for (nm in names(AC)) {
      acol <- AC[[nm]]; rcol <- paste0(YCOL[[nm]], "_rel_")
      DX[, (rcol) := pmax(get(YCOL[[nm]]) - get(acol), 0)]
      cat("  fitting admitted and treat-and-release DLNMs for", nm, "...\n")
      fa <- fit_ridoh_dlnm(DX, acol, knot_percentiles = 50)
      fr <- fit_ridoh_dlnm(DX, rcol, knot_percentiles = 50)
      ra <- rr_at(fa$reduced, T_PCT[["p95"]]); rt <- rr_at(fr$reduced, T_PCT[["p95"]])
      z  <- (log(ra[["rr"]]) - log(rt[["rr"]])) / sqrt(se_log(ra)^2 + se_log(rt)^2)
      add_num(paste0("A6.1_", nm, "_adm"), sprintf("%s: RR at p95, admitted presentations", OUTCOMES[nm]),
              ra[["rr"]], ra[["lo"]], ra[["hi"]])
      add_num(paste0("A6.1_", nm, "_rel"), sprintf("%s: RR at p95, treat-and-release presentations", OUTCOMES[nm]),
              rt[["rr"]], rt[["lo"]], rt[["hi"]],
              note = sprintf("difference P%s (z-test, disjoint strata)", fmt_p(2 * pnorm(-abs(z)))))
      aa <- attrib(fa, DX, acol, nsim = 300)
      ar <- attrib(fr, DX, rcol, nsim = 300)
      add_num(paste0("A6.2_", nm), sprintf("%s: heat-attributable ADMISSIONS per season", OUTCOMES[nm]),
              aa$back / N_YEARS, q025(aa$back_sim) / N_YEARS, q975(aa$back_sim) / N_YEARS)
      set.seed(SEED); shs <- aa$back_sim / (aa$back_sim + sample(ar$back_sim))   # 2026-12-13: independent draws
      add_num(paste0("A6.3_", nm), sprintf("%s: admitted share of heat-attributable presentations (%%)", OUTCOMES[nm]),
              100 * aa$back / (aa$back + ar$back), 100 * q025(shs), 100 * q975(shs))
      add_num(paste0("A6.3b_", nm), sprintf("%s: admitted share of ALL presentations (baseline, %%)", OUTCOMES[nm]),
              100 * sum(DX[[acol]], na.rm = TRUE) / sum(DX[[YCOL[[nm]]]], na.rm = TRUE))
    }
  })

  ## --------------------------------------------------------------------
  ND <- nums_dt()
  fwrite(ND, file.path(OUT_DIR, "manuscript_numbers_partA.csv"))
  cat("\nWrote", nrow(ND), "numbers to", file.path(OUT_DIR, "manuscript_numbers_partA.csv"), "\n")

  cat("\n========== Draft sentences with numbers filled in ==========\n\n")
  say("All-cause ED visits increased slightly with temperature (RR %s at the 95th percentile, %.1f \u00b0C). This association was significant in both one-knot (P%s) and two-knot (P%s) DLNM models.",
      fmt(getv("RR_p95_all_cause")), T_PCT[["p95"]], fmt_p(getv("A1.1_all_cause")), fmt_p(getv("A1.2_all_cause")))
  say("These 3 categories largely do not overlap: only %s encounters were in both fluid/electrolyte and explicit heat, and %s in both renal and explicit heat.",
      fmt(getv("A4_fluid_heat")), fmt(getv("A4_intmed_heat")))
  say("In an average warm season, an estimated %s (95%% CI %s to %s) all-cause presentations were attributable to temperatures above %g \u00b0C, about %s for every presentation coded as heat illness (%s per season). Renal and fluid/electrolyte presentations together contributed %s attributable presentations per coded heat presentation.",
      fmt(getv("A3.1_all_cause")), fmt(getv("A3.1_all_cause", "lo")), fmt(getv("A3.1_all_cause", "hi")), CEN,
      fmt(getv("A3.3"), 2), fmt(getv("A3.0_coded_heat")), fmt(getv("A3.4"), 2))
  say("Half of heat-attributable explicit-heat presentations occurred at daily mean temperatures at or below %s \u00b0C, compared with %s \u00b0C for all-cause presentations. An alert triggered at %s \u00b0C would have covered %s%% (95%% CI %s to %s) of heat-attributable all-cause presentations, and one triggered at the 95th percentile (%.1f \u00b0C) %s%%.",
      fmt_pct(getv("A3.5_heat")), fmt_pct(getv("A3.5_all_cause")), fmt_pct(THR_HEAT),
      fmt_pct(getv("A3.6_all_cause")), fmt_pct(getv("A3.6_all_cause", "lo")), fmt_pct(getv("A3.6_all_cause", "hi")),
      T_PCT[["p95"]], fmt_pct(getv("A3.7_p95_all_cause")))
  say("The all-cause standardized admission probability was essentially flat (%s%% at 18 \u00b0C vs %s%% at the 99th percentile; difference %s percentage points, 95%% CI %s to %s). Among renal ED presentations, hotter temperatures were associated with a higher standardized probability of hospitalization (%s%% vs %s%%; difference %s, 95%% CI %s to %s; P%s). Among fluid/electrolyte presentations the pattern reversed but was imprecise (difference %s, 95%% CI %s to %s; P%s).",
      fmt_pct(getv("A5.2_all_cause_ref")), fmt_pct(getv("A5.2_all_cause_p99")),
      fmt_pct(getv("A5.3_all_cause")), fmt_pct(getv("A5.3_all_cause", "lo")), fmt_pct(getv("A5.3_all_cause", "hi")),
      fmt_pct(getv("A5.2_intmed_p99")), fmt_pct(getv("A5.2_intmed_ref")),
      fmt_pct(getv("A5.3_intmed")), fmt_pct(getv("A5.3_intmed", "lo")), fmt_pct(getv("A5.3_intmed", "hi")), fmt_p(getv("A5.1_intmed")),
      fmt_pct(getv("A5.3_fluid")), fmt_pct(getv("A5.3_fluid", "lo")), fmt_pct(getv("A5.3_fluid", "hi")), fmt_p(getv("A5.1_fluid")))
  say("Heat added an estimated %s admissions per season from the ED (all-cause), including %s renal and %s fluid/electrolyte admissions. Of heat-attributable renal presentations, %s%% were admitted, against a baseline of %s%%.",
      fmt(getv("A6.2_all_cause")), fmt(getv("A6.2_intmed")), fmt(getv("A6.2_fluid")),
      fmt_pct(getv("A6.3_intmed")), fmt_pct(getv("A6.3b_intmed")))
  cat("Sentences with NA belong to a section that was skipped; see its message above.\n")
}


## =====================================================================
## PART B  (local)
## =====================================================================
if (PART == "B") {

  OUT_DIR <- path.expand(OUT_DIR_B)
  dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
  broot <- path.expand(B_ROOT)
  rd <- function(f) {
    p <- file.path(broot, f)
    if (!file.exists(p)) stop("missing ", p, " (set B_ROOT)")
    fread(p)
  }
  first_existing <- function(fs) {
    p <- file.path(broot, fs); p <- p[file.exists(p)]
    if (length(p)) p[1] else NA_character_
  }
  read_obs <- function() {
    f <- first_existing(c("observed_summer_totals_all_trend1.csv", "observed_summer_totals_all.csv",
                          "observed_summer_totals_fluid.csv", "observed_summer_totals.csv"))
    if (is.na(f)) return(NULL)
    ob <- fread(f)
    oc <- intersect(c("observed", "total", "total_ED_visits"), names(ob))[1]
    if (is.na(oc)) return(NULL)
    cat("  observed totals from", basename(f), "column", oc, "\n")
    ob[, .(Year, observed = get(oc))]
  }
  OBS <- read_obs()
  OBS_MEAN <- if (!is.null(OBS)) OBS[Year >= 2005 & Year <= 2019, mean(observed)] else NA_real_

  CP <- NULL
  run_section("B1  Projection: central values, variance shares, crossover years", {
    cp <- rd("hawkins_components_all_trend1.csv")
    comps <- c("scenario", "clim_mod", "clim_int", "demog", "util", "epi", "ed_noise")
    miss <- setdiff(c("Year", "centre", comps), names(cp))
    if (length(miss)) stop("columns missing: ", paste(miss, collapse = ", "))
    cp[, tot := scenario + clim_mod + clim_int + demog + util + epi + ed_noise]
    if ("total" %in% names(cp)) cat(sprintf("  max |sum of components - total column| = %.2g\n", cp[, max(abs(tot - total))]))
    for (cmp in comps) cp[, (paste0("sh_", cmp)) := get(cmp) / tot]
    cp[, `:=`(sh_other = sh_clim_int + sh_clim_mod + sh_demog,
              sh_modifiable = sh_scenario + sh_util,
              sh_climate = sh_scenario + sh_clim_mod)]
    CP <- cp
    lab <- c(sh_scenario = "emissions", sh_util = "care utilization", sh_epi = "DLNM fit",
             sh_clim_int = "weather", sh_clim_mod = "climate-model spread", sh_demog = "demography",
             sh_ed_noise = "unexplained", sh_other = "other non-modifiable (weather + models + demography)",
             sh_modifiable = "modifiable (emissions + utilization)")
    if (is.finite(OBS_MEAN)) add_num("B1.0_obs_mean", "Observed mean, 2005-2019 (per 1,000 adults)", OBS_MEAN)
    for (yy in c(2030, 2050, 2060, 2075, 2100)) {
      r <- cp[Year == yy]
      if (!nrow(r)) next
      add_num(sprintf("B1.1_centre_%d", yy), sprintf("Central projection %d (per 1,000 adults)", yy), r$centre,
              note = if (is.finite(OBS_MEAN)) sprintf("%+.1f%% vs 2005-2019 observed mean", 100 * (r$centre / OBS_MEAN - 1)) else "")
      for (s in intersect(c("ssp245", "ssp370", "ssp585"), names(r)))
        add_num(sprintf("B1.1_%s_%d", s, yy), sprintf("%s, %d", s, yy), r[[s]],
                note = if (is.finite(OBS_MEAN)) sprintf("%+.1f%% vs observed mean", 100 * (r[[s]] / OBS_MEAN - 1)) else "")
      add_num(sprintf("B1.1_sd_%d", yy), sprintf("Total SD, %d (the +/-2 SD half-width is twice this)", yy), sqrt(r$tot))
      for (s in names(lab))
        add_num(sprintf("B1.2_%s_%d", sub("^sh_", "", s), yy), sprintf("Share of variance %d: %s (%%)", yy, lab[[s]]), 100 * r[[s]])
    }
    fp <- cp[Year >= 2020][order(Year)]
    first_year   <- function(cond) { y <- fp$Year[which(cond)]; if (length(y)) y[1] else NA }
    persist_year <- function(cond) {
      bad <- which(!cond)
      if (!length(bad)) fp$Year[1] else if (max(bad) == nrow(fp)) NA else fp$Year[max(bad) + 1]
    }
    others <- pmax(fp$sh_clim_mod, fp$sh_clim_int, fp$sh_demog, fp$sh_util, fp$sh_epi, fp$sh_ed_noise)
    conds <- list(emis_gt_util      = fp$sh_scenario > fp$sh_util,
                  emis_gt_weather   = fp$sh_scenario > fp$sh_clim_int,
                  emis_largest      = fp$sh_scenario >= others,
                  climate_gt_half   = fp$sh_climate > 0.5,
                  modifiable_gt_25  = fp$sh_modifiable > 0.25)
    for (cn in names(conds))
      add_num(paste0("B1.3_", cn), sprintf("First year: %s", cn), first_year(conds[[cn]]), int = TRUE,
              note = sprintf("and stays so from %s", persist_year(conds[[cn]])))
    iu <- which.max(fp$sh_util)
    add_num("B1.5_util_peak", "Peak care-utilization share of variance (%)", 100 * fp$sh_util[iu])
    add_num("B1.5_util_peak_year", "Year of that peak", fp$Year[iu], int = TRUE)
    add_num("B1.5_demog_max", "Largest demography share of variance (%)", 100 * max(fp$sh_demog))
    if (all(c("ssp245", "ssp585") %in% names(fp))) {
      sig <- abs(fp$ssp585 - fp$ssp245)
      noise <- 2 * sqrt(fp$tot - fp$scenario)
      add_num("B1.4_emergence", "First year SSP5-8.5 minus SSP2-4.5 exceeds 2 SD of all other uncertainty",
              first_year(sig > noise), int = TRUE, note = sprintf("and stays so from %s", persist_year(sig > noise)))
    }
  })

  run_section("B2  Fit window (how much weather explains) and hold-out", {
    h <- rd("hawkins_historical_trend1.csv")
    if (!"fitted_total" %in% names(h)) stop("hawkins_historical_trend1.csv lacks fitted_total")
    hh <- h[Year >= 2005 & Year <= 2019, .(Year, fitted = fitted_total)]
    if ("observed" %in% names(h)) {
      hh <- merge(hh, h[, .(Year, observed)], by = "Year")
    } else if (!is.null(OBS)) {
      hh <- merge(hh, OBS, by = "Year")
    } else stop("no observed totals found")
    ct <- cor.test(hh$fitted, hh$observed)
    add_num("B2.1_R2", "Annual R^2, fitted (temperature + linear trend) vs observed, 2005-2019",
            ct$estimate^2, note = sprintf("P%s", fmt_p(ct$p.value)))
    rf <- resid(lm(fitted ~ Year, hh)); ro <- resid(lm(observed ~ Year, hh))
    cd <- cor.test(rf, ro)
    add_num("B2.1_R2_detrended", "Annual R^2 after removing each series' linear trend (temperature alone)",
            cd$estimate^2, note = sprintf("P%s", fmt_p(cd$p.value)))
    add_num("B2.2_fitted_sd_pct",    "SD of fitted annual totals, % of mean", 100 * sd(hh$fitted) / mean(hh$fitted))
    add_num("B2.2_fitted_range_pct", "Range (max - min) of fitted annual totals, % of mean",
            100 * diff(range(hh$fitted)) / mean(hh$fitted))
    add_num("B2.2_obs_sd_pct",       "SD of observed annual totals, % of mean", 100 * sd(hh$observed) / mean(hh$observed))
    hf <- first_existing("hawkins_holdout_trend1.csv")
    if (!is.na(hf)) {
      ho <- fread(hf)
      if (all(c("Year", "fitted_total", "observed", "total") %in% names(ho))) {
        ho[, `:=`(pct = 100 * (observed - fitted_total) / observed, z = (observed - fitted_total) / sqrt(total))]
        for (i in seq_len(nrow(ho)))
          add_num(sprintf("B2.3_holdout_%d", ho$Year[i]),
                  sprintf("Hold-out %d: observed minus predicted, %% of observed", ho$Year[i]), ho$pct[i],
                  note = sprintf("z = %.2f", ho$z[i]))
      }
    }
  })

  run_section("B3  Extrapolation above 32.1 C (needs the hawkins_components session)", {
    if (!exists(DAILY_T_OBJ) || !exists(RR_FUN_OBJ))
      stop(sprintf("objects '%s' and '%s' not found: source this file at the end of hawkins_components_fluids_v6.R, or set DAILY_T_OBJ / RR_FUN_OBJ",
                   DAILY_T_OBJ, RR_FUN_OBJ))
    td  <- as.data.table(get(DAILY_T_OBJ))
    rrf <- get(RR_FUN_OBJ)
    miss <- setdiff(c("scenario", "model", "Year", "T"), names(td))
    if (length(miss)) stop("daily table lacks ", paste(miss, collapse = ", "), "; rename its columns to scenario, model, Year, T")
    rr_cap <- rrf(T_EXTRAP)
    td <- td[Year >= 2020]
    td[, `:=`(rr = rrf(T), above = T > T_EXTRAP)]
    td[, rr_capped := fifelse(above, rr_cap, rr)]
    td[, period := cut(Year, c(2019, 2039, 2059, 2079, 2100), labels = c("2020-39", "2040-59", "2060-79", "2080-2100"))]
    grp <- c("scenario", "period", intersect(c("model", "member"), names(td)))
    ## per model run first, then average across runs (never pool sums across runs)
    pm <- td[!is.na(period), .(f_days = mean(above),
                                f_rr   = sum(rr[above]) / sum(rr),
                                chg    = 100 * (sum(rr_capped) / sum(rr) - 1)), by = grp]
    sm <- pm[, .(f_days = 100 * mean(f_days), f_rr = 100 * mean(f_rr),
                 chg = mean(chg), chg_worst = min(chg)), by = .(scenario, period)]
    print(sm[order(scenario, period)])
    for (i in seq_len(nrow(sm)))
      add_num(sprintf("B3_%s_%s", sm$scenario[i], as.character(sm$period[i])),
              sprintf("%s %s: %% of warm-season days above %.1f C (mean over models)", sm$scenario[i], as.character(sm$period[i]), T_EXTRAP),
              sm$f_days[i],
              note = sprintf("%.1f%% of seasonal RR from those days; holding RR at its %.1f C value changes the total by %.2f%% (worst model %.2f%%)",
                             sm$f_rr[i], T_EXTRAP, sm$chg[i], sm$chg_worst[i]))
  })

  ND <- nums_dt()
  fwrite(ND, file.path(OUT_DIR, "manuscript_numbers_partB.csv"))
  cat("\nWrote", nrow(ND), "numbers to", file.path(OUT_DIR, "manuscript_numbers_partB.csv"), "\n")

  cat("\n========== Draft sentences with numbers filled in ==========\n\n")
  say("Under the weighted central projection, warm-season fluid and electrolyte ED presentations rise from %s per 1,000 adults in 2030 to %s in 2060 and %s in 2100 (2005\u20132019 observed mean %s). In 2100 the scenario-specific values are %s, %s and %s for SSP2-4.5, SSP3-7.0 and SSP5-8.5.",
      fmt(getv("B1.1_centre_2030")), fmt(getv("B1.1_centre_2060")), fmt(getv("B1.1_centre_2100")), fmt(getv("B1.0_obs_mean")),
      fmt(getv("B1.1_ssp245_2100")), fmt(getv("B1.1_ssp370_2100")), fmt(getv("B1.1_ssp585_2100")))
  say("In 2030, unexplained variation (%s%%) and weather and climate-model spread (%s%%) accounted for most of the projected uncertainty, while the two modifiable sources, emissions and care utilization, together accounted for %s%%. The modifiable share rose to %s%% by 2060 and %s%% by 2100, almost entirely from emissions (%s%%). Emissions overtook care utilization as the larger modifiable source in %s, and care utilization peaked at %s%% of variance in %s. Population age structure never exceeded %s%%.",
      fmt_pct(getv("B1.2_ed_noise_2030")), fmt_pct(getv("B1.2_other_2030")), fmt_pct(getv("B1.2_modifiable_2030")),
      fmt_pct(getv("B1.2_modifiable_2060")), fmt_pct(getv("B1.2_modifiable_2100")), fmt_pct(getv("B1.2_scenario_2100")),
      as.character(getv("B1.3_emis_gt_util")), fmt_pct(getv("B1.5_util_peak")), as.character(getv("B1.5_util_peak_year")),
      fmt(getv("B1.5_demog_max"), 2))
  say("During 2005\u20132019, temperature alone explained %s%% of the detrended year-to-year variation in observed seasonal totals, and fitted totals swung by %s%% of the mean between the coolest and hottest summers.",
      fmt_pct(100 * getv("B2.1_R2_detrended"), 0), fmt_pct(getv("B2.2_fitted_range_pct"), 0))
  cat("Sentences with NA belong to a section that was skipped; see its message above.\n")
}
