# Compute cost of the fixed EGARCH specification versus dynamic model selection ---------
#
# Times one re-estimation of each procedure on evenly spaced rolling windows. Both share the
# same mean-equation step (OHIT-HDBIC selection + ARMA order), timed separately; they differ
# only in the variance-model step:
#   fixed     fit EGARCH(1,1) with skew-t errors
#   dynamic   ARCH-LM(5) test on the mean residuals; if it rejects at 5%, fit sGARCH,
#             GJR-GARCH and EGARCH (skew-t) and keep the lowest AIC, otherwise fit a
#             constant-variance ARMAX
# Run single-threaded on an otherwise idle machine; absolute times depend on the hardware,
# the ratio is what matters.

benchmark_selection <- function(md, window = 504, n_windows = 40) {
  targets <- seq(window + 1, nrow(md))
  picks <- targets[unique(round(seq(1, length(targets), length.out = n_windows)))]
  elapsed <- function(expr) system.time(expr)[["elapsed"]]
  do.call(rbind, lapply(picks, function(s) {
    rows <- (s - window):(s - 1)
    y <- md[rows, 2]
    X <- as.matrix(md[rows, -(1:2)])
    t_mean <- elapsed({
      sel <- ohit(y, X, criterion = "HDBIC")
      e <- stats::lm.fit(cbind(1, X[, sel$selected, drop = FALSE]), y)$residuals
      arma <- select_arma(e)
    })
    Xs <- X[, sel$selected, drop = FALSE]
    t_fixed <- elapsed(fit_garch(make_spec("eGARCH", arma, Xs, "sstd"), y))
    reject <- NA
    t_dyn <- elapsed({
      reject <- arch_lm_test(e, lags = 5)$p.value < 0.05
      if (reject) {
        for (v in c("eGARCH", "sGARCH", "gjrGARCH")) fit_garch(make_spec(v, arma, Xs, "sstd"), y)
      } else {
        fit_arfima(make_arfima_spec(arma, Xs), y)
      }
    })
    data.frame(refit_t = s, date = md$date[s], arch_lm_reject = reject, mean_step_sec = t_mean,
               fixed_variance_sec = t_fixed, dynamic_variance_sec = t_dyn)
  }))
}

summarise_benchmark <- function(b) {
  do.call(rbind, lapply(split(b, b$ticker), function(d) data.frame(
    ticker = d$ticker[1], windows = nrow(d), share_arch_lm_reject = mean(d$arch_lm_reject),
    mean_step_sec = mean(d$mean_step_sec),
    fixed_total_sec = mean(d$mean_step_sec + d$fixed_variance_sec),
    dynamic_total_sec = mean(d$mean_step_sec + d$dynamic_variance_sec),
    dynamic_over_fixed_total = sum(d$mean_step_sec + d$dynamic_variance_sec) /
      sum(d$mean_step_sec + d$fixed_variance_sec),
    dynamic_over_fixed_when_arch_rejects = if (any(d$arch_lm_reject))
      sum(d$dynamic_variance_sec[d$arch_lm_reject]) / sum(d$fixed_variance_sec[d$arch_lm_reject])
    else NA_real_)))
}

# Spot check of the weekly re-estimation schedule ---------------------------------------
#
# Re-runs the first n_days out-of-sample days with daily re-estimation (refit_every = 1)
# and compares them with the committed weekly run (re-estimated every 5 days and filtered
# daily in between): correlation and median relative difference of the two sigma series,
# mean absolute difference of the 99% VaR, and the 99% VaR exceptions under each schedule.

refit_schedule_check <- function(md, ticker, window = 504, n_days = 100, cores = 1,
                                 models = c("OHIT-EGARCH", "EGARCH", "GARCH-N")) {
  daily <- run_rolling(md[seq_len(window + n_days), ], ticker, window, refit_every = 1,
                       cores = cores, cache_dir = "output/cache/refit_check")$forecasts
  weekly <- load_forecasts(ticker)
  do.call(rbind, lapply(models, function(m) {
    d <- daily[daily$model == m, ]
    d <- d[order(d$date), ]
    w <- weekly[weekly$model == m, ]
    w <- w[match(d$date, w$date), ]
    stopifnot(!anyNA(w$sigma))
    data.frame(ticker = ticker, model = m, days = nrow(d), first_day = min(d$date),
               last_day = max(d$date),
               sigma_cv_daily_pct = 100 * stats::sd(d$sigma) / mean(d$sigma),
               sigma_correlation = stats::cor(w$sigma, d$sigma),
               median_rel_sigma_diff_pct = 100 * stats::median(abs(w$sigma - d$sigma) / d$sigma),
               mean_abs_var99_diff_pp = 100 * mean(abs(w$q01 - d$q01)),
               exceptions_weekly = sum(w$y < w$q01), exceptions_daily = sum(d$y < d$q01))
  }))
}
