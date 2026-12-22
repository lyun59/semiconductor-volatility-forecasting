# Model identification on the first training window --------------------------------------
#
# Box-Jenkins-style identification done once, on the first 504-day window (Oct 2015 -
# Oct 2017), i.e. strictly before the first out-of-sample day. It fixes the volatility
# specification used by the main model (OHIT-EGARCH) without looking at test data.
#
# Leverage terms: in rugarch's GJR-GARCH the asymmetry coefficient is gamma1, but in its
# EGARCH parameterisation
#   log s2_t = omega + alpha1 z_{t-1} + gamma1 (|z_{t-1}| - E|z_{t-1}|) + beta1 log s2_{t-1}
# the *sign* (leverage) effect is alpha1 and gamma1 is the *size* effect. The course
# version read gamma1 for both; here each model reports its correct leverage term.

run_insample <- function(data_list, window) {
  summary_rows <- list()
  garch_rows <- list()
  for (tk in names(data_list)) {
    d <- data_list[[tk]][seq_len(window), ]
    y <- d[[2]]
    X <- as.matrix(d[, -(1:2)])
    s_bic <- ohit(y, X, criterion = "HDBIC")
    s_aic <- ohit(y, X, criterion = "HDAIC")
    Xs <- X[, s_bic$selected, drop = FALSE]
    arma <- select_arma(stats::lm.fit(cbind(1, Xs), y)$residuals)
    af <- stats::arima(y, order = c(arma[1], 0, arma[2]), xreg = Xs, method = "CSS-ML")
    r <- as.numeric(stats::residuals(af))

    summary_rows[[tk]] <- data.frame(
      ticker = tk, window = paste(d$date[1], "to", d$date[window]),
      ohit_hdbic = paste(s_bic$names, collapse = ", "),
      ohit_hdaic = paste(s_aic$names, collapse = ", "),
      arma_order = sprintf("(%d,%d)", arma[1], arma[2]),
      ljung_box_returns_p = stats::Box.test(y, 10, "Ljung-Box")$p.value,
      ljung_box_resid_p = stats::Box.test(r, 10, "Ljung-Box", fitdf = sum(arma))$p.value,
      ljung_box_sq_resid_p = stats::Box.test(r^2, 10, "Ljung-Box")$p.value,
      arch_lm5_p = arch_lm_test(r, 5)$p.value,
      excess_kurtosis = mean((r - mean(r))^4) / stats::var(r)^2 - 3
    )

    for (vm in c("sGARCH", "gjrGARCH", "eGARCH")) for (dist in c("norm", "sstd")) {
      fit <- fit_garch(make_spec(vm, arma, Xs, dist), y)
      lev <- switch(vm, sGARCH = NA_character_, gjrGARCH = "gamma1", eGARCH = "alpha1")
      if (is.null(fit)) {
        garch_rows[[paste(tk, vm, dist)]] <- data.frame(
          ticker = tk, variance_model = vm, distribution = dist, loglik = NA, aic = NA,
          bic = NA, leverage_term = lev, leverage_coef = NA, leverage_robust_p = NA)
        next
      }
      ic <- rugarch::infocriteria(fit)
      cm <- fit@fit$robust.matcoef
      garch_rows[[paste(tk, vm, dist)]] <- data.frame(
        ticker = tk, variance_model = vm, distribution = dist,
        loglik = rugarch::likelihood(fit), aic = ic[1], bic = ic[2], leverage_term = lev,
        leverage_coef = if (is.na(lev)) NA else cm[lev, 1],
        leverage_robust_p = if (is.na(lev)) NA else cm[lev, 4])
    }
  }
  garch <- do.call(rbind, garch_rows)
  garch$best_aic_in_ticker <- as.logical(stats::ave(garch$aic, garch$ticker,
                                                    FUN = function(a) a == min(a, na.rm = TRUE)))
  write_table(do.call(rbind, summary_rows), "insample_identification")
  write_table(garch, "insample_garch_comparison")
  message("In-sample identification tables written to output/tables/")
}
