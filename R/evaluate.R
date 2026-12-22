# Out-of-sample evaluation: builds every results table from output/forecasts/ ----------

MODEL_ORDER <- c("OHIT-EGARCH", "OHIT-EGARCH (HDAIC)", "Twohit-EGARCH", "OHIT-Dynamic",
                 "ARMA-EGARCH", "EGARCH", "GARCH-N", "RiskMetrics", "Hist. Sim.")
MAIN_MODEL <- "OHIT-EGARCH"

FACTOR_FAMILIES <- c(
  US10Y = "10y yield", DXY = "Dollar index", WTI = "WTI oil", VIX = "VIX",
  NASDAQ = "Nasdaq", SAMSUNG = "Samsung", SKHYNIX = "SK hynix", TSMC_TW = "TSMC (TWSE)",
  CPI = "Event: CPI", NFP = "Event: NFP", FOMC = "Event: FOMC",
  RSI = "Own RSI(14)", DEV200 = "Own 200d MA gap", VOL = "Own volume change"
)

factor_family <- function(v) {
  out <- rep(NA_character_, length(v))
  for (k in names(FACTOR_FAMILIES)) out[grepl(paste0("(^|_)", k, "(_|$)"), v)] <- FACTOR_FAMILIES[[k]]
  out
}

load_forecasts <- function(tickers, dir = "output/forecasts") {
  fc <- do.call(rbind, lapply(tickers, function(tk) utils::read.csv(
    gzfile(file.path(dir, sprintf("%s_forecasts.csv.gz", tk))), stringsAsFactors = FALSE)))
  fc$date <- as.Date(fc$date)
  fc$model <- factor(fc$model, levels = MODEL_ORDER)
  fc$ticker <- factor(fc$ticker, levels = tickers)
  fc[order(fc$ticker, fc$model, fc$date), ]
}

load_diagnostics <- function(tickers, dir = "output/forecasts") {
  dg <- do.call(rbind, lapply(tickers, function(tk) utils::read.csv(
    gzfile(file.path(dir, sprintf("%s_diagnostics.csv.gz", tk))), stringsAsFactors = FALSE)))
  dg$date <- as.Date(dg$date)
  dg$ticker <- factor(dg$ticker, levels = tickers)
  dg
}

by_group <- function(fc, f) {
  keys <- unique(fc[, c("ticker", "model")])
  keys <- keys[order(keys$ticker, keys$model), ]
  do.call(rbind, lapply(seq_len(nrow(keys)), function(i) {
    d <- fc[fc$ticker == keys$ticker[i] & fc$model == keys$model[i], ]
    cbind(ticker = keys$ticker[i], model = keys$model[i], f(d))
  }))
}

# ---- Value-at-Risk ------------------------------------------------------------------
var_backtests <- function(fc) {
  specs <- data.frame(side = c("long", "long", "short", "short"),
                      alpha = c(0.01, 0.05, 0.01, 0.05),
                      col = c("q01", "q05", "q99", "q95"))
  by_group(fc, function(d) do.call(rbind, lapply(seq_len(nrow(specs)), function(s) {
    q <- d[[specs$col[s]]]
    hit <- if (specs$side[s] == "long") d$y < q else d$y > q
    k <- kupiec_test(hit, specs$alpha[s])
    ch <- christoffersen_test(hit, specs$alpha[s])
    data.frame(side = specs$side[s], alpha = specs$alpha[s], n = length(hit),
               violations = sum(hit), expected = length(hit) * specs$alpha[s],
               rate = mean(hit), kupiec_p = k[["p"]], ind_p = ch[["p_ind"]],
               cc_p = ch[["p_cc"]], mean_var_pct = 100 * mean(abs(q)))
  })))
}

# Quantile loss of the long-side VaR forecasts, with DM tests against the main model.
quantile_loss_table <- function(fc) {
  ref <- fc[fc$model == MAIN_MODEL, ]
  specs <- data.frame(alpha = c(0.01, 0.05), col = c("q01", "q05"))
  by_group(fc, function(d) {
    r <- ref[ref$ticker == d$ticker[1], ]
    do.call(rbind, lapply(seq_len(nrow(specs)), function(s) {
      a <- specs$alpha[s]
      l <- tick_loss(d$y, d[[specs$col[s]]], a)
      l_ref <- tick_loss(r$y, r[[specs$col[s]]], a)
      dm <- dm_test(l, l_ref)
      data.frame(alpha = a, tick_loss_bp = 1e4 * mean(l), ratio_vs_main = mean(l) / mean(l_ref),
                 dm_stat_vs_main = dm[["stat"]], dm_p_vs_main = dm[["p"]],
                 mean_var_pct = 100 * mean(abs(d[[specs$col[s]]])))
    }))
  })
}

interval_coverage <- function(fc) {
  by_group(fc, function(d) {
    hit <- d$y < d$q025 | d$y > d$q975
    k <- kupiec_test(hit, 0.05)
    ch <- christoffersen_test(hit, 0.05)
    data.frame(n = nrow(d), coverage = 1 - mean(hit), below = sum(d$y < d$q025),
               above = sum(d$y > d$q975), kupiec_p = k[["p"]], cc_p = ch[["p_cc"]],
               mean_width = mean(d$q975 - d$q025))
  })
}

basel_table <- function(fc) {
  by_group(fc, function(d) {
    b <- basel_traffic_light(d$y < d$q01)
    data.frame(green = unname(b$share["green"]), yellow = unname(b$share["yellow"]),
               red = unname(b$share["red"]), max_exceptions_250d = b$max)
  })
}

es_table <- function(fc) {
  by_group(fc, function(d) {
    r <- es_backtest(d$y, d$q025, d$es025, d$sigma)
    data.frame(violations = r[["n_viol"]], realised_over_predicted = r[["ratio"]],
               mcneil_frey_p = r[["p"]])
  })
}

# ---- Volatility forecasts ---------------------------------------------------------------
vol_accuracy <- function(fc) {
  ref <- fc[fc$model == MAIN_MODEL, ]
  by_group(fc, function(d) {
    r <- ref[ref$ticker == d$ticker[1], ]
    stopifnot(identical(r$date, d$date))
    l_q <- qlike(d$y^2, d$sigma^2)
    l_q_ref <- qlike(r$y^2, r$sigma^2)
    l_m <- (d$y^2 - d$sigma^2)^2
    l_m_ref <- (r$y^2 - r$sigma^2)^2
    dm <- dm_test(l_q, l_q_ref)
    mz <- stats::lm(I(d$y^2) ~ I(d$sigma^2))
    data.frame(qlike = mean(l_q), d_qlike_vs_main = mean(l_q) - mean(l_q_ref),
               dm_stat_vs_main = dm[["stat"]], dm_p_vs_main = dm[["p"]],
               mse_ratio_vs_main = mean(l_m) / mean(l_m_ref),
               mz_r2 = summary(mz)$r.squared)
  })
}

# ---- Return (mean) forecasts --------------------------------------------------------
mean_accuracy <- function(fc) {
  hs <- fc[fc$model == "Hist. Sim.", ]
  mods <- c("OHIT-EGARCH", "OHIT-EGARCH (HDAIC)", "OHIT-Dynamic", "ARMA-EGARCH", "EGARCH",
            "Hist. Sim.")
  out <- by_group(fc[fc$model %in% mods, ], function(d) {
    pm <- hs$mu[hs$ticker == d$ticker[1]] # prevailing (rolling-window) mean
    cw <- clark_west_test(d$y, 0, d$mu)
    data.frame(rmse_pct = 100 * sqrt(mean((d$y - d$mu)^2)),
               mae_pct = 100 * mean(abs(d$y - d$mu)),
               r2os_vs_zero_pct = 100 * r2_os(d$y, d$mu, 0),
               cw_p_vs_zero = cw[["p"]],
               r2os_vs_prevailing_mean_pct = 100 * r2_os(d$y, d$mu, pm),
               sign_hit_rate = mean(sign(d$mu) == sign(d$y)))
  })
  out$model <- as.character(out$model)
  out$model[out$model == "Hist. Sim."] <- "Prevailing mean"
  out$model[out$model == "EGARCH"] <- "Constant mean (EGARCH MLE)"
  out
}

# ---- Selection and parameter diagnostics -------------------------------------------
selection_summary <- function(dg) {
  do.call(rbind, lapply(split(dg, dg$ticker), function(d) {
    pick <- d$vars_hdbic
    top <- sort(table(pick), decreasing = TRUE)
    per_refit <- d$vars_hdbic[!duplicated(d$refit_t)] # one row per weekly re-estimation
    disp_top <- sort(table(d$vars_dispersion), decreasing = TRUE)
    vix_only <- grepl("^VIX_Lag[0-9]+$", d$vars_dispersion)   # single selected term, a VIX lag
    dyn <- prop.table(table(factor(d$dyn_choice,
                                   levels = c("eGARCH", "sGARCH", "gjrGARCH", "Const. var."))))
    data.frame(
      ticker = d$ticker[1],
      top_hdbic_factor = names(top)[1], top_hdbic_share = as.numeric(top[1]) / nrow(d),
      hdbic_pick_change_share = mean(per_refit[-1] != per_refit[-length(per_refit)]),
      hdbic_mean_n_selected = mean(lengths(strsplit(d$vars_hdbic, "|", fixed = TRUE))),
      hdaic_mean_n_selected = mean(d$n_hdaic, na.rm = TRUE),
      share_arma00_main = mean(d$arma_main == "(0,0)", na.rm = TRUE),
      share_arch_lm_reject = mean(d$arch_lm_p < 0.05, na.rm = TRUE),
      dyn_eGARCH = dyn[["eGARCH"]], dyn_sGARCH = dyn[["sGARCH"]],
      dyn_gjrGARCH = dyn[["gjrGARCH"]], dyn_const_var = dyn[["Const. var."]],
      egarch_alpha1_leverage_median = stats::median(d$eg_alpha1, na.rm = TRUE),
      share_alpha1_negative = mean(d$eg_alpha1 < 0, na.rm = TRUE),
      egarch_gamma1_size_median = stats::median(d$eg_gamma1, na.rm = TRUE),
      egarch_beta1_median = stats::median(d$eg_beta1, na.rm = TRUE),
      skew_t_shape_median = stats::median(d$eg_shape, na.rm = TRUE),
      skew_t_skew_median = stats::median(d$eg_skew, na.rm = TRUE),
      top_dispersion_factor = names(disp_top)[1],
      top_dispersion_share = as.numeric(disp_top[1]) / nrow(d),
      share_vix_in_variance = mean(grepl("(^|[|])VIX_", d$vars_dispersion)),
      share_variance_pick_beats_null = if (is.null(d$tw_beats_null)) NA_real_ else
        mean(as.logical(d$tw_beats_null), na.rm = TRUE),
      share_twohit_kept_nested = if (is.null(d$tw_nested)) NA_real_ else
        mean(as.logical(d$tw_nested), na.rm = TRUE),
      variance_coef_median_when_vix = stats::median(d$tw_vxreg1[vix_only], na.rm = TRUE)
    )
  }))
}

family_selection <- function(dg) {
  fams <- unname(FACTOR_FAMILIES)
  do.call(rbind, lapply(split(dg, dg$ticker), function(d) {
    sets <- strsplit(ifelse(is.na(d$vars_hdaic), "", d$vars_hdaic), "|", fixed = TRUE)
    fam_sets <- lapply(sets, function(s) unique(factor_family(s)))
    bic_fam <- factor_family(d$vars_hdbic)
    var_sets <- lapply(strsplit(ifelse(is.na(d$vars_dispersion), "", d$vars_dispersion), "|",
                                fixed = TRUE), function(s) unique(factor_family(s)))
    data.frame(ticker = d$ticker[1], family = fams,
               share_hdbic = vapply(fams, function(f) mean(bic_fam == f, na.rm = TRUE), 0),
               share_hdaic = vapply(fams, function(f) mean(vapply(fam_sets, function(s)
                 f %in% s, TRUE)), 0),
               share_variance = vapply(fams, function(f) mean(vapply(var_sets, function(s)
                 f %in% s, TRUE)), 0))
  }))
}

top_factors <- function(dg, n = 8) {
  do.call(rbind, lapply(split(dg, dg$ticker), function(d) {
    tb <- sort(table(d$vars_hdbic), decreasing = TRUE)
    k <- min(n, length(tb))
    data.frame(ticker = d$ticker[1], rank = seq_len(k), factor = names(tb)[seq_len(k)],
               share_of_days = as.numeric(tb[seq_len(k)]) / nrow(d))
  }))
}

# fallback codes: 1 = GARCH-N with the same mean at a re-estimation, 2 = Gaussian with the
# window's mean and sd, 3 = unexpected error, 4 = off-schedule re-estimation (the frozen
# model's forecast failed the sanity check; the forecast comes from the re-estimated model)
fallback_table <- function(fc) {
  by_group(fc, function(d) data.frame(
    days = nrow(d), offschedule_reestimations = sum(d$fallback == 4),
    garch_n_fallback = sum(d$fallback == 1), window_gaussian = sum(d$fallback == 2),
    error_days = sum(d$fallback == 3)))
}

# ---- Twohit-EGARCH against the main model, in and outside the COVID crash ------------
CRISIS <- as.Date(c("2020-02-20", "2020-06-30"))   # the COVID crash and its aftermath

twohit_comparison <- function(fc, model = "Twohit-EGARCH") {
  do.call(rbind, lapply(split(fc, fc$ticker, drop = TRUE), function(d) {
    a <- d[d$model == MAIN_MODEL, ]
    b <- d[d$model == model, ]
    if (!nrow(b)) return(NULL)
    stopifnot(identical(a$date, b$date))
    crisis <- a$date >= CRISIS[1] & a$date <= CRISIS[2]
    cmp <- function(k) {                       # 99% tick loss, Twohit relative to main
      la <- tick_loss(a$y[k], a$q01[k], 0.01)
      lb <- tick_loss(b$y[k], b$q01[k], 0.01)
      c(ratio = mean(lb) / mean(la), p = dm_test(lb, la)[["p"]])
    }
    all <- cmp(rep(TRUE, nrow(a)))
    out <- cmp(!crisis)
    inn <- cmp(crisis)
    ratio <- b$sigma / a$sigma
    data.frame(ticker = as.character(d$ticker[1]),
               tick99_ratio = all[["ratio"]], tick99_dm_p = all[["p"]],
               tick99_ratio_outside_crisis = out[["ratio"]],
               tick99_dm_p_outside_crisis = out[["p"]],
               tick99_ratio_crisis = inn[["ratio"]], tick99_dm_p_crisis = inn[["p"]],
               crisis_days = sum(crisis),
               peak_sigma_ratio = max(ratio),
               peak_sigma_ratio_date = as.character(a$date[which.max(ratio)]),
               sigma_cor_outside_crisis = stats::cor(a$sigma[!crisis], b$sigma[!crisis]))
  }))
}

# ---- Headline table: one row per model across the three stocks --------------------------
headline_table <- function(vb, ql, bt, es) {
  passes <- function(d) sum(d$kupiec_p >= 0.05 & d$cc_p >= 0.05)
  rel_loss <- function(m, ratio) {
    if (m == MAIN_MODEL) return("(reference)")
    x <- round(100 * (mean(ratio) - 1), 1) + 0          # + 0 turns -0 into 0
    if (x == 0) "0.0%" else sprintf("%+.1f%%", x)
  }
  rows <- lapply(MODEL_ORDER, function(m) {
    v1 <- vb[vb$model == m & vb$side == "long" & vb$alpha == 0.01, ]
    v5 <- vb[vb$model == m & vb$side == "long" & vb$alpha == 0.05, ]
    e <- es[es$model == m, ]
    q <- ql[ql$model == m & ql$alpha == 0.01, ]
    data.frame(
      Model = m,
      `99% VaR exceptions` = paste(v1$violations, collapse = " / "),
      `99% VaR passes` = sprintf("%d of %d", passes(v1), nrow(v1)),
      `95% VaR passes` = sprintf("%d of %d", passes(v5), nrow(v5)),
      `Basel red-zone days` = sprintf("%.1f%%", 100 * mean(bt$red[bt$model == m])),
      `97.5% ES passes` = sprintf("%d of %d", sum(e$mcneil_frey_p >= 0.05), nrow(e)),
      `99% quantile loss vs main` = rel_loss(m, q$ratio_vs_main),
      check.names = FALSE, stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

# ---- Driver ---------------------------------------------------------------------------
# Writes the full-precision csv and a rounded markdown copy; returns the unrounded table.
write_table <- function(df, name, digits = 4) {
  rownames(df) <- NULL
  utils::write.csv(df, file.path("output/tables", paste0(name, ".csv")), row.names = FALSE)
  rounded <- df
  num <- vapply(rounded, is.numeric, TRUE)
  rounded[num] <- lapply(rounded[num], function(x) signif(x, digits))
  writeLines(knitr::kable(rounded, format = "pipe"),
             file.path("output/tables", paste0(name, ".md")))
  invisible(df)
}

run_evaluation <- function(tickers) {
  fc <- load_forecasts(tickers)
  dg <- load_diagnostics(tickers)
  # every model must be evaluated on exactly the same days within each ticker
  counts <- tapply(fc$date, list(fc$ticker, fc$model), length)
  stopifnot(all(apply(counts, 1, function(r) length(unique(r)) == 1)))
  vb <- write_table(var_backtests(fc), "var_backtests")
  ql <- write_table(quantile_loss_table(fc), "var_quantile_loss")
  write_table(interval_coverage(fc), "interval_coverage_95")
  bt <- write_table(basel_table(fc), "basel_traffic_light")
  es <- write_table(es_table(fc), "es_backtest")
  write_table(headline_table(vb, ql, bt, es), "headline")
  write_table(vol_accuracy(fc), "volatility_accuracy")
  write_table(mean_accuracy(fc), "return_accuracy")
  write_table(selection_summary(dg), "selection_summary")
  write_table(family_selection(dg), "factor_family_selection")
  write_table(top_factors(dg), "top_factors_hdbic")
  write_table(fallback_table(fc), "fallbacks")
  write_table(twohit_comparison(fc), "twohit_vs_main")
  message("Evaluation tables written to output/tables/")
}
