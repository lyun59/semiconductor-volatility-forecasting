# Feature engineering ------------------------------------------------------------------
#
# All features live on the US trading calendar of the three target stocks. Timing rule:
# the row for US date t holds the target r_t (close t-1 -> close t) and predictors that are
# known at the close of t-1:
#   * market / macro / cross-market series enter with lags 1..5 (US trading days);
#   * event dummies are contemporaneous but use *scheduled* release dates only, which are
#     public well in advance.
#
# Series from other calendars (Korea, Taiwan, bond and futures markets) are first aligned
# "as of" each US date - the last observation dated on or before t - and only then
# differenced and lagged on the US calendar. Asian closes (about 01:30-02:30 ET) precede the
# US close of the same calendar date, so the aligned return for date t is known by the US
# close of t. A return earned on a day the US market was shut (e.g. Asia trades on a US
# holiday) is folded into the next US day's return instead of being dropped or shifted.
#
# Level-type series (yield, dollar index, oil, VIX, RSI) are kept in levels or differenced
# according to an ADF test run on data up to `decision_end` only (inside the first training
# window), so the transformation itself uses no future information.

lag_vec <- function(v, k) {
  if (k == 0) return(v)
  c(rep(NA_real_, k), utils::head(v, -k))
}

# Last observation with date <= each target date (NA before the first observation).
asof_align <- function(x, dates) {
  x <- x[!is.na(x)]
  pos <- findInterval(as.numeric(as.Date(dates)), as.numeric(as.Date(zoo::index(x))))
  out <- rep(NA_real_, length(dates))
  out[pos > 0] <- as.numeric(x)[pos[pos > 0]]
  out
}

adf_decision <- function(v, dates, decision_end, alpha = 0.05) {
  use <- !is.na(v) & dates <= as.Date(decision_end)
  p <- suppressWarnings(tseries::adf.test(v[use])$p.value)
  list(decision = if (p < alpha) "level" else "diff", p_value = p)
}

# Apply the transformation for one feature on the US calendar.
transform_feature <- function(level, dates, kind, decision_end) {
  switch(kind,
    logret = list(x = c(NA, diff(log(level))), decision = "log-diff", p_value = NA_real_),
    level  = list(x = level, decision = "level", p_value = NA_real_),
    adf    = {
      d <- adf_decision(level, dates, decision_end)
      x <- if (d$decision == "level") level else c(NA, diff(level))
      list(x = x, decision = d$decision, p_value = d$p_value)
    },
    stop("unknown kind: ", kind)
  )
}

# Event dummy: 1 on the trading days (offsets relative to the release day) in `window`.
event_dummy <- function(dates, event_dates, window = -1:1) {
  v <- numeric(length(dates))
  pos <- findInterval(as.numeric(event_dates), as.numeric(dates), left.open = TRUE) + 1
  pos <- pos[pos <= length(dates)]
  for (o in window) {
    idx <- pos + o
    v[idx[idx >= 1 & idx <= length(dates)]] <- 1
  }
  v
}

COMMON_FEATURES <- list(
  US10Y   = list(series = "TNX",     kind = "adf"),
  DXY     = list(series = "DXY",     kind = "adf"),
  WTI     = list(series = "WTI",     kind = "adf"),
  VIX     = list(series = "VIX",     kind = "adf"),
  NASDAQ  = list(series = "NASDAQ",  kind = "logret"),
  SAMSUNG = list(series = "SAMSUNG", kind = "logret"),
  SKHYNIX = list(series = "SKHYNIX", kind = "logret"),
  TSMC_TW = list(series = "TSMC_TW", kind = "logret")
)

#' Build the modelling data set for each target stock.
#' @return list with one data.frame per ticker (column 1 = date, column 2 = target return,
#'   remaining columns = candidate predictors) and a table of transformation decisions.
build_model_data <- function(prices, events, tickers, lags = 1:5,
                             decision_end = "2017-06-30", event_window = -1:1) {
  # Master calendar: days on which all target stocks traded
  us_dates <- as.Date(Reduce(intersect, lapply(prices[tickers], function(x)
    as.numeric(zoo::index(x)[!is.na(x[, "adjusted"])]))))
  us_dates <- sort(us_dates)

  decisions <- list()
  common <- list()
  for (f in names(COMMON_FEATURES)) {
    spec <- COMMON_FEATURES[[f]]
    level <- asof_align(prices[[spec$series]][, "adjusted"], us_dates)
    tr <- transform_feature(level, us_dates, spec$kind, decision_end)
    decisions[[f]] <- data.frame(feature = f, source = YAHOO_SYMBOLS[[spec$series]],
                                 transform = tr$decision, adf_p = tr$p_value)
    for (k in lags) common[[paste0(f, "_Lag", k)]] <- lag_vec(tr$x, k)
  }

  sched <- events[events$scheduled, ]
  ev <- list(
    CPI_Event  = event_dummy(us_dates, sched$date_et[sched$event == "CPI"], event_window),
    NFP_Event  = event_dummy(us_dates, sched$date_et[sched$event == "NFP"], event_window),
    FOMC_Event = event_dummy(us_dates, sched$date_et[sched$event == "FOMC"], event_window)
  )

  out <- list()
  for (tk in tickers) {
    px <- prices[[tk]]
    adj <- asof_align(px[, "adjusted"], us_dates)
    vol <- asof_align(px[, "volume"], us_dates)
    ret <- c(NA, diff(log(adj)))

    rsi <- as.numeric(TTR::RSI(adj, n = 14))
    dev <- adj / as.numeric(TTR::SMA(adj, n = 200)) - 1
    vlr <- c(NA, diff(log(vol)))
    vlr[!is.finite(vlr) & !is.na(vlr)] <- 0

    stock_feats <- list(
      RSI    = transform_feature(rsi, us_dates, "adf", decision_end),
      DEV200 = transform_feature(dev, us_dates, "level", decision_end),
      VOL    = transform_feature(vlr, us_dates, "level", decision_end)
    )
    own <- list()
    for (f in names(stock_feats)) {
      decisions[[paste(tk, f)]] <- data.frame(
        feature = paste0(tk, "_", f), source = tk,
        transform = stock_feats[[f]]$decision, adf_p = stock_feats[[f]]$p_value)
      for (k in lags) own[[paste0(tk, "_", f, "_Lag", k)]] <- lag_vec(stock_feats[[f]]$x, k)
    }

    df <- data.frame(date = us_dates, y = ret, common, ev, own, check.names = FALSE)
    names(df)[2] <- paste0(tk, "_Ret")
    df <- df[stats::complete.cases(df), ]
    rownames(df) <- NULL
    out[[tk]] <- df
  }
  list(data = out, transformations = do.call(rbind, decisions))
}
