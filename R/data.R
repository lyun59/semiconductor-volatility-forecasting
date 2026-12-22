# Data acquisition ---------------------------------------------------------------------
#
# Daily OHLCV data come from Yahoo Finance via quantmod and are cached as CSV files in
# data/raw/ (git-ignored: Yahoo's terms do not allow redistribution). Delete the cache or
# call with refresh = TRUE to re-download.

YAHOO_SYMBOLS <- c(
  NVDA    = "NVDA",       # NVIDIA (target)
  TSM     = "TSM",        # TSMC ADR (target)
  MU      = "MU",         # Micron (target)
  TNX     = "^TNX",       # CBOE 10-year Treasury yield index
  DXY     = "DX-Y.NYB",   # US dollar index
  WTI     = "CL=F",       # WTI crude oil front-month future
  VIX     = "^VIX",       # CBOE volatility index
  NASDAQ  = "^IXIC",      # Nasdaq Composite
  SAMSUNG = "005930.KS",  # Samsung Electronics (KRX)
  SKHYNIX = "000660.KS",  # SK hynix (KRX)
  TSMC_TW = "2330.TW"     # TSMC (TWSE)
)

download_prices <- function(symbols = YAHOO_SYMBOLS, from, to, dir = "data/raw",
                            refresh = FALSE) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  out <- vector("list", length(symbols))
  names(out) <- names(symbols)
  for (nm in names(symbols)) {
    f <- file.path(dir, paste0(nm, ".csv"))
    if (refresh || !file.exists(f)) {
      message("Downloading ", symbols[[nm]], " from Yahoo Finance ...")
      x <- quantmod::getSymbols(symbols[[nm]], src = "yahoo", from = from, to = to,
                                auto.assign = FALSE, warnings = FALSE)
      df <- data.frame(date = as.Date(zoo::index(x)), zoo::coredata(x))
      names(df) <- c("date", "open", "high", "low", "close", "volume", "adjusted")
      utils::write.csv(df, f, row.names = FALSE)
    }
    df <- utils::read.csv(f, colClasses = c(date = "Date"))
    out[[nm]] <- xts::xts(as.matrix(df[, -1]), order.by = df$date)
  }
  out
}

# Macro-announcement calendar ----------------------------------------------------------
#
# The raw calendars were exported from Investing.com with timestamps in Taipei time
# (UTC+8). US releases therefore look like this in the raw files:
#   CPI / NFP   08:30 ET  -> 20:30 or 21:30 Taipei, same calendar day
#   FOMC        14:00 ET  -> 02:00 or 03:00 Taipei, *next* calendar day
# The course version parsed the dates as-is, which put every FOMC decision one trading day
# late. clean_investing_calendar() converts the timestamps to US/Eastern before taking the
# date, and flags unscheduled actions (empty consensus field, e.g. the emergency cuts of
# 3 and 15 March 2020), which cannot enter a pre-announcement window without look-ahead.

clean_investing_calendar <- function(path, event, date_format = c("mdy", "dmy")) {
  date_format <- match.arg(date_format)
  raw <- utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE,
                         fileEncoding = "UTF-8-BOM")
  date_str <- trimws(sub("\\(.*\\)", "", raw[[1]]))
  stamp <- paste(date_str, raw[[2]])
  orders <- if (date_format == "mdy") "mdy HM" else "dmy HM"
  t_taipei <- lubridate::parse_date_time(stamp, orders = orders, tz = "Asia/Taipei")
  t_et <- lubridate::with_tz(t_taipei, "America/New_York")
  consensus <- trimws(as.character(raw[[4]]))
  out <- data.frame(
    event = event,
    date_et = as.Date(format(t_et, "%Y-%m-%d")),
    time_et = format(t_et, "%H:%M"),
    scheduled = !(is.na(consensus) | consensus == ""),
    stringsAsFactors = FALSE
  )
  out <- out[!duplicated(out$date_et), ]
  out[order(out$date_et), ]
}

build_event_calendar <- function(cpi_path, nfp_path, fomc_path,
                                 out_path = "data/events/macro_event_calendar.csv") {
  cal <- rbind(
    clean_investing_calendar(cpi_path, "CPI", "mdy"),
    clean_investing_calendar(nfp_path, "NFP", "mdy"),
    clean_investing_calendar(fomc_path, "FOMC", "dmy")
  )
  utils::write.csv(cal, out_path, row.names = FALSE)
  invisible(cal)
}

read_event_calendar <- function(path = "data/events/macro_event_calendar.csv") {
  cal <- utils::read.csv(path, colClasses = c(date_et = "Date"), stringsAsFactors = FALSE)
  cal$scheduled <- as.logical(cal$scheduled)
  cal
}
