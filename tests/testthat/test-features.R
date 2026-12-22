# Synthetic markets on different calendars, so the tests need no network access.
fake_prices <- function(seed = 1) {
  set.seed(seed)
  days <- seq(as.Date("2015-01-01"), as.Date("2018-12-31"), by = "day")
  wd <- days[!format(days, "%u") %in% c("6", "7")]
  us_holidays <- wd[seq(17, length(wd), by = 61)]      # weekdays the US is shut
  asia_holidays <- wd[seq(29, length(wd), by = 47)]    # weekdays Asia is shut
  us <- setdiff(wd, us_holidays)
  asia <- setdiff(wd, asia_holidays)
  mk <- function(dates, start = 100) {
    dates <- as.Date(dates)
    p <- start * exp(cumsum(stats::rnorm(length(dates), 0, 0.01)))
    xts::xts(cbind(open = p, high = p, low = p, close = p,
                   volume = round(stats::runif(length(dates), 1e6, 2e6)), adjusted = p),
             order.by = dates)
  }
  out <- lapply(YAHOO_SYMBOLS, function(s) NULL)
  for (nm in c("NVDA", "TSM", "MU", "TNX", "DXY", "WTI", "VIX", "NASDAQ")) out[[nm]] <- mk(us)
  for (nm in c("SAMSUNG", "SKHYNIX", "TSMC_TW")) out[[nm]] <- mk(asia)
  out
}

fake_events <- function() {
  data.frame(event = rep(c("CPI", "NFP", "FOMC"), each = 4),
             date_et = as.Date(c("2016-02-10", "2016-05-11", "2017-03-15", "2018-06-12",
                                 "2016-03-04", "2016-09-02", "2017-06-02", "2018-02-02",
                                 "2016-03-16", "2016-12-14", "2017-06-14", "2018-03-21")),
             time_et = "08:30", scheduled = TRUE)
}

test_that("no feature uses information from after the previous US close", {
  prices <- fake_prices()
  base <- build_model_data(prices, fake_events(), c("NVDA", "TSM", "MU"),
                           decision_end = "2016-06-30")$data
  cutoff <- as.Date("2017-09-15")
  shocked <- lapply(prices, function(x) {
    if (is.null(x)) return(x)
    later <- zoo::index(x) > cutoff
    x[later, ] <- x[later, ] * exp(stats::rnorm(sum(later), 0, 0.2)) # scramble the future
    x
  })
  pert <- build_model_data(shocked, fake_events(), c("NVDA", "TSM", "MU"),
                           decision_end = "2016-06-30")$data
  for (tk in names(base)) {
    b <- base[[tk]]; p <- pert[[tk]]
    next_day <- min(b$date[b$date > cutoff]) # predictors dated t use data up to t-1 only
    rows <- b$date <= next_day
    expect_equal(as.matrix(p[rows, -(1:2)]), as.matrix(b[rows, -(1:2)]), info = tk)
    expect_equal(p[b$date <= cutoff, 2], b[b$date <= cutoff, 2], info = tk)
    expect_false(isTRUE(all.equal(p[b$date == next_day, 2], b[b$date == next_day, 2])))
  }
})

test_that("as-of alignment takes the last observation dated on or before each US day", {
  prices <- fake_prices()
  us <- as.Date(zoo::index(prices$NVDA))
  tw <- prices$TSMC_TW[, "adjusted"]
  tw_dates <- as.Date(zoo::index(tw))
  brute <- vapply(us, function(d) {
    k <- which(tw_dates <= d)
    if (length(k)) as.numeric(tw[max(k)]) else NA_real_
  }, numeric(1))
  expect_equal(asof_align(tw, us), brute)
  # so an Asian day that falls on a US holiday is folded into the next US day's return
  folded <- setdiff(tw_dates, us)
  expect_gt(length(folded), 0)
})

test_that("event dummies mark the day before, the day of, and the day after a release", {
  dates <- as.Date("2016-03-01") + 0:20
  v <- event_dummy(dates, as.Date("2016-03-10"))
  expect_equal(dates[v == 1], as.Date(c("2016-03-09", "2016-03-10", "2016-03-11")))
  # a release on a non-trading day maps to the next trading day
  v2 <- event_dummy(dates[-10], as.Date("2016-03-10"))
  expect_equal(dates[-10][v2 == 1], as.Date(c("2016-03-09", "2016-03-11", "2016-03-12")))
})

test_that("Investing.com timestamps in Taipei time are converted to US Eastern dates", {
  tmp <- tempfile(fileext = ".csv")
  writeLines(c("Release date,Time,Actual,Forecast,Previous",
               "30-Apr-26,02:00,3.75%,3.75%,3.75%",     # FOMC 29 Apr 2026 14:00 EDT
               "11-Dec-25,03:00,3.75%,3.75%,4.00%",     # FOMC 10 Dec 2025 14:00 EST
               "16-Mar-20,05:00,0.25%,,1.25%"), tmp)    # emergency cut, Sun 15 Mar 2020
  cal <- clean_investing_calendar(tmp, "FOMC", "dmy")
  expect_equal(cal$date_et, as.Date(c("2020-03-15", "2025-12-10", "2026-04-29")))
  expect_equal(cal$time_et, c("17:00", "14:00", "14:00"))
  expect_equal(cal$scheduled, c(FALSE, TRUE, TRUE))

  writeLines(c("Release date,Time,Actual,Forecast,Previous",
               "\"May 12, 2026 (Apr)\",20:30,0.40%,0.30%,0.20%",
               "\"Feb 13, 2026 (Jan)\",21:30,0.30%,0.30%,0.20%"), tmp)
  cal <- clean_investing_calendar(tmp, "CPI", "mdy")
  expect_equal(cal$date_et, as.Date(c("2026-02-13", "2026-05-12")))
  expect_equal(cal$time_et, c("08:30", "08:30"))
})
