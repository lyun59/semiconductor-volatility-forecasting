#!/usr/bin/env Rscript
# End-to-end pipeline.
#
#   Rscript run_all.R                 # data -> insample -> rolling -> evaluate -> figures
#   Rscript run_all.R evaluate        # one stage: data | insample | rolling | evaluate |
#                                     #            figures | benchmark | refitcheck
#   Rscript run_all.R all --cores=4   # limit parallel workers (default: all cores but one)
#
# The rolling stage re-estimates every model weekly over 2,118 out-of-sample days per stock
# (1-1.5 hours on an 8-core laptop). It checkpoints to output/cache/, so an interrupted run
# resumes where it stopped. Its outputs in output/forecasts/ are committed, so the evaluate
# and figures stages run in seconds from a fresh clone without downloading any data.
# Two checks run only on request: benchmark (timing of fixed vs dynamic model selection)
# and refitcheck (weekly vs daily re-estimation on NVDA's first 100 out-of-sample days).

args <- commandArgs(trailingOnly = TRUE)
stage <- if (length(args) && !startsWith(args[1], "--")) args[1] else "all"
cores_arg <- grep("^--cores=", args, value = TRUE)
CORES <- if (length(cores_arg)) as.integer(sub("--cores=", "", cores_arg)) else
  max(1L, parallel::detectCores() - 1L)

suppressPackageStartupMessages({
  library(xts)
  library(rugarch)
  library(forecast)
})
for (f in list.files("R", pattern = "\\.R$", full.names = TRUE)) source(f)

CFG <- list(
  from = "2015-01-01",
  to = "2026-03-31",            # quantmod's `to` is exclusive: last day is 2026-03-30
  tickers = c("NVDA", "TSM", "MU"),
  window = 504,                 # two trading years
  refit_every = 5,              # re-estimate weekly, re-filter daily (1 = daily re-estimation)
  lags = 1:5,
  decision_end = "2017-06-30"   # ADF transformation decisions use data up to here only
)
for (d in c("output/tables", "output/forecasts", "output/figures", "output/cache")) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}
run <- function(s) stage %in% c("all", s)
needs_data <- stage %in% c("all", "data", "insample", "rolling", "benchmark", "refitcheck")

# ---- 1. Data and features ----------------------------------------------------------------
if (needs_data && (run("data") || !file.exists("output/cache/model_data.rds"))) {
  prices <- download_prices(from = CFG$from, to = CFG$to)
  built <- build_model_data(prices, read_event_calendar(), CFG$tickers, CFG$lags,
                            CFG$decision_end)
  saveRDS(list(prices = prices, data = built$data), "output/cache/model_data.rds")
  utils::write.csv(built$transformations, "output/tables/feature_transformations.csv",
                   row.names = FALSE)
  summ <- do.call(rbind, lapply(names(built$data), function(tk) {
    d <- built$data[[tk]]
    data.frame(ticker = tk, first_day = min(d$date), last_day = max(d$date), n_obs = nrow(d),
               n_predictors = ncol(d) - 2, n_oos = nrow(d) - CFG$window,
               first_oos_day = d$date[CFG$window + 1])
  }))
  utils::write.csv(summ, "output/tables/data_summary.csv", row.names = FALSE)
  print(summ)
}
if (needs_data) DATA <- readRDS("output/cache/model_data.rds")

# ---- 2. In-sample analysis of the first training window -----------------------------
if (run("insample")) {
  run_insample(DATA$data, CFG$window)
}

# ---- 3. Rolling out-of-sample forecasts --------------------------------------------
if (run("rolling")) {
  for (tk in CFG$tickers) {
    res <- run_rolling(DATA$data[[tk]], tk, window = CFG$window,
                       refit_every = CFG$refit_every, cores = CORES)
    utils::write.csv(res$forecasts, gzfile(sprintf("output/forecasts/%s_forecasts.csv.gz", tk)),
                     row.names = FALSE)
    utils::write.csv(res$diagnostics,
                     gzfile(sprintf("output/forecasts/%s_diagnostics.csv.gz", tk)),
                     row.names = FALSE)
  }
}

# ---- 4. Evaluation and backtests ---------------------------------------------------
if (run("evaluate")) {
  run_evaluation(CFG$tickers)
}

# ---- 5. Figures ----------------------------------------------------------------------
if (run("figures")) {
  make_figures(CFG$tickers)
}

# ---- 6. Compute cost of fixed vs dynamic model selection (on request only) ----------
if (stage == "benchmark") {
  bench <- do.call(rbind, lapply(CFG$tickers, function(tk) {
    message("Timing re-estimations for ", tk, " ...")
    cbind(ticker = tk, benchmark_selection(DATA$data[[tk]], CFG$window, n_windows = 25))
  }))
  write_table(bench, "benchmark_windows")
  write_table(summarise_benchmark(bench), "benchmark_fixed_vs_dynamic")
}

# ---- 7. Weekly vs daily re-estimation, NVDA's first 100 days (on request only) ------
if (stage == "refitcheck") {
  write_table(refit_schedule_check(DATA$data[["NVDA"]], "NVDA", CFG$window, n_days = 100,
                                   cores = CORES), "refit_schedule_check")
}

writeLines(capture.output(sessionInfo()), "output/sessionInfo.txt")
