# Twohit-EGARCH: the second (dispersion) stage and its use in the variance equation.

sim_dispersion <- function(n = 504, p = 20, seed = 1) {
  set.seed(seed)
  vix <- exp(log(18) + as.numeric(stats::filter(stats::rnorm(n, 0, 0.08), 0.97,
                                                method = "recursive")))
  X <- matrix(stats::rnorm(n * (p - 2)), n, p - 2)
  colnames(X) <- c("NASDAQ_Lag1", paste0("x", seq_len(p - 3)))
  X <- cbind(VIX_Lag1 = vix, X, CPI_Event = as.numeric(seq_len(n) %% 21 == 0))
  # the scale of the error depends on the VIX level and on the size (not the sign) of the
  # Nasdaq return; the mean has no predictor at all
  log_var <- -9 + 3 * (log(vix) - log(18)) + 1.5 * abs(X[, "NASDAQ_Lag1"])
  list(e = exp(0.5 * log_var) * stats::rnorm(n), X = X)
}

test_that("the dispersion design measures size: |x|, log VIX, events unchanged", {
  X <- cbind(VIX_Lag1 = c(10, 20, 40), NASDAQ_Lag1 = c(-0.02, 0.01, 0),
             FOMC_Event = c(0, 1, 0))
  Z <- dispersion_design(X)
  expect_equal(Z[, "VIX_Lag1"], log(c(10, 20, 40)))
  expect_equal(Z[, "NASDAQ_Lag1"], c(0.02, 0.01, 0))
  expect_equal(Z[, "FOMC_Event"], c(0, 1, 0))
})

test_that("OHIT on log squared residuals recovers the variance drivers, and only them", {
  for (seed in 1:5) {
    d <- sim_dispersion(seed = seed)
    sel <- dispersion_selection(d$e, d$X, criterion = "HDBIC")
    expect_setequal(sel$names, c("VIX_Lag1", "NASDAQ_Lag1"))
    expect_true(sel$beats_null)
  }
})

test_that("with no variance driver one regressor is still forced in, but flagged", {
  d <- sim_dispersion(seed = 3)
  e <- stats::rnorm(nrow(d$X), 0, 0.02)                 # homoscedastic errors
  sel <- dispersion_selection(e, d$X, criterion = "HDBIC")
  expect_length(sel$selected, 1)
  expect_false(sel$beats_null)
  expect_length(ohit(log(e^2), dispersion_design(d$X), include_null = TRUE)$selected, 0)
})

test_that("variance regressors are standardised on the window and aligned with day t", {
  window <- 504; s <- 505
  d <- sim_dispersion(n = 560, seed = 7)
  md <- data.frame(date = seq_len(560), y = d$e, d$X, check.names = FALSE)
  rows <- (s - window):(s - 1)
  vcol <- which(colnames(d$X) == "VIX_Lag1")
  b <- build_object("Twohit-EGARCH", "eGARCH", "norm", c(0L, 0L), integer(0),
                    md$y[rows], d$X[rows, ], md, s, window, vcols = vcol)
  obj <- b$obj
  skip_if(obj$kind != "garch" || obj$fallback != 0L, "EGARCH fit did not converge")

  # centre and scale come from the estimation window only
  z <- log(md$VIX_Lag1)
  expect_equal(unname(obj$vcenter), mean(z[rows]))
  expect_equal(unname(obj$vscale), stats::sd(z[rows]))

  # the forecast for day s equals rugarch's own one-step forecast with vregfor = day s's
  # (already lagged) regressor value
  v <- (z - mean(z[rows])) / stats::sd(z[rows])
  spec <- make_spec("eGARCH", c(0L, 0L), NULL, "norm", fixed = obj$pars,
                    V = matrix(v[rows]))
  one_step <- function(vnext) rugarch::ugarchforecast(spec, data = md$y[rows], n.ahead = 1,
    external.forecasts = list(vregfor = matrix(vnext)))
  fc <- one_step(v[s])
  r <- predict_object(obj, md, s, window)
  expect_equal(r$sigma, as.numeric(rugarch::sigma(fc)), tolerance = 1e-8)
  expect_equal(r$mu, as.numeric(rugarch::fitted(fc)), tolerance = 1e-8)
  # ... and a one-day misalignment would show
  expect_gt(abs(r$sigma / as.numeric(rugarch::sigma(one_step(v[s - 1]))) - 1), 1e-4)
})

test_that("Twohit starts from the nested model and never ends below its likelihood", {
  window <- 504; s <- 505
  d <- sim_dispersion(n = 560, seed = 7)
  md <- data.frame(date = seq_len(560), y = d$e, d$X, check.names = FALSE)
  rows <- (s - window):(s - 1)
  vcol <- which(colnames(d$X) == "VIX_Lag1")
  nested <- fit_garch(make_spec("eGARCH", c(0L, 0L), NULL, "norm"), md$y[rows])
  skip_if(is.null(nested), "EGARCH fit did not converge")
  b <- build_object("Twohit-EGARCH", "eGARCH", "norm", c(0L, 0L), integer(0), md$y[rows],
                    d$X[rows, ], md, s, window, vcols = vcol, nested = nested)
  expect_identical(b$obj$fallback, 0L)
  if (is.null(b$fit)) {
    expect_true(b$obj$nested)
  } else {
    expect_gte(rugarch::likelihood(b$fit), rugarch::likelihood(nested))
  }

  # if the optimiser fails, the nested solution (variance coefficient zero) is kept and its
  # forecast is exactly the nested model's
  real_fit <- fit_garch
  assign("fit_garch", function(spec, y)
    if (spec@model$modelinc[["vxreg"]] > 0) NULL else real_fit(spec, y), envir = globalenv())
  withr::defer(assign("fit_garch", real_fit, envir = globalenv()))
  b0 <- build_object("Twohit-EGARCH", "eGARCH", "norm", c(0L, 0L), integer(0), md$y[rows],
                     d$X[rows, ], md, s, window, vcols = vcol, nested = nested)
  expect_true(b0$obj$nested)
  expect_identical(b0$obj$fallback, 0L)
  expect_equal(unname(b0$obj$pars[["vxreg1"]]), 0)
  plain <- garch_object("EGARCH", nested, "eGARCH", "norm", c(0L, 0L), integer(0))
  expect_equal(predict_object(b0$obj, md, s, window)$sigma,
               predict_object(plain, md, s, window)$sigma, tolerance = 1e-10)
})
