test_that("daily forecasts continue the estimation-window filter instead of restarting it", {
  set.seed(5)
  n <- 520
  omega <- 1e-5; alpha <- 0.08; beta <- 0.9
  h <- numeric(n); e <- numeric(n); h[1] <- omega / (1 - alpha - beta)
  for (i in seq_len(n)) {
    if (i > 1) h[i] <- omega + alpha * e[i - 1]^2 + beta * h[i - 1]
    e[i] <- sqrt(h[i]) * stats::rnorm(1)
  }
  md <- data.frame(date = seq_len(n), y = e)
  s <- 505
  fit <- fit_garch(make_spec("sGARCH", c(0L, 0L), NULL, "norm"), md$y[(s - 504):(s - 1)])
  skip_if(is.null(fit), "GARCH fit did not converge")
  obj <- garch_object("GARCH-N", fit, "sGARCH", "norm", c(0L, 0L), integer(0))
  r_s <- predict_object(obj, md, s, 504)             # estimation day
  obj$start <- s - 504
  r_next <- predict_object(obj, md, s + 1, 504)      # next day, frozen parameters
  p <- obj$pars
  one_step <- sqrt(p[["omega"]] + p[["alpha1"]] * (md$y[s] - p[["mu"]])^2 +
                     p[["beta1"]] * r_s$sigma^2)
  expect_equal(r_next$sigma, one_step, tolerance = 1e-8)
  expect_equal(r_next$mu, unname(p[["mu"]]))
})

test_that("a forecast for day t only uses the previous `window` returns", {
  set.seed(4)
  md <- data.frame(date = seq_len(600), y = c(stats::rnorm(504, 0, 0.01), 5, stats::rnorm(95)))
  r <- predict_object(window_object("Gaussian"), md, 505, 504)
  expect_equal(r$sigma, stats::sd(md$y[1:504]))  # the outlier on day 505 is not used
  expect_equal(r$mu, mean(md$y[1:504]))
  expect_equal(r$pit, stats::pnorm(5, r$mu, r$sigma))
})

test_that("RiskMetrics is a causal EWMA filter", {
  y <- c(rep(0.01, 50), 0.2, rep(0.01, 10))
  rm <- riskmetrics_forecasts(y, targets = 45:61)
  expect_equal(rm$sigma[rm$t == 51], rm$sigma[rm$t == 50] *
                 sqrt(0.94 + 0.06 * 0.01^2 / rm$sigma[rm$t == 50]^2))  # day-51 shock not yet used
  expect_gt(rm$sigma[rm$t == 52], 3 * rm$sigma[rm$t == 51])            # ... but used on day 52
})
