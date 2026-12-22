test_that("Kupiec POF test", {
  hit <- c(rep(1, 10), rep(0, 990))                       # exactly the nominal 1%
  expect_equal(unname(kupiec_test(hit, 0.01)["LR"]), 0, tolerance = 1e-10)
  expect_equal(unname(kupiec_test(hit, 0.01)["p"]), 1, tolerance = 1e-10)
  expect_lt(kupiec_test(c(rep(1, 30), rep(0, 970)), 0.01)[["p"]], 1e-4)
  expect_true(is.finite(kupiec_test(rep(0, 500), 0.01)[["LR"]]))   # zero violations
})

test_that("Christoffersen test detects clustered violations", {
  set.seed(1)
  spread <- integer(1000); spread[seq(50, 1000, by = 100)] <- 1L   # 10 isolated hits
  clustered <- integer(1000); clustered[501:510] <- 1L             # 10 hits in a row
  expect_gt(christoffersen_test(spread, 0.01)[["p_ind"]], 0.5)
  expect_lt(christoffersen_test(clustered, 0.01)[["p_ind"]], 1e-6)
})

test_that("Basel traffic light counts exceptions in rolling 250-day windows", {
  hit <- integer(500); hit[c(10, 20, 30, 40, 50, 60)] <- 1L
  b <- basel_traffic_light(hit)
  expect_equal(b$max, 6)
  expect_equal(length(b$counts), 251)
  expect_equal(b$counts[1], 6)
  expect_equal(utils::tail(b$counts, 1), 0)
})

test_that("Diebold-Mariano and Clark-West tests behave sensibly", {
  set.seed(2)
  l <- stats::rexp(1000)
  expect_equal(dm_test(l, l)[["p"]], 1)
  worse <- l + 0.5 + stats::rnorm(1000, 0, 0.2)              # noisy, but 0.5 worse on average
  expect_lt(dm_test(worse, l)[["p"]], 1e-6)
  expect_gt(dm_test(worse, l)[["stat"]], 0)                 # positive: second model better
  y <- stats::rnorm(2000, 0, 0.02)
  x <- stats::rnorm(2000)
  y2 <- y + 0.004 * x                                        # predictable component
  expect_lt(clark_west_test(y2, 0, 0.004 * x)[["p"]], 0.01)
  expect_gt(clark_west_test(y, 0, 0.004 * x)[["p"]], 0.01)
})

test_that("predictive quantiles and Expected Shortfall are correct", {
  r <- predictive_row("m", mu = 0, sigma = 1, dist = "norm", y = 0)
  expect_equal(r$q025, stats::qnorm(0.025))
  expect_equal(r$es025, -stats::dnorm(stats::qnorm(0.025)) / 0.025, tolerance = 1e-8)
  # a symmetric skew-t at rugarch's largest shape (100) is close to Gaussian
  s <- predictive_row("m", mu = 0.001, sigma = 0.02, dist = "sstd", skew = 1, shape = 100,
                      y = 0)
  expect_equal(s$q01, 0.001 + 0.02 * stats::qnorm(0.01), tolerance = 0.01)
  expect_equal(s$es025, 0.001 - 0.02 * stats::dnorm(stats::qnorm(0.025)) / 0.025,
               tolerance = 0.01)
  # both ES routes (density and quantile integration) agree
  expect_equal(es_standardised("sstd", 0.025, 0.8, 3),
               stats::integrate(function(u) rugarch::qdist("sstd", u, 0, 1, skew = 0.8,
                                                           shape = 3), 0, 0.025)$value / 0.025,
               tolerance = 1e-6)
  # fat left tail: lower 1% quantile further out than the Gaussian one, same variance
  f <- predictive_row("m", 0, 1, "sstd", skew = 0.9, shape = 4, y = 0)
  expect_lt(f$q01, stats::qnorm(0.01))
  expect_equal(f$pit, rugarch::pdist("sstd", 0, 0, 1, skew = 0.9, shape = 4))
})

test_that("ES backtest flags understated tail risk", {
  set.seed(3)
  y <- stats::rt(5000, df = 3) * 0.01                       # fat-tailed truth
  sigma <- rep(stats::sd(y), 5000)
  q <- sigma * stats::qnorm(0.025)                           # Gaussian VaR/ES: too thin
  es <- -sigma * stats::dnorm(stats::qnorm(0.025)) / 0.025
  res <- es_backtest(y, q, es, sigma, B = 2000)
  expect_gt(res[["ratio"]], 1)
  expect_lt(res[["p"]], 0.05)
})

test_that("ARCH-LM test", {
  set.seed(4)
  expect_gt(arch_lm_test(stats::rnorm(1000))$p.value, 0.01)
  e <- numeric(2000); s2 <- numeric(2000); s2[1] <- 1; e[1] <- stats::rnorm(1)
  for (i in 2:2000) { s2[i] <- 0.1 + 0.6 * e[i - 1]^2; e[i] <- sqrt(s2[i]) * stats::rnorm(1) }
  expect_lt(arch_lm_test(e)$p.value, 1e-6)
})
