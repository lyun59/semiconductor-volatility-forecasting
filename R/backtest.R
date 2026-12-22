# Forecast-evaluation statistics ---------------------------------------------------------

xlogy <- function(x, y) ifelse(x > 0, x * log(y), 0)

#' Kupiec (1995) proportion-of-failures test. `hit` = 1 when the loss exceeds VaR.
kupiec_test <- function(hit, alpha) {
  n <- length(hit)
  x <- sum(hit)
  pihat <- x / n
  ll0 <- xlogy(n - x, 1 - alpha) + xlogy(x, alpha)
  ll1 <- xlogy(n - x, 1 - pihat) + xlogy(x, pihat)
  lr <- -2 * (ll0 - ll1)
  c(LR = lr, p = stats::pchisq(lr, 1, lower.tail = FALSE))
}

#' Christoffersen (1998) Markov-chain test of independence of VaR violations, and the joint
#' conditional-coverage test LR_cc = LR_pof + LR_ind ~ chi2(2).
christoffersen_test <- function(hit, alpha) {
  h <- as.integer(hit)
  a <- h[-length(h)]
  b <- h[-1]
  n00 <- sum(a == 0 & b == 0); n01 <- sum(a == 0 & b == 1)
  n10 <- sum(a == 1 & b == 0); n11 <- sum(a == 1 & b == 1)
  p01 <- if (n00 + n01 > 0) n01 / (n00 + n01) else 0
  p11 <- if (n10 + n11 > 0) n11 / (n10 + n11) else 0
  p <- (n01 + n11) / (n00 + n01 + n10 + n11)
  ll1 <- xlogy(n00, 1 - p01) + xlogy(n01, p01) + xlogy(n10, 1 - p11) + xlogy(n11, p11)
  ll0 <- xlogy(n00 + n10, 1 - p) + xlogy(n01 + n11, p)
  lr_ind <- -2 * (ll0 - ll1)
  lr_cc <- kupiec_test(hit, alpha)[["LR"]] + lr_ind
  c(LR_ind = lr_ind, p_ind = stats::pchisq(lr_ind, 1, lower.tail = FALSE),
    LR_cc = lr_cc, p_cc = stats::pchisq(lr_cc, 2, lower.tail = FALSE))
}

#' Basel Committee (1996) traffic light for 99% VaR: exceptions in each rolling 250-day
#' window; green <= 4, yellow 5-9, red >= 10.
basel_traffic_light <- function(hit99, window = 250) {
  n <- length(hit99)
  cs <- c(0, cumsum(hit99))
  cnt <- cs[(window + 1):(n + 1)] - cs[1:(n - window + 1)]
  zone <- cut(cnt, c(-Inf, 4, 9, Inf), labels = c("green", "yellow", "red"))
  list(counts = cnt, share = prop.table(table(zone)), max = max(cnt), last = utils::tail(cnt, 1))
}

#' Diebold-Mariano (1995) test of equal predictive accuracy with a Newey-West HAC variance
#' (automatic bandwidth). d = loss_a - loss_b; stat > 0 means model b is more accurate.
dm_test <- function(loss_a, loss_b) {
  d <- loss_a - loss_b
  if (stats::sd(d) == 0) return(c(stat = 0, p = 1))
  fit <- stats::lm(d ~ 1)
  v <- sandwich::NeweyWest(fit, prewhite = FALSE)
  stat <- unname(stats::coef(fit)[1] / sqrt(v[1, 1]))
  c(stat = stat, p = 2 * stats::pnorm(-abs(stat)))
}

#' Clark & West (2007) test of a model against a nested benchmark forecast (e.g. zero).
#' One-sided: H1 = the model has lower MSE than the benchmark.
clark_west_test <- function(y, f_bench, f_model) {
  adj <- (y - f_bench)^2 - ((y - f_model)^2 - (f_bench - f_model)^2)
  fit <- stats::lm(adj ~ 1)
  v <- sandwich::NeweyWest(fit, prewhite = FALSE)
  stat <- unname(stats::coef(fit)[1] / sqrt(v[1, 1]))
  c(stat = stat, p = stats::pnorm(stat, lower.tail = FALSE))
}

#' Quantile ("tick") loss of a VaR forecast q at level alpha - the strictly consistent
#' scoring function for quantiles, so it rewards calibration *and* sharpness
#' (Giacomini & Komunjer, 2005). Lower is better.
tick_loss <- function(y, q, alpha) (alpha - (y < q)) * (y - q)

#' Campbell & Thompson (2008) out-of-sample R^2 relative to a benchmark forecast.
r2_os <- function(y, f_model, f_bench) 1 - sum((y - f_model)^2) / sum((y - f_bench)^2)

#' QLIKE loss for a variance forecast h against the proxy r^2 (Patton, 2011). The form
#' log(h) + r^2 / h differs from the textbook one only by a term that does not depend on
#' the forecast, so rankings and DM tests are identical and r = 0 is allowed.
qlike <- function(r2, h) log(h) + r2 / h

#' McNeil & Frey (2000) exceedance-residual test of Expected Shortfall. On VaR-violation days
#' e_t = (r_t - ES_t) / sigma_t has mean zero if ES is correct; one-sided bootstrap test
#' against E[e] < 0 (realised tail losses worse than predicted).
es_backtest <- function(y, var_q, es, sigma, B = 10000, seed = 1) {
  v <- which(y < var_q & is.finite(es))
  if (length(v) < 5) return(c(n_viol = length(v), ratio = NA, mean_e = NA, p = NA))
  e <- (y[v] - es[v]) / sigma[v]
  t_obs <- mean(e) / (stats::sd(e) / sqrt(length(e)))
  set.seed(seed)
  ec <- e - mean(e)
  t_boot <- replicate(B, {
    s <- sample(ec, replace = TRUE)
    mean(s) / (stats::sd(s) / sqrt(length(s)))
  })
  c(n_viol = length(v), ratio = mean(y[v]) / mean(es[v]), mean_e = mean(e),
    p = mean(t_boot <= t_obs))
}
