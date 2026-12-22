# Model specification, estimation and one-step-ahead predictive distributions ------------
#
# A fitted model is stored as a small "model object" holding its structure and frozen
# parameter vector. Forecasting re-runs the model's filter over the current 504-day window
# with those parameters, so parameters can be re-estimated on a coarser schedule (weekly by
# default) while forecasts still use every observation up to the previous close.

PROBS <- c(0.01, 0.025, 0.05, 0.95, 0.975, 0.99)
ES_ALPHA <- 0.025 # Expected Shortfall level (Basel FRTB uses 97.5% ES)

# ARCH-LM test of Engle (1982): regress e_t^2 on its own `lags` lags, LM = n R^2 ~ chi2(lags).
arch_lm_test <- function(e, lags = 5) {
  e <- as.numeric(e) - mean(e)
  z <- stats::embed(e^2, lags + 1)
  fit <- stats::lm.fit(cbind(1, z[, -1, drop = FALSE]), z[, 1])
  r2 <- 1 - sum(fit$residuals^2) / sum((z[, 1] - mean(z[, 1]))^2)
  stat <- nrow(z) * r2
  list(statistic = stat, p.value = stats::pchisq(stat, lags, lower.tail = FALSE))
}

# AIC-selected ARMA(p, q) order with p, q <= 5 (as in the course project).
select_arma <- function(e) {
  fit <- tryCatch(
    forecast::auto.arima(e, ic = "aic", stationary = TRUE, seasonal = FALSE, max.p = 5,
                         max.q = 5, max.d = 0, stepwise = TRUE, approximation = TRUE),
    error = function(err) NULL)
  if (is.null(fit)) return(c(0L, 0L))
  as.integer(fit$arma[1:2])
}

make_spec <- function(variance_model = "eGARCH", arma = c(0L, 0L), X = NULL,
                      dist = "sstd", fixed = NULL, V = NULL, start = NULL) {
  mean_model <- list(armaOrder = arma, include.mean = TRUE)
  if (!is.null(X)) mean_model$external.regressors <- X
  variance <- list(model = variance_model, garchOrder = c(1, 1))
  if (!is.null(V)) variance$external.regressors <- V   # exogenous terms in the variance
  args <- list(variance.model = variance, mean.model = mean_model, distribution.model = dist)
  if (!is.null(fixed)) args$fixed.pars <- as.list(fixed)
  if (!is.null(start)) args$start.pars <- as.list(start)
  do.call(rugarch::ugarchspec, args)
}

# Constant-variance ARMAX (rugarch's ARFIMA model with d = 0), Gaussian errors.
make_arfima_spec <- function(arma = c(0L, 0L), X = NULL, fixed = NULL) {
  mean_model <- list(armaOrder = arma, include.mean = TRUE, arfima = FALSE)
  if (!is.null(X)) mean_model$external.regressors <- X
  args <- list(mean.model = mean_model, distribution.model = "norm")
  if (!is.null(fixed)) args$fixed.pars <- as.list(fixed)
  do.call(rugarch::arfimaspec, args)
}

# Fit with rugarch's "hybrid" solver chain (solnp -> nlminb -> gosolnp -> nloptr).
# Returns NULL if no solver converges.
fit_garch <- function(spec, y) {
  fit <- tryCatch(suppressWarnings(rugarch::ugarchfit(spec, y, solver = "hybrid")),
                  error = function(e) NULL)
  if (is.null(fit) || fit@fit$convergence != 0 || !is.finite(rugarch::likelihood(fit))) {
    return(NULL)
  }
  fit
}

fit_arfima <- function(spec, y) {
  fit <- tryCatch(suppressWarnings(rugarch::arfimafit(spec, y, solver = "hybrid")),
                  error = function(e) NULL)
  if (is.null(fit) || fit@fit$convergence != 0 || !is.finite(rugarch::likelihood(fit))) {
    return(NULL)
  }
  fit
}

# Expected shortfall E[Z | Z <= q_alpha] of a standardised (mean 0, variance 1) distribution.
es_standardised <- function(dist, alpha, skew = NA, shape = NA) {
  if (dist == "norm") return(-stats::dnorm(stats::qnorm(alpha)) / alpha)
  # E[Z 1{Z <= q}] / alpha via the density; if that fails numerically, integrate the
  # quantile function instead, ES = (1/alpha) * int_0^alpha q(u) du (same value).
  val <- tryCatch({
    q <- rugarch::qdist(dist, alpha, mu = 0, sigma = 1, skew = skew, shape = shape)
    stats::integrate(function(z) z * rugarch::ddist(dist, z, mu = 0, sigma = 1,
                                                    skew = skew, shape = shape),
                     -Inf, q, rel.tol = 1e-8)$value
  }, error = function(e) {
    stats::integrate(function(u) rugarch::qdist(dist, u, mu = 0, sigma = 1, skew = skew,
                                                shape = shape), 0, alpha, rel.tol = 1e-8)$value
  })
  val / alpha
}

# Summarise a parametric location-scale predictive distribution.
predictive_row <- function(model, mu, sigma, dist, skew = NA, shape = NA, y = NA) {
  if (dist == "norm") {
    z <- stats::qnorm(PROBS)
    pit <- stats::pnorm(y, mu, sigma)
  } else {
    z <- rugarch::qdist(dist, PROBS, mu = 0, sigma = 1, skew = skew, shape = shape)
    pit <- rugarch::pdist(dist, y, mu = mu, sigma = sigma, skew = skew, shape = shape)
  }
  q <- mu + sigma * z
  es <- mu + sigma * tryCatch(es_standardised(dist, ES_ALPHA, skew, shape),
                              error = function(e) NA_real_)
  data.frame(model = model, mu = mu, sigma = sigma, dist = dist, skew = skew,
             shape = shape, q01 = q[1], q025 = q[2], q05 = q[3], q95 = q[4],
             q975 = q[5], q99 = q[6], es025 = es, pit = pit, stringsAsFactors = FALSE)
}

# ---- Variance (dispersion) regressors: the second stage of Twohit -------------------------
#
# Twohit (Chiou, Guo & Ing, 2020) runs OGA+HDIC+Trim twice: on the returns for the mean
# equation, then on the log squared first-stage residuals for the dispersion model
#     log sigma_t^2 = a_0 + sum_j a_j z_tj.
# The candidate z's are the same 58 lagged predictors, transformed to measure size rather
# than direction: absolute values of returns and changes, log VIX, and the event dummies
# as they are. The selected columns enter the EGARCH variance equation as exogenous terms,
# standardised with the estimation window's mean and sd only.

dispersion_design <- function(X) {
  X <- as.matrix(X)
  nm <- colnames(X)
  event <- grepl("_Event$", nm)
  vix <- grepl("^VIX_", nm)
  Z <- X
  Z[, !event] <- abs(X[, !event, drop = FALSE])
  if (any(vix) && all(X[, vix] > 0)) Z[, vix] <- log(X[, vix, drop = FALSE])
  Z
}

# Like Ing & Lai, the search minimises HDIC over k >= 1, so at least one variance regressor
# is always selected; `beats_null` records whether the selected model also has a lower HDIC
# than the empty (constant-dispersion) model.
dispersion_selection <- function(e, X, criterion = "HDBIC") {
  u <- log(pmax(as.numeric(e)^2, .Machine$double.eps))
  sel <- ohit(u, dispersion_design(X), criterion = criterion)
  n <- length(u)
  sel$beats_null <- n * log(sum((u - mean(u))^2) / n) > min(sel$hdic)
  sel
}

# Standardised variance regressors for the given rows of `md`, with an object's stored
# window centre and scale.
variance_regressors <- function(obj, md, rows) {
  if (!length(obj$vcols)) return(NULL)
  Z <- dispersion_design(md[rows, 2 + obj$vcols, drop = FALSE])
  Z <- sweep(sweep(Z, 2, obj$vcenter), 2, obj$vscale, "/")
  unname(Z)
}

# ---- Model objects ------------------------------------------------------------------------
garch_object <- function(name, fit, variance, dist, arma, cols, fallback = 0L,
                         vcols = integer(0), vcenter = numeric(0), vscale = numeric(0)) {
  list(name = name, kind = "garch", variance = variance, dist = dist, arma = arma,
       cols = cols, pars = rugarch::coef(fit), fallback = fallback,
       vcols = vcols, vcenter = vcenter, vscale = vscale)
}

arfima_object <- function(name, fit, arma, cols, fallback = 0L) {
  list(name = name, kind = "arfima", variance = "constant", dist = "norm", arma = arma,
       cols = cols, pars = rugarch::coef(fit), fallback = fallback)
}

window_object <- function(name, fallback = 2L) {
  list(name = name, kind = "window", variance = "constant", dist = "norm",
       arma = c(0L, 0L), cols = integer(0), pars = numeric(0), fallback = fallback)
}

rename_object <- function(obj, name) { obj$name <- name; obj }

#' One-step predictive distribution for day t from a model object (`md`: column 1 = date,
#' 2 = target, 3.. = X). The model is filtered forward from the first row of the window it
#' was estimated on (`obj$start`) through t - 1, as rugarch's ugarchroll does, and the
#' variance recursion is initialised from the estimation window only (`n.old`), so the
#' daily filter continues the in-sample path exactly. Restarting the filter on a shifted
#' window, or re-initialising it with new data, can make a nearly non-invertible fit
#' diverge. Without `obj$start` (the estimation day itself) it filters rows
#' (t - window):(t - 1). A non-finite or explosive forecast falls back to the window
#' Gaussian (flag 2).
predict_object <- function(obj, md, t, window) {
  rows <- (t - window):(t - 1)
  y <- md[rows, 2]
  y_true <- md[t, 2]
  sdw <- stats::sd(y)
  fallback_row <- function() {
    r <- predictive_row(obj$name, mean(y), sdw, "norm", y = y_true)
    r$fallback <- 2L
    r
  }
  if (obj$kind == "window") return(fallback_row())

  frows <- if (is.null(obj$start)) rows else obj$start:(t - 1)
  yf <- md[frows, 2]
  Xs <- if (length(obj$cols)) as.matrix(md[frows, 2 + obj$cols, drop = FALSE]) else NULL
  xn <- if (length(obj$cols)) as.matrix(md[t, 2 + obj$cols, drop = FALSE]) else NULL
  res <- tryCatch({
    if (obj$kind == "garch") {
      # sigma_t and mu_t depend on data up to t-1 and on x_t only, so day t's return is
      # replaced by a placeholder; the filtered values at that row are the forecasts.
      Xt <- if (length(obj$cols)) rbind(Xs, xn) else NULL
      Vt <- variance_regressors(obj, md, c(frows, t))
      spec <- make_spec(obj$variance, obj$arma, Xt, obj$dist, fixed = obj$pars, V = Vt)
      flt <- rugarch::ugarchfilter(spec, data = c(yf, 0), n.old = window)
      n <- length(yf) + 1
      c(mu = as.numeric(rugarch::fitted(flt))[n], sigma = as.numeric(rugarch::sigma(flt))[n])
    } else {
      spec <- make_arfima_spec(obj$arma, Xs, fixed = obj$pars)
      fc <- rugarch::arfimaforecast(spec, data = yf, n.ahead = 1,
                                    external.forecasts = list(mregfor = xn))
      c(mu = fc@forecast$seriesFor[1], sigma = unname(obj$pars["sigma"]))
    }
  }, error = function(e) c(mu = NA_real_, sigma = NA_real_))

  sane <- all(is.finite(res)) && res[["sigma"]] > 0 && res[["sigma"]] <= 10 * sdw &&
    abs(res[["mu"]]) <= 5 * sdw
  if (!sane) return(fallback_row())
  skew <- if ("skew" %in% names(obj$pars)) obj$pars[["skew"]] else NA
  shape <- if ("shape" %in% names(obj$pars)) obj$pars[["shape"]] else NA
  r <- predictive_row(obj$name, res[["mu"]], res[["sigma"]], obj$dist, skew, shape, y_true)
  r$fallback <- obj$fallback
  r
}
