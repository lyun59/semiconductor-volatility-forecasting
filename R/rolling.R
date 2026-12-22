# Rolling-window out-of-sample forecasting engine --------------------------------------
#
# Every forecast for day t uses only data up to the close of t-1: model parameters are
# estimated on the previous `window` (= 504) trading days, and the predictors dated t are
# all known at the close of t-1.
#
# Re-estimation schedule. Every `refit_every` trading days (5 = weekly, the default) all
# models are re-specified and re-estimated on the current window: OHIT factor selection,
# ARMA order, GARCH-family choice, and all parameters. On the days in between, each model
# keeps its parameters and its filter runs forward from the start of its estimation window
# through t-1, so the daily conditional mean and variance use every observation up to the
# previous close. This is how rugarch's ugarchroll(refit.every = 5) works and the usual
# production set-up for VaR models. A frozen model whose forecast fails the sanity check is
# re-estimated on the spot. Setting refit_every = 1 reproduces the course project's daily
# re-estimation at about five times the cost.
#
# Models (one predictive distribution each per day):
#   OHIT-EGARCH          OHIT(HDBIC)-selected regressors + ARMA(p,q) mean, EGARCH(1,1), skew-t
#   OHIT-EGARCH (HDAIC)  same with the lighter HDAIC penalty (the course project's setting)
#   Twohit-EGARCH        same mean as OHIT-EGARCH; a second OHIT run on the log squared
#                        residuals selects exogenous terms for the EGARCH variance (Twohit)
#   OHIT-Dynamic         same mean as OHIT-EGARCH; if ARCH-LM(5) rejects at 5%, the best AIC
#                        among sGARCH / GJR-GARCH / EGARCH (skew-t), else constant variance
#   ARMA-EGARCH          no exogenous regressors (ablation of the factor-selection step)
#   EGARCH               constant mean (ablation of the whole mean model)
#   GARCH-N              constant mean, GARCH(1,1), Gaussian (classic benchmark)
#   RiskMetrics          zero mean, EWMA variance with lambda = 0.94, Gaussian
#   Hist. Sim.           empirical distribution of the last `window` returns
#
# If a fit fails or gives an explosive forecast, that model falls back to GARCH-N with the
# same mean specification (flag 1), then to a Gaussian with the window's mean and sd (flag 2).
# A risk system must publish a number every day, so failures are not dropped from the
# evaluation; the counts are reported in output/tables/fallbacks.csv, together with the
# off-schedule re-estimations (flag 4) and blocks lost to unexpected errors (flag 3).

# Fit a GARCH-type model object; fall back as described above. The object is only accepted
# if it produces a sane forecast for the re-estimation day itself.
#
# With variance regressors (`vcols`), `nested` is the fit of the same model without them.
# The optimiser then starts from the nested estimates with the regressors' coefficients at
# zero. If it cannot improve on the nested likelihood (a larger model's maximum can never be
# lower), or its forecast is not sane, the nested solution itself is kept, with zero
# coefficients. From rugarch's default starting values the optimiser sometimes ended in a
# degenerate solution instead.
build_object <- function(name, variance, dist, arma, cols, y, X, md, s, window,
                         vcols = integer(0), nested = NULL) {
  Xs <- if (length(cols)) X[, cols, drop = FALSE] else NULL
  ok <- function(obj) predict_object(obj, md, s, window)$fallback != 2L
  # variance regressors are standardised with this window's mean and sd only
  Vs <- NULL
  vcenter <- vscale <- numeric(0)
  if (length(vcols)) {
    Z <- dispersion_design(X[, vcols, drop = FALSE])
    vcenter <- colMeans(Z)
    vscale <- apply(Z, 2, stats::sd)
    vscale[!is.finite(vscale) | vscale == 0] <- 1
    Vs <- unname(sweep(sweep(Z, 2, vcenter), 2, vscale, "/"))
  }
  start <- NULL
  if (length(vcols) && !is.null(nested)) {
    start <- c(rugarch::coef(nested),
               stats::setNames(rep(0, length(vcols)), paste0("vxreg", seq_along(vcols))))
  }
  fit <- fit_garch(make_spec(variance, arma, Xs, dist, V = Vs, start = start), y)
  if (!is.null(fit) &&
      (is.null(start) || rugarch::likelihood(fit) >= rugarch::likelihood(nested))) {
    obj <- garch_object(name, fit, variance, dist, arma, cols, 0L, vcols, vcenter, vscale)
    if (ok(obj)) return(list(obj = obj, fit = fit))
  }
  if (!is.null(start)) {                 # the nested solution, regressor coefficients at zero
    obj <- garch_object(name, nested, variance, dist, arma, cols, 0L, vcols, vcenter, vscale)
    obj$pars <- start
    obj$nested <- TRUE
    if (ok(obj)) return(list(obj = obj, fit = NULL))
  }
  fit2 <- fit_garch(make_spec("sGARCH", arma, Xs, "norm"), y)
  if (!is.null(fit2)) {
    obj <- garch_object(name, fit2, "sGARCH", "norm", arma, cols, 1L)
    if (ok(obj)) return(list(obj = obj, fit = NULL))
  }
  list(obj = window_object(name), fit = NULL)
}

# Models estimated by estimate_models (RiskMetrics and historical simulation are causal
# filters computed over the whole sample in run_rolling).
GARCH_MODELS <- c("OHIT-EGARCH", "OHIT-EGARCH (HDAIC)", "Twohit-EGARCH", "OHIT-Dynamic",
                  "ARMA-EGARCH", "EGARCH", "GARCH-N")

#' Re-specify and re-estimate the models in `models` on the window ending the day before `s`.
estimate_models <- function(md, s, window, models = GARCH_MODELS) {
  need <- function(...) any(c(...) %in% models)
  rows <- (s - window):(s - 1)
  y <- md[rows, 2]
  X <- as.matrix(md[rows, -(1:2)])

  # ---- Mean-equation selection ---------------------------------------------------------
  sel <- list(HDBIC = ohit(y, X, criterion = "HDBIC"),
              HDAIC = ohit(y, X, criterion = "HDAIC"))
  ms <- lapply(sel, function(si) {
    e <- if (length(si$selected)) stats::lm.fit(cbind(1, X[, si$selected, drop = FALSE]), y)$residuals else y
    list(cols = si$selected, arma = select_arma(e), resid = e)
  })
  arma_noX <- select_arma(y)
  objs <- list()

  # ---- OHIT-EGARCH (main) and the HDAIC sensitivity -----------------------------------
  main <- NULL
  if (need("OHIT-EGARCH", "OHIT-EGARCH (HDAIC)", "OHIT-Dynamic", "Twohit-EGARCH")) {
    main <- build_object("OHIT-EGARCH", "eGARCH", "sstd", ms$HDBIC$arma, ms$HDBIC$cols,
                         y, X, md, s, window)
  }
  if (need("OHIT-EGARCH")) objs$main <- main$obj
  if (need("OHIT-EGARCH (HDAIC)")) {
    objs$aic <- if (identical(ms$HDAIC$cols, ms$HDBIC$cols) &&
                    identical(ms$HDAIC$arma, ms$HDBIC$arma)) {
      rename_object(main$obj, "OHIT-EGARCH (HDAIC)")
    } else {
      build_object("OHIT-EGARCH (HDAIC)", "eGARCH", "sstd", ms$HDAIC$arma, ms$HDAIC$cols,
                   y, X, md, s, window)$obj
    }
  }

  # ---- Twohit-EGARCH: OHIT again, on the log squared residuals, for the variance -------
  disp <- NULL
  if (need("Twohit-EGARCH")) {
    disp <- dispersion_selection(ms$HDBIC$resid, X, criterion = "HDBIC")
    objs$twohit <- build_object("Twohit-EGARCH", "eGARCH", "sstd", ms$HDBIC$arma,
                                ms$HDBIC$cols, y, X, md, s, window,
                                vcols = disp$selected, nested = main$fit)$obj
  }

  # ---- OHIT-Dynamic ----------------------------------------------------------------------
  arch_p <- NA_real_
  dyn_choice <- NA_character_
  if (need("OHIT-Dynamic")) {
    arch_p <- arch_lm_test(ms$HDBIC$resid, lags = 5)$p.value
    Xs <- if (length(ms$HDBIC$cols)) X[, ms$HDBIC$cols, drop = FALSE] else NULL
    if (arch_p < 0.05) {
      fits <- list(eGARCH = main$fit,
                   sGARCH = fit_garch(make_spec("sGARCH", ms$HDBIC$arma, Xs, "sstd"), y),
                   gjrGARCH = fit_garch(make_spec("gjrGARCH", ms$HDBIC$arma, Xs, "sstd"), y))
      aic <- vapply(fits, function(f) if (is.null(f)) Inf else rugarch::infocriteria(f)[1], 0)
      if (all(!is.finite(aic))) {
        dyn_choice <- "Failed"
        objs$dyn <- window_object("OHIT-Dynamic")
      } else {
        dyn_choice <- names(which.min(aic))
        objs$dyn <- if (dyn_choice == "eGARCH") rename_object(main$obj, "OHIT-Dynamic") else
          garch_object("OHIT-Dynamic", fits[[dyn_choice]], dyn_choice, "sstd",
                       ms$HDBIC$arma, ms$HDBIC$cols, 0L)
      }
    } else {
      dyn_choice <- "Const. var."
      af <- fit_arfima(make_arfima_spec(ms$HDBIC$arma, Xs), y)
      objs$dyn <- if (is.null(af)) window_object("OHIT-Dynamic") else
        arfima_object("OHIT-Dynamic", af, ms$HDBIC$arma, ms$HDBIC$cols, 0L)
    }
  }

  # ---- Ablations and benchmarks ---------------------------------------------------------
  if (need("EGARCH", "ARMA-EGARCH")) {
    eg <- build_object("EGARCH", "eGARCH", "sstd", c(0L, 0L), integer(0), y, X, md, s, window)
    if (need("EGARCH")) objs$eg <- eg$obj
    if (need("ARMA-EGARCH")) {
      objs$arma <- if (all(arma_noX == 0L)) rename_object(eg$obj, "ARMA-EGARCH") else
        build_object("ARMA-EGARCH", "eGARCH", "sstd", arma_noX, integer(0), y, X, md, s,
                     window)$obj
    }
  }
  if (need("GARCH-N")) {
    gn <- fit_garch(make_spec("sGARCH", c(0L, 0L), NULL, "norm"), y)
    objs$gn <- if (is.null(gn)) window_object("GARCH-N") else
      garch_object("GARCH-N", gn, "sGARCH", "norm", c(0L, 0L), integer(0), 0L)
  }

  # ---- Diagnostics of this re-estimation -------------------------------------------------
  getp <- function(p, nm) if (nm %in% names(p)) unname(p[nm]) else NA_real_
  cf <- if (!is.null(main) && main$obj$kind == "garch" && main$obj$variance == "eGARCH")
    main$obj$pars else numeric(0)
  tw <- if (!is.null(objs$twohit) && objs$twohit$kind == "garch" &&
            length(objs$twohit$vcols)) objs$twohit$pars else numeric(0)
  diag <- data.frame(
    refit_t = s,
    vars_hdbic = paste(sel$HDBIC$names, collapse = "|"),
    vars_hdaic = paste(sel$HDAIC$names, collapse = "|"),
    n_hdaic = length(sel$HDAIC$selected),
    arma_main = sprintf("(%d,%d)", ms$HDBIC$arma[1], ms$HDBIC$arma[2]),
    arma_noX = sprintf("(%d,%d)", arma_noX[1], arma_noX[2]),
    arch_lm_p = arch_p, dyn_choice = dyn_choice,
    eg_omega = getp(cf, "omega"), eg_alpha1 = getp(cf, "alpha1"),
    eg_beta1 = getp(cf, "beta1"), eg_gamma1 = getp(cf, "gamma1"),
    eg_skew = getp(cf, "skew"), eg_shape = getp(cf, "shape"),
    vars_dispersion = if (is.null(disp)) NA_character_ else paste(disp$names, collapse = "|"),
    tw_beats_null = if (is.null(disp)) NA else disp$beats_null,
    tw_nested = if (is.null(objs$twohit)) NA else isTRUE(objs$twohit$nested),
    tw_vxreg1 = getp(tw, "vxreg1"),
    stringsAsFactors = FALSE)
  list(objects = objs, diagnostics = diag)
}

# Re-estimate a model's parameters on the window ending at t-1, keeping its specification
# (selected factors, ARMA order, variance model and error distribution).
reestimate_object <- function(obj, md, t, window) {
  rows <- (t - window):(t - 1)
  y <- md[rows, 2]
  X <- as.matrix(md[rows, -(1:2)])
  if (obj$kind == "garch") {
    vcols <- if (is.null(obj$vcols)) integer(0) else obj$vcols
    nested <- NULL
    if (length(vcols)) {
      Xs <- if (length(obj$cols)) X[, obj$cols, drop = FALSE] else NULL
      nested <- fit_garch(make_spec(obj$variance, obj$arma, Xs, obj$dist), y)
    }
    new <- build_object(obj$name, obj$variance, obj$dist, obj$arma, obj$cols, y, X, md, t,
                        window, vcols = vcols, nested = nested)$obj
  } else {
    Xs <- if (length(obj$cols)) X[, obj$cols, drop = FALSE] else NULL
    af <- fit_arfima(make_arfima_spec(obj$arma, Xs), y)
    new <- if (is.null(af)) window_object(obj$name) else
      arfima_object(obj$name, af, obj$arma, obj$cols, 0L)
  }
  new$start <- t - window
  new
}

#' Forecast a block of consecutive days, re-estimating on the first one. On the other days
#' each model keeps its parameters and its filter runs forward from the start of its
#' estimation window. A frozen model whose forecast fails the sanity check is re-estimated
#' on that day's window instead (fallback code 4 when that succeeds).
forecast_block <- function(md, block, window, models = GARCH_MODELS) {
  est <- estimate_models(md, block[1], window, models)
  objs <- lapply(est$objects, function(o) { o$start <- block[1] - window; o })
  fc <- vector("list", length(block))
  for (i in seq_along(block)) {
    t <- block[i]
    day <- vector("list", length(objs))
    for (k in seq_along(objs)) {
      r <- predict_object(objs[[k]], md, t, window)
      if (i > 1 && r$fallback == 2L && objs[[k]]$kind != "window") {
        objs[[k]] <- reestimate_object(objs[[k]], md, t, window)
        r <- predict_object(objs[[k]], md, t, window)
        if (r$fallback == 0L) r$fallback <- 4L
      }
      day[[k]] <- r
    }
    day <- do.call(rbind, day)
    day$t <- t
    day$y <- md[t, 2]
    fc[[i]] <- day
  }
  dg <- est$diagnostics[rep(1, length(block)), ]
  dg$t <- block
  list(forecasts = do.call(rbind, fc), diagnostics = dg)
}

# RiskMetrics (J.P. Morgan, 1996): sigma2_t = lambda sigma2_{t-1} + (1 - lambda) r_{t-1}^2.
# A causal filter, so it can be run over the whole sample at once.
riskmetrics_forecasts <- function(y, targets, lambda = 0.94, init = 30) {
  s2 <- numeric(length(y))
  s2[1] <- mean(y[seq_len(init)]^2)
  for (i in 2:length(y)) s2[i] <- lambda * s2[i - 1] + (1 - lambda) * y[i - 1]^2
  out <- do.call(rbind, lapply(targets, function(t)
    predictive_row("RiskMetrics", 0, sqrt(s2[t]), "norm", y = y[t])))
  out$fallback <- 0L; out$t <- targets; out$y <- y[targets]
  out
}

# Historical simulation over the previous `window` returns.
hs_forecasts <- function(y, targets, window) {
  out <- do.call(rbind, lapply(targets, function(t) {
    w <- y[(t - window):(t - 1)]
    q <- stats::quantile(w, PROBS, names = FALSE, type = 7)
    data.frame(model = "Hist. Sim.", mu = mean(w), sigma = stats::sd(w), dist = "empirical",
               skew = NA, shape = NA, q01 = q[1], q025 = q[2], q05 = q[3], q95 = q[4],
               q975 = q[5], q99 = q[6], es025 = mean(w[w <= q[2]]),
               pit = mean(w <= y[t]), stringsAsFactors = FALSE)
  }))
  out$fallback <- 0L; out$t <- targets; out$y <- y[targets]
  out
}

# rbind data frames whose columns differ (missing columns are filled with NA).
bind_rows_fill <- function(dfs) {
  cols <- unique(unlist(lapply(dfs, names)))
  do.call(rbind, lapply(dfs, function(d) {
    for (cn in setdiff(cols, names(d))) d[[cn]] <- NA
    d[, cols, drop = FALSE]
  }))
}

#' Run the rolling forecasts for one ticker, in parallel, with on-disk checkpoints.
# `models` restricts the run to some models (NULL = all). Checkpoints go to a cache folder
# named by ticker, schedule and `cache_tag`; change the tag whenever the model set changes,
# so that an old checkpoint is never resumed with a different set of models.
run_rolling <- function(md, ticker, window = 504, refit_every = 5, cores = 1,
                        blocks_per_chunk = 20, cache_dir = "output/cache", root = ".",
                        models = NULL, cache_tag = "v2") {
  garch_models <- if (is.null(models)) GARCH_MODELS else intersect(models, GARCH_MODELS)
  targets <- seq(window + 1, nrow(md))
  blocks <- split(targets, ceiling(seq_along(targets) / refit_every))
  chunks <- split(seq_along(blocks), ceiling(seq_along(blocks) / blocks_per_chunk))
  cdir <- file.path(cache_dir, sprintf("%s_refit%d_%s", ticker, refit_every, cache_tag))
  dir.create(cdir, recursive = TRUE, showWarnings = FALSE)

  cl <- NULL
  if (cores > 1) {
    cl <- parallel::makeCluster(cores)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterCall(cl, function(root) {
      suppressPackageStartupMessages({ library(rugarch); library(forecast) })
      for (f in list.files(file.path(root, "R"), pattern = "\\.R$", full.names = TRUE)) {
        source(f)
      }
      NULL
    }, normalizePath(root))
    parallel::clusterExport(cl, c("md", "window", "garch_models"), envir = environment())
  }

  # The worker looks up `md`, `window` and `garch_models` in its global environment;
  # giving it .GlobalEnv avoids serialising this function's frame (and `cl`). An unexpected
  # error must not kill a long run: that block gets the window Gaussian for every model
  # (flag 3) and the error message is kept in the diagnostics.
  worker <- function(block) {
    tryCatch(forecast_block(md, block, window, garch_models), error = function(e) {
      models <- garch_models
      fc <- do.call(rbind, lapply(block, function(t) {
        y <- md[(t - window):(t - 1), 2]
        r <- do.call(rbind, lapply(models, function(m)
          predictive_row(m, mean(y), stats::sd(y), "norm", y = md[t, 2])))
        r$fallback <- 3L; r$t <- t; r$y <- md[t, 2]
        r
      }))
      list(forecasts = fc, diagnostics = data.frame(t = block, refit_t = block[1],
                                                    error = conditionMessage(e)))
    })
  }
  if (!is.null(cl)) environment(worker) <- .GlobalEnv

  t0 <- Sys.time()
  for (k in seq_along(chunks)) {
    f <- file.path(cdir, sprintf("chunk_%03d.rds", k))
    if (file.exists(f)) next
    res <- if (is.null(cl)) lapply(blocks[chunks[[k]]], worker) else
      parallel::parLapplyLB(cl, blocks[chunks[[k]]], worker)
    saveRDS(res, f)
    message(sprintf("[%s] %s chunk %d/%d done (%.1f min elapsed)", format(Sys.time(), "%H:%M"),
                    ticker, k, length(chunks),
                    as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }

  res <- unlist(lapply(sprintf("chunk_%03d.rds", seq_along(chunks)), function(f)
    readRDS(file.path(cdir, f))), recursive = FALSE)
  fc <- do.call(rbind, lapply(res, `[[`, "forecasts"))
  dg <- bind_rows_fill(lapply(res, `[[`, "diagnostics"))

  y <- md[[2]]
  if (is.null(models) || "RiskMetrics" %in% models) fc <- rbind(fc, riskmetrics_forecasts(y, targets))
  if (is.null(models) || "Hist. Sim." %in% models) fc <- rbind(fc, hs_forecasts(y, targets, window))
  fc$date <- md$date[fc$t]
  dg$date <- md$date[dg$t]
  dg$refit_date <- md$date[dg$refit_t]
  fc$ticker <- ticker
  dg$ticker <- ticker
  rownames(fc) <- rownames(dg) <- NULL
  list(forecasts = fc, diagnostics = dg[order(dg$t), ])
}
