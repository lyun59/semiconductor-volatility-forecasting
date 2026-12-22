# Figures (static PNG, light theme) ----------------------------------------------------
#
# Colour roles follow a validated categorical palette (fixed slot order) plus reserved
# status colours for pass / fail and VaR exceptions; text is always in neutral inks.

PAL <- list(
  s1 = "#257de0", s2 = "#f47230", s3 = "#00b894", s4 = "#f2a600",   # categorical slots 1-4
  ink = "#191919", ink2 = "#666666", grid = "#e7e7e7", axis = "#c2c2c2",
  muted = "#b5b5b5", band = "#efefef",
  good = "#0aac23", warning = "#fbb315", critical = "#dc3c3d"        # status colours
)

theme_viz <- function(base_size = 11) {
  ggplot2::theme_minimal(base_size = base_size, base_family = "Helvetica") +
    ggplot2::theme(
      text = ggplot2::element_text(colour = PAL$ink),
      plot.title = ggplot2::element_text(face = "bold", size = ggplot2::rel(1.2),
                                         margin = ggplot2::margin(b = 4)),
      plot.subtitle = ggplot2::element_text(colour = PAL$ink2, margin = ggplot2::margin(b = 8)),
      plot.caption = ggplot2::element_text(colour = PAL$ink2, hjust = 0, size = ggplot2::rel(0.8)),
      plot.title.position = "plot", plot.caption.position = "plot",
      axis.text = ggplot2::element_text(colour = PAL$ink2),
      axis.title = ggplot2::element_text(colour = PAL$ink2),
      panel.grid.major = ggplot2::element_line(colour = PAL$grid, linewidth = 0.3),
      panel.grid.minor = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "bold", hjust = 0, colour = PAL$ink,
                                         size = ggplot2::rel(0.95)),
      legend.position = "top", legend.justification = "left",
      legend.text = ggplot2::element_text(colour = PAL$ink2),
      legend.title = ggplot2::element_blank(),
      legend.margin = ggplot2::margin(0, 0, 0, 0),
      plot.background = ggplot2::element_rect(fill = "white", colour = NA),
      plot.margin = ggplot2::margin(12, 16, 10, 12)
    )
}

save_png <- function(p, file, width, height) {
  ggplot2::ggsave(file, p, width = width, height = height, dpi = 200, device = ragg::agg_png,
                  bg = "white")
}

fmt_p <- function(p) ifelse(p < 0.001, "< 0.001", sprintf("= %.3f", p))

# 1. Returns and the main model's 99% VaR, exceptions marked -----------------------------
fig_var_exceptions <- function(fc, file, model = MAIN_MODEL) {
  d <- fc[fc$model == model, ]
  d$exception <- d$y < d$q01
  lab <- do.call(rbind, lapply(split(d, d$ticker, drop = TRUE), function(x) {
    k <- kupiec_test(x$exception, 0.01)
    data.frame(ticker = x$ticker[1], label = sprintf(
      "%s  -  %d exceptions vs %.0f expected (Kupiec p %s)", x$ticker[1], sum(x$exception),
      0.01 * nrow(x), fmt_p(k[["p"]])))
  }))
  d$panel <- factor(lab$label[match(d$ticker, lab$ticker)], levels = lab$label)
  # EGARCH can react violently to an extreme shock; clip each panel just below its worst
  # return so the bulk stays readable, and say where the VaR line was clipped.
  floor_pct <- tapply(100 * d$y, d$ticker, min) * 1.12
  d$floor <- floor_pct[as.character(d$ticker)]
  d$var_plot <- pmax(100 * d$q01, d$floor)
  clipped <- do.call(rbind, lapply(split(d, d$ticker, drop = TRUE), function(x) {
    if (!any(100 * x$q01 < x$floor)) return(NULL)
    i <- which.min(x$q01)
    data.frame(panel = x$panel[i], date = max(d$date), y = x$floor[i],
               label = sprintf("VaR line clipped at %.0f%%; lowest %.0f%% on %s",
                               x$floor[i], 100 * x$q01[i], format(x$date[i], "%d %b %Y")))
  }))
  p <- ggplot2::ggplot(d, ggplot2::aes(x = date)) +
    ggplot2::geom_hline(yintercept = 0, colour = PAL$axis, linewidth = 0.3) +
    ggplot2::geom_segment(ggplot2::aes(xend = date, y = 0, yend = 100 * y,
                                       colour = "Daily log return"), linewidth = 0.25) +
    ggplot2::geom_line(ggplot2::aes(y = var_plot, colour = "1-day 99% VaR forecast"),
                       linewidth = 0.55) +
    {if (!is.null(clipped)) ggplot2::geom_label(
      data = clipped, ggplot2::aes(x = date, y = y, label = label), inherit.aes = FALSE,
      hjust = 1, vjust = 0, size = 2.9, colour = PAL$ink2, fill = "white", label.size = 0,
      label.padding = ggplot2::unit(0.15, "lines"), family = "Helvetica")} +
    ggplot2::geom_point(data = d[d$exception, ],
                        ggplot2::aes(y = 100 * y, fill = "VaR exception (loss beyond VaR)"),
                        shape = 21, colour = "white", stroke = 0.5, size = 2) +
    ggplot2::facet_wrap(~panel, ncol = 1, scales = "free_y") +
    ggplot2::scale_colour_manual(values = c("Daily log return" = PAL$muted,
                                            "1-day 99% VaR forecast" = PAL$s1),
                                 breaks = c("Daily log return", "1-day 99% VaR forecast")) +
    ggplot2::scale_fill_manual(values = PAL$critical) +
    ggplot2::scale_x_date(date_breaks = "1 year", date_labels = "%Y", expand = c(0.01, 0)) +
    ggplot2::guides(colour = ggplot2::guide_legend(order = 1,
                                                   override.aes = list(linewidth = 1.2)),
                    fill = ggplot2::guide_legend(order = 2)) +
    ggplot2::labs(
      title = "Out-of-sample 99% Value-at-Risk tracks the volatility regimes",
      subtitle = paste0(model, " (OHIT-selected factors + ARMA mean, EGARCH(1,1) variance, ",
                        "skew-t errors); re-estimated weekly on a rolling 504-day window"),
      x = NULL, y = "Daily log return (%)") +
    theme_viz()
  save_png(p, file, 10, 9)
}

# 2. VaR calibration of all models vs the Kupiec acceptance region ---------------------
kupiec_region <- function(n, alpha, level = 0.95) {
  x <- 0:ceiling(5 * n * alpha)
  ok <- vapply(x, function(k) kupiec_test(c(rep(1, k), rep(0, n - k)), alpha)[["LR"]] <
                 stats::qchisq(level, 1), logical(1))
  c(lo = min(x[ok]) / n, hi = max(x[ok]) / n)
}

fig_var_calibration <- function(vb, file) {
  d <- vb[vb$side == "long", ]
  d$alpha_label <- factor(sprintf("%g%% VaR (long position)", 100 * d$alpha),
                          levels = sprintf("%g%% VaR (long position)", 100 * sort(unique(d$alpha))))
  d$model <- factor(d$model, levels = rev(MODEL_ORDER))
  d$verdict <- ifelse(d$kupiec_p >= 0.05 & d$cc_p >= 0.05,
                      "Passes Kupiec and Christoffersen tests (5% level)",
                      "Rejected by at least one test")
  band <- do.call(rbind, lapply(split(d, list(d$ticker, d$alpha_label), drop = TRUE), function(x) {
    r <- kupiec_region(x$n[1], x$alpha[1])
    data.frame(ticker = x$ticker[1], alpha_label = x$alpha_label[1], alpha = x$alpha[1],
               lo = r[["lo"]], hi = r[["hi"]])
  }))
  p <- ggplot2::ggplot(d, ggplot2::aes(x = 100 * rate, y = model)) +
    ggplot2::geom_rect(data = band, ggplot2::aes(xmin = 100 * lo, xmax = 100 * hi,
                                                 ymin = -Inf, ymax = Inf),
                       inherit.aes = FALSE, fill = PAL$band) +
    ggplot2::geom_vline(data = band, ggplot2::aes(xintercept = 100 * alpha),
                        linetype = "dashed", colour = PAL$ink2, linewidth = 0.45) +
    ggplot2::geom_point(ggplot2::aes(fill = verdict), shape = 21, colour = "white",
                        stroke = 0.6, size = 3.2) +
    ggplot2::facet_grid(ticker ~ alpha_label, scales = "free_x") +
    ggplot2::scale_fill_manual(values = c(
      "Passes Kupiec and Christoffersen tests (5% level)" = PAL$good,
      "Rejected by at least one test" = PAL$critical)) +
    ggplot2::labs(
      title = "VaR calibration: observed exception rate vs nominal level",
      subtitle = paste("Dashed line = nominal rate; grey band = Kupiec non-rejection region",
                       "(95%). Out-of-sample, 2,118 days per stock."),
      x = "Observed exception rate (%)", y = NULL) +
    theme_viz() +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_blank(),
                   panel.spacing.x = ggplot2::unit(1.5, "lines"))
  save_png(p, file, 10, 7.5)
}

# 3. Which factor families OHIT selects -------------------------------------------------
fig_factor_selection <- function(fam, file) {
  stages <- c(share_hdbic = "Mean equation (stage 1)", share_variance = "Variance equation (stage 2)")
  stages <- stages[names(stages) %in% names(fam)]
  d <- do.call(rbind, lapply(names(stages), function(col)
    data.frame(ticker = fam$ticker, family = fam$family, stage = stages[[col]],
               share = fam[[col]])))
  ord <- stats::aggregate(share ~ family, d, sum)
  d$family <- factor(d$family, levels = ord$family[order(ord$share)])
  d$stage <- factor(d$stage, levels = rev(unname(stages)))
  d$lab <- ifelse(d$share >= 0.03, sprintf("%.0f%%", 100 * d$share), "")
  dodge <- ggplot2::position_dodge(width = 0.78)
  p <- ggplot2::ggplot(d, ggplot2::aes(x = 100 * share, y = family, fill = stage)) +
    ggplot2::geom_col(width = 0.74, position = dodge) +
    ggplot2::geom_text(ggplot2::aes(label = lab), position = dodge, hjust = -0.2, size = 2.8,
                       colour = PAL$ink2, family = "Helvetica") +
    ggplot2::facet_wrap(~ticker, nrow = 1) +
    ggplot2::scale_fill_manual(values = stats::setNames(c(PAL$s1, PAL$s2), unname(stages)),
                               breaks = unname(stages)) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.24))) +
    ggplot2::labs(
      title = "What OHIT selects for the mean and for the variance",
      subtitle = paste("Share of out-of-sample days on which each factor family supplies a",
                       "selected predictor. HDBIC, re-run weekly on each 504-day window;",
                       "\nstage 2 (Twohit) runs OHIT on the log squared stage-1 residuals",
                       "with absolute returns and changes, log VIX and event dummies"),
      x = "Share of out-of-sample days (%)", y = NULL) +
    theme_viz() +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_blank(),
                   panel.spacing.x = ggplot2::unit(1.2, "lines"))
  save_png(p, file, 10, 6.6)
}

# 4. Basel traffic light: share of days in each zone ------------------------------------
fig_traffic_light <- function(bt, file) {
  zones <- c("Green zone (0-4 exceptions)", "Yellow zone (5-9)", "Red zone (10+)")
  d <- do.call(rbind, lapply(seq_len(nrow(bt)), function(i) data.frame(
    ticker = bt$ticker[i], model = bt$model[i], zone = zones,
    share = 100 * c(bt$green[i], bt$yellow[i], bt$red[i]))))
  d$zone <- factor(d$zone, levels = rev(zones))     # green drawn first, at the left
  d$model <- factor(d$model, levels = rev(MODEL_ORDER))
  red <- d[d$zone == zones[3] & d$share > 0, ]
  p <- ggplot2::ggplot(d, ggplot2::aes(x = share, y = model, fill = zone)) +
    ggplot2::geom_col(width = 0.68, colour = "white", linewidth = 0.5) +
    ggplot2::geom_text(data = red, ggplot2::aes(x = 100, label = sprintf(
                         ifelse(share < 1, "%.1f%% red", "%.0f%% red"), share)),
                       hjust = -0.12, size = 3, colour = PAL$ink, family = "Helvetica") +
    ggplot2::facet_wrap(~ticker, nrow = 1) +
    ggplot2::scale_fill_manual(values = stats::setNames(
      c(PAL$critical, PAL$warning, PAL$good), rev(zones)), breaks = zones) +
    ggplot2::scale_x_continuous(breaks = c(0, 50, 100), labels = function(x) paste0(x, "%"),
                                expand = ggplot2::expansion(mult = c(0, 0.3))) +
    ggplot2::labs(
      title = "Basel traffic light: how often each model's 99% VaR would be flagged",
      subtitle = paste("Share of out-of-sample days by exceptions in the trailing 250 days",
                       "(expected 2.5). In the red zone a VaR model is presumed inaccurate."),
      x = "Share of days", y = NULL) +
    theme_viz() +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_blank(),
                   panel.spacing.x = ggplot2::unit(1.2, "lines"))
  save_png(p, file, 10, 5.6)
}

# 5. Return predictability: cumulative squared-error difference vs the zero forecast ------
fig_return_predictability <- function(fc, file, models = c(MAIN_MODEL, "OHIT-EGARCH (HDAIC)")) {
  d <- fc[fc$model %in% models, ]
  series <- lapply(split(d, list(d$ticker, d$model), drop = TRUE), function(x) {
    x <- x[order(x$date), ]
    gain <- 1e4 * (x$y^2 - (x$y - x$mu)^2)          # > 0: model beat the zero forecast
    top5 <- order(-abs(gain))[1:5]
    list(df = data.frame(ticker = x$ticker[1], model = as.character(x$model[1]),
                         date = x$date, cum = cumsum(gain)),
         end = sum(gain), end_without_top5 = sum(gain[-top5]),
         best_day = x$date[which.max(gain)])
  })
  d <- do.call(rbind, lapply(series, `[[`, "df"))
  d$model <- factor(d$model, levels = models)
  # The title and subtitle state only what these numbers support
  best_month <- unique(format(do.call(c, lapply(series, `[[`, "best_day")), "%B %Y"))
  title <- paste0("Return forecasts do no better than a zero forecast",
                  if (length(best_month) == 1) paste0("; the biggest gains came in ", best_month))
  robust <- vapply(series, function(s) s$end_without_top5 < 0, TRUE)
  note <- if (all(robust)) "Without its five largest days every line still ends below zero. "
  # Panel titles carry the main model's out-of-sample R^2 against the zero forecast
  main <- fc[fc$model == models[1], ]
  r2 <- sapply(split(main, main$ticker, drop = TRUE),
               function(x) 1 - sum((x$y - x$mu)^2) / sum(x$y^2))
  tk_order <- if (is.factor(fc$ticker)) levels(droplevels(fc$ticker)) else unique(fc$ticker)
  r2 <- r2[tk_order]
  strip <- sprintf("%s  -  out-of-sample R\u00b2 %.2f%%", names(r2), 100 * r2)
  d$panel <- factor(strip[match(as.character(d$ticker), names(r2))], levels = strip)
  p <- ggplot2::ggplot(d, ggplot2::aes(date, cum, colour = model)) +
    ggplot2::geom_hline(yintercept = 0, colour = PAL$axis, linewidth = 0.4) +
    ggplot2::geom_line(linewidth = 0.65) +
    ggplot2::facet_wrap(~panel, nrow = 1) +
    ggplot2::scale_colour_manual(values = stats::setNames(c(PAL$s1, PAL$s2)[seq_along(models)],
                                                          models)) +
    ggplot2::scale_x_date(date_breaks = "2 years", date_labels = "%Y") +
    ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(linewidth = 1.2))) +
    ggplot2::labs(
      title = title,
      subtitle = paste0("Cumulative squared error of the zero forecast minus that of the model; ",
                        "rising = model better, falling = model worse.\n", note,
                        "R\u00b2 in panel titles: ", models[1], " vs zero."),
      x = NULL, y = expression("Cumulative " * Delta * "SSE  (% return)"^2)) +
    theme_viz()
  save_png(p, file, 10, 4.6)
}

# 6. Calibration of the whole predictive distribution (PIT histograms) ------------------
fig_pit <- function(fc, file, models = c(MAIN_MODEL, "GARCH-N", "RiskMetrics")) {
  d <- fc[fc$model %in% models, ]
  d$model <- factor(d$model, levels = models)
  p <- ggplot2::ggplot(d, ggplot2::aes(pit)) +
    ggplot2::geom_histogram(ggplot2::aes(y = ggplot2::after_stat(density)),
                            breaks = seq(0, 1, by = 0.05), fill = PAL$s1, colour = "white",
                            linewidth = 0.6) +
    ggplot2::geom_hline(yintercept = 1, linetype = "dashed", colour = PAL$ink2,
                        linewidth = 0.45) +
    ggplot2::facet_grid(ticker ~ model) +
    ggplot2::scale_x_continuous(breaks = c(0, 0.5, 1)) +
    ggplot2::labs(
      title = "Probability integral transform: is the whole predictive distribution calibrated?",
      subtitle = paste("A correct model gives a flat histogram (dashed line). Peaks at both ends",
                       "= tails too thin; a hump in the middle = distribution too wide"),
      x = "PIT value  F(r | information at t-1)", y = "Density") +
    theme_viz() +
    ggplot2::theme(panel.grid.major.x = ggplot2::element_blank())
  save_png(p, file, 10, 6.5)
}

# 7. Twohit vs the main model around the COVID crash --------------------------------------
fig_twohit_crisis <- function(fc, file, from = as.Date("2020-01-02"), to = as.Date("2020-06-30"),
                              models = c(MAIN_MODEL, "Twohit-EGARCH")) {
  d <- fc[fc$model %in% models & fc$date >= from & fc$date <= to, ]
  if (!nrow(d) || !all(models %in% d$model)) return(invisible(NULL))
  d$model <- factor(as.character(d$model), levels = models)
  # Panel titles: the largest ratio of the two volatility forecasts, and Twohit's 99% tick
  # loss relative to the main model over the crisis window used in twohit_vs_main
  info <- do.call(rbind, lapply(split(fc[fc$model %in% models, ], fc$ticker[fc$model %in% models],
                                      drop = TRUE), function(x) {
    a <- x[x$model == models[1], ]
    b <- x[x$model == models[2], ]
    r <- b$sigma / a$sigma
    k <- a$date >= CRISIS[1] & a$date <= CRISIS[2]
    la <- tick_loss(a$y[k], a$q01[k], 0.01)
    lb <- tick_loss(b$y[k], b$q01[k], 0.01)
    data.frame(ticker = as.character(x$ticker[1]), peak = max(r[k]),
               when = a$date[k][which.max(r[k])], loss = mean(lb) / mean(la) - 1,
               p = dm_test(lb, la)[["p"]])
  }))
  tk_order <- if (is.factor(fc$ticker)) levels(droplevels(fc$ticker)) else unique(fc$ticker)
  info <- info[match(tk_order, info$ticker), ]
  strip <- sprintf(paste0("%s  -  Twohit up to %.1f times the main forecast (%s);",
                          "  99%% quantile loss in the crisis %+.0f%% (DM p %s)"),
                   info$ticker, info$peak, format(info$when, "%d %b"), 100 * info$loss,
                   fmt_p(info$p))
  d$panel <- factor(strip[match(as.character(d$ticker), info$ticker)], levels = strip)
  r <- d[d$model == models[1], ]
  p <- ggplot2::ggplot(d, ggplot2::aes(x = date)) +
    ggplot2::geom_col(data = r, ggplot2::aes(y = 100 * abs(y), fill = "Absolute daily return"),
                      width = 0.8) +
    ggplot2::geom_line(ggplot2::aes(y = 100 * sigma, colour = model), linewidth = 0.7) +
    ggplot2::facet_wrap(~panel, ncol = 1, scales = "free_y") +
    ggplot2::scale_fill_manual(values = PAL$muted) +
    ggplot2::scale_colour_manual(values = stats::setNames(c(PAL$s1, PAL$s2), models),
                                 labels = c(paste(models[1], "(main)"),
                                            paste(models[2], "(a VIX lag in the variance)"))) +
    ggplot2::scale_x_date(date_breaks = "1 month", date_labels = "%b %Y", expand = c(0.01, 0)) +
    ggplot2::scale_y_continuous(labels = function(x) paste0(x, "%"),
                                expand = ggplot2::expansion(mult = c(0, 0.05))) +
    ggplot2::guides(colour = ggplot2::guide_legend(order = 1, override.aes = list(linewidth = 1.2)),
                    fill = ggplot2::guide_legend(order = 2)) +
    ggplot2::labs(
      title = "With VIX in the variance equation, the forecast reacts far more strongly to a crisis",
      subtitle = paste0("One-day volatility forecasts and absolute returns, January to June 2020. ",
                        "VIX rose far above its range in the two-year estimation window,\n",
                        "and Twohit's log-linear variance term extrapolated it. Crisis = ",
                        format(CRISIS[1], "%d %b"), " to ", format(CRISIS[2], "%d %b %Y"),
                        "; loss change negative = Twohit better."),
      x = NULL, y = "Daily volatility and absolute return") +
    theme_viz()
  save_png(p, file, 10, 8)
}

make_figures <- function(tickers) {
  fc <- load_forecasts(tickers)
  dg <- load_diagnostics(tickers)
  vb <- utils::read.csv("output/tables/var_backtests.csv", stringsAsFactors = FALSE)
  fam <- utils::read.csv("output/tables/factor_family_selection.csv", stringsAsFactors = FALSE)
  bt <- utils::read.csv("output/tables/basel_traffic_light.csv", stringsAsFactors = FALSE)
  vb$ticker <- factor(vb$ticker, levels = tickers)
  fam$ticker <- factor(fam$ticker, levels = tickers)
  bt$ticker <- factor(bt$ticker, levels = tickers)
  fig_var_exceptions(fc, "output/figures/fig1_var_exceptions.png")
  fig_var_calibration(vb, "output/figures/fig2_var_calibration.png")
  fig_factor_selection(fam, "output/figures/fig3_factor_selection.png")
  fig_traffic_light(bt, "output/figures/fig4_basel_traffic_light.png")
  fig_return_predictability(fc, "output/figures/fig5_return_predictability.png")
  fig_pit(fc, "output/figures/fig6_pit_histograms.png")
  fig_twohit_crisis(fc, "output/figures/fig7_twohit_covid.png")
  message("Figures written to output/figures/")
}
