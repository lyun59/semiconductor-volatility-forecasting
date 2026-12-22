# Methodology

This note documents the data, the models, the forecasting protocol and the evaluation
statistics behind the results in the [README](../README.md). Every number in the README is
produced by `run_all.R`; all tables are in [`output/tables/`](../output/tables).

---

## 1. Data

**Sample.** Daily data, 2 January 2015 – 30 March 2026, from Yahoo Finance. Targets are the
daily log returns of adjusted closes, `r_t = log(P_t / P_{t-1})`, for

| Ticker | Company | Segment |
|---|---|---|
| NVDA | NVIDIA | GPU / AI accelerators (fabless design) |
| TSM | TSMC (NYSE ADR) | Foundry |
| MU | Micron | Memory |

**Candidate predictors (p = 58).**

| Group | Series (Yahoo symbol) | Transformation | Enters as |
|---|---|---|---|
| Rates / FX / commodities | 10-year Treasury yield (`^TNX`), dollar index (`DX-Y.NYB`), WTI front-month (`CL=F`) | first difference (ADF) | lags 1–5 |
| Risk sentiment | VIX (`^VIX`) | level (ADF) | lags 1–5 |
| US equity market | Nasdaq Composite (`^IXIC`) | log return | lags 1–5 |
| Asian semiconductors | Samsung (`005930.KS`), SK hynix (`000660.KS`), TSMC (`2330.TW`) | log return | lags 1–5 |
| Scheduled macro events | CPI, nonfarm payrolls, FOMC decisions | dummy = 1 on days −1, 0, +1 | contemporaneous |
| Own technicals | RSI(14) (level, ADF), gap to 200-day moving average (level), volume log-change | as stated | lags 1–5 |

8 series × 5 lags + 3 event dummies + 3 technicals × 5 lags = 58 predictors per stock. After
the 200-day moving-average warm-up the modelling sample is 2,622 days (23 Oct 2015 – 30 Mar
2026); the first 504 days form the first estimation window, leaving **2,118 out-of-sample
days (24 Oct 2017 – 30 Mar 2026)** per stock.

### Timing conventions (no look-ahead)

The row for US date *t* holds the target `r_t` (close *t−1* → close *t*) and predictors that
are all known at the close of *t−1*:

* **One calendar.** Everything is placed on the trading calendar of the three US stocks.
  Series that trade on other calendars are aligned *as of* each US date (last observation
  dated on or before *t*) and only then differenced and lagged on the US calendar.
* **Asian markets.** Seoul and Taipei close at about 01:30–02:30 ET, before the New York
  close of the same calendar date, so the aligned Asian return for US date *t* is known at
  the US close of *t*. With as-of alignment a return earned on a day the US was shut (e.g.
  Taipei trades on Martin Luther King Day) is folded into the next US day's return; on an
  Asian holiday the aligned return is zero. `tests/testthat/test-features.R` scrambles every
  price after a cut-off date and checks that no predictor dated on or before the next US
  trading day changes.
* **Event dummies** are contemporaneous because release dates are scheduled and public in
  advance. Unscheduled policy actions (the emergency FOMC cuts of 3 and 15 March 2020) are
  excluded, because a "day before" flag for them would use information nobody had.
* **Time zones.** The release calendars were exported from Investing.com in Taipei time
  (UTC+8). They are converted to US/Eastern before taking the date: CPI and NFP (08:30 ET)
  keep their date, while FOMC statements (14:00 ET = 02:00/03:00 Taipei the next day) move
  back one day.
* **Stationarity decisions.** Whether a level-type series (yield, dollar index, oil, VIX,
  RSI) enters in levels or first differences is decided by an ADF test (5% level) on data up
  to 30 June 2017 only, i.e. inside the first estimation window
  ([`feature_transformations.csv`](../output/tables/feature_transformations.csv)).
* **Residual caveat.** Yahoo's daily closes for futures and FX (`CL=F`, `DX-Y.NYB`) may be
  stamped up to an hour after the 16:00 ET equity close. Because these enter with a lag of at
  least one day, the overlap affects at most the last hour of information and is ignored.

---

## 2. Conditional mean: OHIT factor selection + ARMA

### OHIT (Ing & Lai, 2011)

Given the window's centred response `y` and candidate matrix `X` (n × p):

1. **Orthogonal Greedy Algorithm (OGA).** Starting from `r_0 = y`, at step *k* select

   `ĵ_k = argmax_j |x_j' r_{k-1}| / ||x_j||`,

   then set `r_k` to the residual of `y` projected on all selected columns. Run for
   `K_n = min(p, ⌊5 √(n / log p)⌋)` steps (= 55 here).

2. **High-dimensional information criterion.** Along the OGA path choose

   `k̂ = argmin_{1 ≤ k ≤ K_n}  n log σ̂²_k + k · w_n · log p`,

   with `w_n = log n` (**HDBIC**, the main specification), `2` (HDAIC, sensitivity) or
   `2.01 log log n` (HDHQ; the constant 2.01 is the default of the `Ohit` R package).

3. **Trimming.** Keep the *l*-th selected variable only if dropping it raises HDIC:
   `HDIC(Ĵ \ {ĵ_l}) > HDIC(Ĵ)`.

**Implementation** ([`R/ohit.R`](../R/ohit.R)). The OGA projections are maintained with an
incremental, re-orthogonalised Gram–Schmidt QR (`X_J = QR`), so each step costs O(nk) rather
than a fresh regression. Trimming uses the exact identity

`RSS(Ĵ \ {l}) = RSS(Ĵ) + β̂_l² / [(X_J'X_J)^{-1}]_{ll}`,  with `β̂ = R^{-1} Q'y`,
`(X_J'X_J)^{-1} = R^{-1}R^{-T}`.

The test-suite checks the fast implementation against a brute-force version built from
`lm()` refits (identical selections on 15 simulated designs under both HDBIC and HDAIC) and
checks support recovery in a p > n simulation (n = 400, p = 600).

With n = 504 and p = 58 the HDBIC penalty is `log(504)·log(58) ≈ 25.3` per variable: a
second predictor would have to cut the residual variance by about 5%. For daily returns this
never happens, so in every window OHIT-HDBIC keeps exactly one predictor (k̂ = 1). Ing & Lai
minimise over k ≥ 1, so the procedure always returns at least one variable; `ohit()` also
offers `include_null = TRUE`, which lets the empty model compete.

### ARMA terms

The ARMA(p, q) order (p, q ≤ 5) is chosen by AIC (`forecast::auto.arima`) on the residuals
of the OLS regression of returns on the OHIT-selected predictors. The mean and variance
equations are then estimated jointly by maximum likelihood.

---

## 3. Conditional variance: EGARCH(1,1) with skewed-t errors

`r_t = μ_t + ε_t`,  `ε_t = σ_t z_t`,  `z_t ~ skew-t(ξ, ν)` standardised to mean 0 and
variance 1 (Fernández–Steel form; ξ < 1 means a heavier left tail).

`log σ²_t = ω + α z_{t-1} + γ (|z_{t-1}| − E|z_{t-1}|) + β log σ²_{t-1}`

In this (rugarch) parameterisation **α is the sign (leverage) effect** — α < 0 means bad news
raises volatility more than good news — and γ is the size effect. (For GJR-GARCH the
asymmetry term is called γ.)

**Identification without test data.** On the first estimation window (Oct 2015 – Oct 2017)
sGARCH, GJR-GARCH and EGARCH were each fitted with Gaussian and skew-t errors; EGARCH with
skew-t errors had the lowest AIC for all three stocks
([`insample_garch_comparison.md`](../output/tables/insample_garch_comparison.md)), and this
specification is then held fixed. The **OHIT-Dynamic** variant instead re-chooses the
variance model at every re-estimation: if an ARCH-LM(5) test on the mean-equation residuals
rejects at 5%, it takes the lowest-AIC model among sGARCH, GJR-GARCH and EGARCH (skew-t);
otherwise it uses a constant variance (Gaussian ARMAX).

### Twohit: factors in the variance equation (extension)

OHIT-EGARCH lets the 58 predictors move only the conditional mean. The two-stage procedure
of Chiou, Guo & Ing (2020), *Twohit*, also selects regressors for the scale of the errors.
Their model is

`y_t = β_0 + Σ_j β_j x_tj + η_t`,  `η_t = σ_t ε_t`,  `σ²_t = exp(α_0 + Σ_j α_j z_tj)`,

where ε_t may itself be serially dependent or GARCH. Taking logs of the squared errors turns
the dispersion model into a linear regression,

`log η²_t = α_0 + E log ε²_t + Σ_j α_j z_tj + (log ε²_t − E log ε²_t)`,

so OGA + HDIC + Trim can be run a second time:

1. **Stage 1** (as in §2): OHIT-HDBIC on the returns; `η̂_t` are the OLS residuals.
2. **Stage 2**: OHIT-HDBIC with response `log η̂²_t` (floored at machine epsilon) and
   candidates `z_t` built from the same 58 lagged predictors, transformed to measure size
   rather than direction: absolute values of the returns and changes, log VIX, and the
   event dummies as they are ([`dispersion_design()`](../R/models.R)).
3. The selected `z`'s, standardised with the estimation window's mean and standard deviation
   only, enter the EGARCH equation as exogenous terms,

   `log σ²_t = ω + Σ_j a_j z̃_tj + α z_{t-1} + γ (|z_{t-1}| − E|z_{t-1}|) + β log σ²_{t-1}`,

   with the same ARMA order, mean regressors and skew-t errors as OHIT-EGARCH, and all
   parameters estimated jointly by maximum likelihood. Because the regressors enter the
   recursion (an EGARCH-X model), a lasting shift Δ in a regressor moves log σ² by
   `a_j Δ / (1 − β)` in the long run, not by `a_j Δ` as in the paper's multiplicative
   dispersion function. Either way the effect is log-linear, so it is extrapolated when a
   regressor leaves the range it had in the estimation window.

The Twohit-EGARCH model therefore differs from the main model only in its variance
equation. Two simplifications relative to the paper: the HDIC penalty is the plain HDBIC
rather than their tuned version, and the GARCH recursion, not the dispersion function
alone, carries the volatility clustering. As in stage 1, HDBIC minimises over k ≥ 1, so at
least one variance regressor always enters; the diagnostics record whether the selected
regressor also beats the empty (constant-dispersion) model.

**Estimation.** The Twohit-EGARCH likelihood is maximised starting from the main model's
estimates, with the variance coefficients `a_j` starting at zero. Because the larger model
nests the main model, its maximised likelihood can never be lower. If the optimiser ends
below the main model's likelihood, or its forecast fails the sanity check of §4, the main
model's solution with `a_j = 0` is kept. A first run from rugarch's default starting values
showed why this matters. Two of TSM's weekly re-estimations converged to degenerate
solutions. One had a lower likelihood than the main model and forecast a daily volatility
of 23% on ordinary days in January 2022. The other had a negative size effect, and its
forecast collapsed to 0.2% in January 2018.

`tests/testthat/test-twohit.R` checks that stage 2 recovers the true variance drivers in a
simulation, that the regressors are aligned with the forecast day exactly as in rugarch's
own `ugarchforecast`, and that the estimate never ends below the likelihood of the main
model it nests.

---

## 4. Forecasting protocol

* **Rolling window.** Parameters are estimated on the 504 trading days (two years) before
  each re-estimation day; nothing dated *t* or later enters the forecast for day *t*.
* **Re-estimation schedule.** Every 5 trading days all models are re-specified and
  re-estimated (OHIT selection, ARMA order, GARCH-family choice, parameters). On the days
  in between each model keeps its parameters, and its filter runs forward from the start
  of its estimation window through *t−1*. So the daily conditional mean and variance use
  every observation up to the previous close. This is how rugarch's
  `ugarchroll(refit.every = 5)` works and the usual production set-up for VaR engines. It
  cuts the cost about five-fold; `refit_every = 1` in `run_all.R` reproduces the course
  project's daily re-estimation.
* **Why the filter must continue, not restart.** A fitted GARCH filter is only guaranteed
  to forget its starting value if it is invertible. Some fits are close to
  non-invertible: an EGARCH with β ≈ 1 and a negative size effect, or a non-invertible MA
  part. Restarting such a filter on a window shifted by a few days, or re-initialising
  its variance recursion with the new data (rugarch's default when the data change), can
  send it far from the in-sample path. An early version of this pipeline did that, and
  one EGARCH fit from November 2023 forecast a daily volatility of 10% on a quiet day.
  The pipeline therefore filters forward from the estimation window and initialises the
  recursion from that window only (`ugarchfilter(..., n.old = 504)`). A unit test checks
  that the next-day forecast equals the one-step update of the in-sample filter.
* **Spot check of the schedule** (`Rscript run_all.R refitcheck`,
  [`refit_schedule_check.md`](../output/tables/refit_schedule_check.md)). On NVDA's first
  100 out-of-sample days (Oct 2017 – Mar 2018), the weekly schedule was compared with
  daily re-estimation (`refit_every = 1`). For OHIT-EGARCH the two σ series correlate at
  0.987, with a median relative difference of 1.8%. The 99% VaR differs by 0.16
  percentage points on average, and both schedules give the same 2 exceptions. For
  GARCH-N the correlation is only 0.28: on 5 of the 100 days its daily Gaussian fit jumps
  to a different solution (σ of 5.8% instead of 2.7% on 30 November 2017). Without those
  days the correlation is 0.97, and its exception count is also unchanged.
* **Predictive distribution.** For each model and day the pipeline stores μ, σ, the
  distribution parameters, the 1/2.5/5/95/97.5/99% quantiles, the 97.5% Expected Shortfall
  and the PIT value `F(r_t)` (`output/forecasts/*_forecasts.csv.gz`).
* **Failures.** A forecast is rejected if it is not finite or explosive: σ above 10×, or
  |μ| above 5×, the window's standard deviation.
  * At a re-estimation, a model whose fit fails or gives a rejected forecast falls back to
    GARCH(1,1)-Gaussian with the same mean, then to a Gaussian with the window's mean and
    standard deviation.
  * Between re-estimations, a model whose forecast is rejected is re-estimated on the
    spot.

  Failed days are never dropped: every model is evaluated on the same 2,118 days. All of
  these events are counted in [`fallbacks.md`](../output/tables/fallbacks.md).

### Models compared

| Model | Mean | Variance | Errors | Role |
|---|---|---|---|---|
| **OHIT-EGARCH** | OHIT(HDBIC) factors + ARMA | EGARCH(1,1) | skew-t | main specification |
| OHIT-EGARCH (HDAIC) | OHIT(HDAIC) factors + ARMA | EGARCH(1,1) | skew-t | course project's penalty |
| Twohit-EGARCH | OHIT(HDBIC) factors + ARMA | EGARCH(1,1) + Twohit-selected variance regressors | skew-t | extension: factors in the variance |
| OHIT-Dynamic | OHIT(HDBIC) factors + ARMA | ARCH-LM → best-AIC GARCH family, else constant | skew-t / Gaussian | dynamic model selection |
| ARMA-EGARCH | ARMA | EGARCH(1,1) | skew-t | ablation: no factors |
| EGARCH | constant | EGARCH(1,1) | skew-t | ablation: no mean model |
| GARCH-N | constant | GARCH(1,1) | Gaussian | textbook benchmark |
| RiskMetrics | zero | EWMA, λ = 0.94 | Gaussian | industry benchmark |
| Hist. Sim. | window mean | — (empirical) | empirical, 504 days | industry benchmark |

---

## 5. Evaluation

**Value-at-Risk** (1% and 5%, long and short positions)

* Kupiec (1995) proportion-of-failures test of the exception rate.
* Christoffersen (1998) Markov test of independence of exceptions, and the joint
  conditional-coverage test.
* Basel traffic light for 99% VaR: exceptions in every rolling 250-day window
  (green ≤ 4, yellow 5–9, red ≥ 10).
* Quantile ("tick") loss `(α − 1{r < q})(r − q)`, the strictly consistent scoring function
  for quantiles, compared with Diebold–Mariano tests. Unlike exception counts it rewards
  sharpness, so a needlessly conservative VaR is penalised too.

**Expected Shortfall** (97.5%, the Basel FRTB level): McNeil & Frey (2000) exceedance-residual
test — on exception days `(r_t − ES_t)/σ_t` should have mean zero — with a one-sided bootstrap
p-value, plus the ratio of realised to predicted shortfall.

**95% prediction intervals**: empirical coverage with Kupiec and Christoffersen tests (the
course project's headline metric).

**Volatility forecasts**: QLIKE `log h_t + r_t²/h_t` and MSE `(r_t² − h_t)²` against the
squared-return proxy — both robust to proxy noise for ranking (Patton, 2011) — with
Diebold–Mariano tests (Newey–West variance) and Mincer–Zarnowitz R².

**Return forecasts**: out-of-sample R² against the zero forecast and the prevailing
(rolling-window) mean (Campbell & Thompson, 2008), the Clark & West (2007) test for nested
models, and the directional hit rate.

**Compute cost** ([`R/benchmark.R`](../R/benchmark.R), `Rscript run_all.R benchmark`): one
re-estimation of the fixed and of the dynamic procedure is timed, single-threaded, on 25
evenly spaced windows per stock. Both share the mean step (OHIT plus ARMA order, about
0.05 s). A full re-estimation takes 0.7–0.8 s with the fixed EGARCH and about 1.2 s with
dynamic selection: 1.5–1.8 times as long overall, and 2.7–2.8 times as long in the windows
where ARCH-LM rejects and three GARCH models must be fitted
([`benchmark_fixed_vs_dynamic.md`](../output/tables/benchmark_fixed_vs_dynamic.md)).
Absolute times depend on the machine; the ratios are the point.

---

## 6. Changes relative to the course submission

The original course project (Spring 2026) was a single R Markdown report. This repository
re-implements it as a tested pipeline and fixes the following.

| # | Issue in the course version | Fix | Why it matters |
|---|---|---|---|
| 1 | OHIT trimming dropped the l-th Gram–Schmidt *basis vector* instead of variable l; only correct for the last selected variable | exact leave-one-out RSS via the QR factor; unit-tested against `lm()` | the shortcut overstates early-selected variables, so noise survives trimming |
| 2 | OHIT's default penalty had silently been switched to HDAIC while the method is OGA + **HDBIC** + Trim | HDBIC is the main specification; HDAIC kept as a labelled sensitivity run | results matched neither the stated method nor Ing & Lai |
| 3 | Investing.com timestamps are Taipei time, so every FOMC date was one day late | convert to US/Eastern before taking the date | event window was centred on the wrong day |
| 4 | Unscheduled FOMC actions (Mar 2020) were flagged on the day *before* they happened | scheduled events only | look-ahead bias |
| 5 | Asian returns were lagged on the Asian calendar, then forward-filled | as-of alignment to the US calendar, then lag | look-ahead after US holidays; the same stale return repeated for up to a week over Asian holidays |
| 6 | Level-vs-difference decisions used ADF tests on the full sample | decided on pre-test data only | look-ahead in the transformation |
| 7 | 95% intervals were μ ± 1.96σ although the errors are skewed-t | skewed-t quantiles | intervals were symmetric and mis-sized; more misses on the downside |
| 8 | The EGARCH "leverage" test read γ₁, which is the *size* effect in rugarch | test α₁ (and GJR γ₁), with robust standard errors | the leverage conclusion was based on the wrong parameter |
| 9 | Failed fits were dropped and coverage used different denominators in different places | explicit fallbacks; all models scored on the same days | results were not comparable across models |
| 10 | The factor-heterogeneity table was typed in by hand | generated from the rolling selections | reproducibility |
| 11 | No benchmarks or formal tests; RMSE reported without a baseline; fixed vs dynamic model selection compared by coverage alone | RiskMetrics, historical simulation, GARCH-N, ablations; Kupiec/Christoffersen/Basel/ES/DM/Clark–West; timed benchmark of both procedures | "92–94% coverage" could not be judged; tail tests show the dynamic procedure is worse, not just costlier |
| 12 | The factors could move only the conditional mean | extension: Twohit-EGARCH, a second OHIT stage that selects factors for the EGARCH variance (§3) | a factor with no return predictability might still predict volatility; here it does not help either |

---

## 7. Limitations

* **Variance proxy.** Squared daily returns are a noisy proxy for the latent variance;
  realised variance from intraday data would sharpen the volatility comparisons.
* **Single-asset view.** Each stock is modelled separately; a portfolio VaR would need a
  multivariate model (e.g. DCC-GARCH or a copula).
* **Fixed design choices.** The 504-day window, the weekly re-estimation and the 5% test
  levels were fixed in advance and not tuned; robustness to them is not explored.
* **Multiple comparisons.** Many models, levels and stocks are tested; individual p-values
  should be read with that in mind.
* **Data vendor.** Yahoo Finance data can be revised; the raw downloads are cached locally
  (not redistributed) so a run is reproducible on one machine.

---

## References

* Campbell, J. Y., & Thompson, S. B. (2008). Predicting excess stock returns out of sample: Can anything beat the historical average? *Review of Financial Studies*, 21(4), 1509–1531.
* Christoffersen, P. F. (1998). Evaluating interval forecasts. *International Economic Review*, 39(4), 841–862.
* Chiou, H.-T., Guo, M., & Ing, C.-K. (2020). Variable selection for high-dimensional regression models with time series and heteroscedastic errors. *Journal of Econometrics*, 216(1), 118–136.
* Clark, T. E., & West, K. D. (2007). Approximately normal tests for equal predictive accuracy in nested models. *Journal of Econometrics*, 138(1), 291–311.
* Diebold, F. X., & Mariano, R. S. (1995). Comparing predictive accuracy. *Journal of Business & Economic Statistics*, 13(3), 253–263.
* Engle, R. F. (1982). Autoregressive conditional heteroscedasticity with estimates of the variance of United Kingdom inflation. *Econometrica*, 50(4), 987–1007.
* Fernández, C., & Steel, M. F. J. (1998). On Bayesian modeling of fat tails and skewness. *Journal of the American Statistical Association*, 93(441), 359–371.
* Giacomini, R., & Komunjer, I. (2005). Evaluation and combination of conditional quantile forecasts. *Journal of Business & Economic Statistics*, 23(4), 416–431.
* Hansen, P. R., & Lunde, A. (2005). A forecast comparison of volatility models: Does anything beat a GARCH(1,1)? *Journal of Applied Econometrics*, 20(7), 873–889.
* Ing, C.-K., & Lai, T. L. (2011). A stepwise regression method and consistent model selection for high-dimensional sparse linear models. *Statistica Sinica*, 21(4), 1473–1513.
* Ing, C.-K. (2020). Model selection for high-dimensional linear regression with dependent observations. *The Annals of Statistics*, 48(4), 1959–1980.
* J.P. Morgan/Reuters (1996). *RiskMetrics — Technical Document* (4th ed.).
* Kupiec, P. H. (1995). Techniques for verifying the accuracy of risk measurement models. *Journal of Derivatives*, 3(2), 73–84.
* McNeil, A. J., & Frey, R. (2000). Estimation of tail-related risk measures for heteroscedastic financial time series: An extreme value approach. *Journal of Empirical Finance*, 7(3–4), 271–300.
* Nelson, D. B. (1991). Conditional heteroskedasticity in asset returns: A new approach. *Econometrica*, 59(2), 347–370.
* Patton, A. J. (2011). Volatility forecast comparison using imperfect volatility proxies. *Journal of Econometrics*, 160(1), 246–256.
* Welch, I., & Goyal, A. (2008). A comprehensive look at the empirical performance of equity premium prediction. *Review of Financial Studies*, 21(4), 1455–1508.
