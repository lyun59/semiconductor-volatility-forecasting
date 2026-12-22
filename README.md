# Forecasting Tail Risk in Semiconductor Stocks

**High-dimensional factor selection (OHIT) + ARMAX–EGARCH, backtested like a bank VaR model**

[![tests](https://github.com/lyun59/semiconductor-volatility-forecasting/actions/workflows/tests.yml/badge.svg)](https://github.com/lyun59/semiconductor-volatility-forecasting/actions/workflows/tests.yml)
![R](https://img.shields.io/badge/R-%E2%89%A54.3-276DC3?logo=r&logoColor=white)
![License: MIT](https://img.shields.io/badge/license-MIT-lightgrey)

Daily one-step-ahead forecasts of the full return distribution of **NVIDIA (NVDA), TSMC
(TSM) and Micron (MU)**: the conditional mean, volatility, 1% / 5% Value-at-Risk and 97.5%
Expected Shortfall. The predictors are 58 macro, cross-market and technical candidates,
selected by OHIT. The forecasts are evaluated on **2,118 out-of-sample days per stock
(Oct 2017 – Mar 2026)** with the tests a risk desk would run.

## Key results

In short: the heavy-tailed volatility model drives the accuracy of the risk forecasts, the
high-dimensional factor selection adds nothing out of sample (whether the factors enter the
mean or the variance), and no model fully captures TSM's tail. Every model is scored on the
same 2,118 days per stock, and every number below comes from a table in
[`output/tables/`](output/tables).

* **Fat tails matter most at 99%.** With skewed-t EGARCH, NVDA's 99% VaR has 21 exceptions
  against 21.2 expected (Kupiec p = 0.97). The Gaussian benchmarks, GARCH(1,1) and
  RiskMetrics, have 34–43 exceptions per stock and fail the 99% test for all three stocks.
  Their realised shortfall beyond VaR is 13–17% larger than the Expected Shortfall they
  predict, so they fail the McNeil–Frey test everywhere. The four EGARCH specifications
  without variance factors pass it for every stock.
* **No model passes everywhere.** At 95% the Gaussian models pass for all three stocks,
  but the main model passes only for NVDA: TSM and MU have too many 95% exceptions (152 and
  128 against 106 expected). TSM is the hardest case. The main model has 39 exceptions at
  99% against 21 expected, and only historical simulation passes TSM's 99% test.
* **The OHIT factors add no forecasting power.** Against a zero forecast, the out-of-sample
  R² of the main model's return forecasts is −0.8% (NVDA), −0.1% (TSM) and −1.8% (MU), and
  the Clark–West test finds no significant gain. HDBIC keeps one factor per window, most
  often the previous day's Nasdaq return. Dropping the factors (ARMA-EGARCH) or the whole
  mean model (EGARCH) gives the same or better VaR.
* **Factors in the variance equation (Twohit) do not help either.** Following Chiou, Guo &
  Ing (2020), a second OHIT stage on the log squared residuals picks regressors for the
  EGARCH variance. It picks a lag of VIX on 66–74% of days. By HDBIC, though, the pick
  beats an intercept-only dispersion model on only 5–49% of days; otherwise it enters only
  because HDBIC always keeps at least one variable. Over the full sample no Diebold–Mariano
  test separates Twohit-EGARCH from the main model, in 99% quantile loss or in QLIKE, and
  it fails the ES test for TSM. Its VIX term reacts far more strongly to a crisis. In March
  2020 its volatility forecast for NVDA reached 3.1 times the main model's, and its 99%
  quantile loss from 20 February to 30 June 2020 was 64% higher (DM p = 0.01). For TSM and
  MU the same reaction cut the crisis loss by 27% and 21%, but not significantly.
* **Choosing the variance model by pre-testing is worse, and slower.** The course version
  fitted a GARCH model only when an ARCH-LM test rejected. Fat tails leave that test with
  little power (NVDA's first window has excess kurtosis 21 and an ARCH-LM p-value of 0.96),
  so it fell back to constant variance in 32–48% of windows. This dynamic version has more
  99% exceptions (27 / 42 / 39 against 21 / 39 / 30) and spends 4% (NVDA) and 12% (MU) of
  days in the Basel red zone. It fails the ES test for TSM and MU and needs 1.5–1.8 times
  as much compute per re-estimation.
* **A good variance forecast is not a good VaR.** By QLIKE, Gaussian GARCH(1,1) forecasts
  TSM's variance best (Diebold–Mariano p = 0.04 against the main model), yet it has the
  most 99% exceptions for TSM (43).

![Daily returns and the main model's 99% VaR, with exceptions marked](output/figures/fig1_var_exceptions.png)

### All models at a glance

| Model | 99% VaR exceptions<br>NVDA / TSM / MU | 99% VaR<br>passes | 95% VaR<br>passes | Basel<br>red-zone days | 97.5% ES<br>passes | 99% quantile loss<br>vs main model |
|---|---|---|---|---|---|---|
| **OHIT-EGARCH** (main) | 21 / 39 / 30 | 1 of 3 | 1 of 3 | 0.0% | 3 of 3 | (reference) |
| OHIT-EGARCH (HDAIC) | 21 / 38 / 30 | 1 of 3 | 1 of 3 | 0.0% | 3 of 3 | −0.5% |
| Twohit-EGARCH (variance factors) | 22 / 41 / 28 | 2 of 3 | 1 of 3 | 1.1% | 2 of 3 | +0.8% |
| OHIT-Dynamic | 27 / 42 / 39 | 1 of 3 | 1 of 3 | 5.3% | 1 of 3 | +8.3% |
| ARMA-EGARCH (no factors) | 22 / 31 / 29 | 1 of 3 | 2 of 3 | 0.0% | 3 of 3 | −0.5% |
| EGARCH (constant mean) | 21 / 33 / 28 | 2 of 3 | 2 of 3 | 0.0% | 3 of 3 | 0.0% |
| GARCH(1,1), Gaussian | 40 / 43 / 43 | 0 of 3 | 3 of 3 | 6.7% | 0 of 3 | +5.2% |
| RiskMetrics (EWMA 0.94) | 34 / 38 / 37 | 0 of 3 | 3 of 3 | 0.0% | 0 of 3 | +2.9% |
| Historical simulation | 25 / 30 / 31 | 2 of 3 | 0 of 3 | 1.3% | 3 of 3 | +11.7% |

* Expected 99% exceptions: 21.2 per stock.
* A model *passes* if the Kupiec and the Christoffersen conditional-coverage tests both
  hold at 5% (long positions).
* *Basel red-zone days*: share of days with 10 or more exceptions in the trailing 250 days,
  averaged over the three stocks.
* *ES*: McNeil–Frey test at 5%.
* *Quantile loss*: average 99% tick loss relative to the main model; negative is better.

Source: [`headline.md`](output/tables/headline.md). Per-stock tests, p-values and the
short side are in [`var_backtests.md`](output/tables/var_backtests.md); the Twohit
comparison is in [`twohit_vs_main.md`](output/tables/twohit_vs_main.md).

![Observed vs nominal VaR exception rates for every model](output/figures/fig2_var_calibration.png)

![Basel traffic-light zones by model](output/figures/fig4_basel_traffic_light.png)

<details>
<summary><b>More figures</b>: what OHIT selects, Twohit in the COVID crash, return predictability, PIT histograms</summary>

![Share of days each factor family is selected, for the mean and for the variance](output/figures/fig3_factor_selection.png)

![Volatility forecasts of the main model and Twohit-EGARCH, January to June 2020](output/figures/fig7_twohit_covid.png)

![Cumulative squared-error difference against a zero forecast](output/figures/fig5_return_predictability.png)

![PIT histograms of the predictive distributions](output/figures/fig6_pit_histograms.png)

</details>

## How it works

```mermaid
flowchart LR
    A["Yahoo Finance<br/>11 daily series"] --> C["58 lagged predictors<br/>as-of aligned, no look-ahead"]
    B["CPI / NFP / FOMC calendar<br/>Taipei to New York time"] --> C
    C --> D["Rolling 504-day window<br/>re-estimated weekly"]
    D --> E["OHIT factor selection<br/>OGA + HDBIC + Trim"]
    E --> F["ARMAX mean +<br/>EGARCH(1,1) skew-t variance"]
    F --> G["Predictive distribution<br/>VaR, ES, intervals, sigma"]
    G --> H["Backtests<br/>Kupiec, Christoffersen, Basel,<br/>ES test, QLIKE, DM, R2_OS"]
```

1. **Data and features** ([`R/data.R`](R/data.R), [`R/features.R`](R/features.R)).
   Lags 1–5 of the 10-year yield, dollar index, WTI oil, VIX, the Nasdaq and three Asian
   semiconductor stocks (Samsung, SK hynix, TSMC Taiwan), plus each stock's own RSI, gap to
   its 200-day average and volume change, plus CPI / payrolls / FOMC event dummies. Every
   series is aligned to the US trading calendar *as of* the US close, so nothing a trader
   could not have known at the previous close enters a forecast. A unit test checks this by
   scrambling future prices.
2. **Factor selection** ([`R/ohit.R`](R/ohit.R)). OHIT (Ing & Lai, 2011):
   an orthogonal greedy algorithm, then a high-dimensional BIC to choose how many factors
   to keep, then trimming. It is implemented with an incremental QR decomposition and exact
   leave-one-out trimming, and tested against a brute-force `lm()` version.
3. **Volatility model** ([`R/models.R`](R/models.R)). ARMAX mean with the selected factors.
   The variance follows EGARCH(1,1) with skewed-t errors, chosen on the first training
   window only (it has the lowest AIC of six GARCH-family candidates for all three stocks).
   An extension, **Twohit-EGARCH**, follows Chiou, Guo & Ing (2020): it runs OHIT a second
   time, on the log squared residuals, to pick factors for the *variance* equation as well.
4. **Rolling backtest** ([`R/rolling.R`](R/rolling.R)). The models are re-estimated every
   week on the last 504 trading days. Between re-estimations the fitted filters run forward
   one day at a time, as in rugarch's `ugarchroll`. The run is parallel and checkpointed.
   If a fit fails, a fallback model makes that day's forecast, so failed days are never
   dropped. In the final run no fallback was needed
   ([`fallbacks.md`](output/tables/fallbacks.md)).
5. **Evaluation** ([`R/backtest.R`](R/backtest.R), [`R/evaluate.R`](R/evaluate.R)). Kupiec
   and Christoffersen VaR tests, the Basel traffic light, the McNeil–Frey ES test, quantile
   loss, QLIKE with Diebold–Mariano tests, and out-of-sample R² with Clark–West tests.

The full write-up is in [**docs/methodology.md**](docs/methodology.md): timing conventions,
model equations, test statistics and references.

## What changed from the course version

This project began as a course final project. Rebuilding it as a tested pipeline exposed
several problems that changed the results. They are listed in full in
[methodology §6](docs/methodology.md#6-changes-relative-to-the-course-submission):

* **An OHIT trimming bug.** The original dropped the *l*-th Gram–Schmidt basis vector, not
  variable *l*. That is correct only for the last selected variable. The fix uses exact
  leave-one-out RSS, unit-tested against brute force.
* **Look-ahead bias and a time-zone error.**
  * The emergency FOMC cuts of March 2020 were flagged the day *before* they happened.
  * Asian returns lagged on the Asian calendar leaked information after US holidays.
  * Stationarity decisions used ADF tests on the full sample.
  * Investing.com timestamps are in Taipei time, which put every FOMC date one day late.
* **Mis-specified intervals and tests.**
  * The 95% intervals were μ ± 1.96σ even though the errors are skewed-t.
  * The EGARCH "leverage" test read the size coefficient, not the sign coefficient.
  * Failed fits were dropped, so models were scored on different days.
* **Factors could move only the mean.** Twohit-EGARCH, after Chiou, Guo & Ing (2020), adds
  a second OHIT stage that selects factors for the variance equation
  ([methodology §3](docs/methodology.md#twohit-factors-in-the-variance-equation-extension)).
* **No benchmarks.** The original judged its models, including fixed vs dynamic model
  selection, by 95% interval coverage alone. This version adds RiskMetrics, historical
  simulation, GARCH(1,1)-normal and ablations, scores them with Kupiec, Christoffersen,
  Basel, ES and Diebold–Mariano tests, and measures the compute cost of each procedure.

## Repository layout

```
├── run_all.R              pipeline: data → insample → rolling → evaluate → figures
├── R/
│   ├── data.R             Yahoo download; macro release calendar (Taipei → New York time)
│   ├── features.R         as-of alignment, lags, ADF transformation choice, event dummies
│   ├── ohit.R             OHIT: OGA + HDIC + Trim (incremental QR, exact trimming)
│   ├── models.R           ARMAX–GARCH specs; Twohit variance regressors; quantiles, ES, PIT
│   ├── rolling.R          parallel rolling-window engine with checkpoints and fallbacks
│   ├── backtest.R         Kupiec, Christoffersen, Basel, McNeil–Frey, DM, Clark–West, QLIKE
│   ├── evaluate.R         every out-of-sample table
│   ├── insample.R         model identification on the first training window
│   ├── benchmark.R        fixed vs dynamic compute cost; weekly vs daily re-estimation check
│   └── plots.R            figures
├── tests/testthat/        unit tests: OHIT vs brute force, Twohit, look-ahead checks, backtests
├── data/events/           CPI, NFP and FOMC release calendar (US/Eastern)
├── output/
│   ├── forecasts/         daily predictive distribution of every model (csv.gz)
│   ├── tables/            every number in this README (csv + markdown)
│   └── figures/
└── docs/methodology.md
```

## Reproduce

Requires R ≥ 4.3.

```r
install.packages(c("rugarch", "forecast", "xts", "zoo", "quantmod", "TTR", "tseries",
                   "sandwich", "lubridate", "ggplot2", "ragg", "knitr", "testthat"))
```

```bash
Rscript run_all.R evaluate      # all tables from the committed forecasts (seconds)
Rscript run_all.R figures       # all figures
Rscript -e 'testthat::test_dir("tests/testthat")'

Rscript run_all.R               # full pipeline from raw data (1.5-2 h on a laptop)
Rscript run_all.R benchmark     # timing of fixed vs dynamic model selection (~10 min)
Rscript run_all.R refitcheck    # weekly vs daily re-estimation on 100 NVDA days (~5 min)
```

The full run downloads prices from Yahoo Finance into `data/raw/`. That folder is not
committed, because Yahoo's terms do not allow redistribution. The run is checkpointed,
so if it is interrupted it resumes where it stopped. Setting `refit_every = 1` in
`run_all.R` reproduces the course version's daily re-estimation, at about five times the
cost.

## Limitations

* Squared daily returns are a noisy proxy for true variance. Intraday realised variance
  would sharpen the volatility comparison.
* Each stock is modelled on its own. A portfolio VaR would need a multivariate model such
  as DCC-GARCH or a copula.
* The window length, re-estimation frequency and test levels were fixed in advance, not
  tuned. Many tests are run, so individual p-values should be read with care.

## Credits

Course: *Time Series Analysis*, Spring 2026, National Tsing Hua University, taught by
Prof. Ching-Kang Ing. The original course project was joint work by Doris Lee and a
teammate. This repository is a re-implementation and extension of that project.

Code is licensed under the [MIT License](LICENSE). Raw market data are not redistributed;
the committed forecast files contain only the daily returns needed to score the forecasts.
