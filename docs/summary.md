# rates-lmm in one page

An R package that builds euro rate curves, calibrates a LIBOR market model (LMM) to caps and swaptions, prices European and Bermudan swaptions, and checks every result with an automated validation suite. A Hull-White one-factor model serves as the benchmark. The work is framed as a model-validation exercise: find what is wrong, prove it, fix it, and measure the model against independent benchmarks and real data.

Methods used: interest-rate modelling (multi-curve bootstrap, LMM, HW1F, cap stripping), Monte Carlo design and error control, backtesting statistics (Kupiec, Christoffersen, Basel zones, Acerbi-Szekely, Berkowitz, FZ0 with Diebold-Mariano), R package engineering (testthat, R CMD check, reproducible Quarto report).

---

## 1. The original code was wrong, and its tests could not tell

Consolidating ten coursework snapshots turned up eight defects. The worst: the LMM drift matched no valid measure, the correlated shocks had the wrong covariance, and one Bermudan pricer quietly returned the *European* price to make a failing test pass. After the rewrite, martingale tests check every measure and scheme. With the old drift sign put back, those tests fail by up to 22 standard errors, so the suite catches the bug it was built for.

![Drift check: the corrected drift passes, the original fails](figures/04_drift_check.png)

## 2. Two models fitted to the same market disagree on the Bermudan by 20 bp

Hull-White 1F and the LMM were both calibrated to the same co-terminal European swaptions. The largest is worth 112 bp in both, and the four agree within 4.5 bp. On the 5y Bermudan they still differ: 170 bp (HW1F) against 150 bp (LMM). The Europeans do not pin down the trade-off between mean reversion and forward correlation, so most of these 20 bp are model risk. Estimating the LMM correlation from ECB data moves its price by only 3.7 bp. The LMM price is bracketed by a lower and an upper bound 1.5 bp apart (Andersen-Broadie duality gap).

![HW1F vs LMM Bermudan](figures/07_cross_model_bermudan.png)

## 3. On 19 years of real ECB curves, Gaussian VaR is too thin. Fat tails fix most of it

Every day from August 2007 to November 2026 (4,925 days), the model forecast 1-day and 10-day VaR and expected shortfall for five swap books. All 27 Gaussian variants breach their one-day 99% VaR more often than 1% (average 1.71%), and the plain lognormal model breaks down in the 2014-2021 negative-rate years. Rerunning with Student-t shocks on the same days and random numbers cuts the average breach rate to 1.15%, and to 1.01% with EWMA volatility. The t version scores better on the joint VaR/ES loss in 20 of 20 comparisons, significantly in 6 after a Holm correction for multiple testing.

![Gaussian vs Student-t by swap book](figures/09_risk_backtest_t.png)

Beyond LIBOR, the same engine runs the €STR/SOFR forward market model (rates compounded in arrears). On real €STR fixings, the unknown part of a 3-month compounded rate shrinks through the period almost as the model predicts. A displaced-diffusion option prices caplets on the fully negative ECB curve of March 2020.

---

Limitations. Cap and swaption vols are synthetic or illustrative, not market quotes. The real-data backtest uses the ECB AAA government curve as a proxy for swap rates. The LMM is single-curve, and its displacement for negative rates is set by hand.

Full details: [README](../README.md) · [validation report](https://tonykark1.github.io/lmm-model-validation/validation_report.html)
