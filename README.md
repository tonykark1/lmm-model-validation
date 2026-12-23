# LIBOR market model validation in R

An R package (`rateslmm`) that builds multi-curve discount and projection curves and calibrates a LIBOR/forward market model (LMM) to caps and swaptions. It prices European and Bermudan swaptions, with a Hull-White one-factor benchmark, and runs a 19-year risk backtest on real ECB curves. The package has automated tests (R CMD check on every push) and a reproducible [validation report](https://tonykark1.github.io/lmm-model-validation/validation_report.html).

[![R-CMD-check](https://github.com/tonykark1/lmm-model-validation/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/tonykark1/lmm-model-validation/actions/workflows/R-CMD-check.yaml) [![coverage](https://img.shields.io/badge/coverage-83%25-brightgreen)](https://github.com/tonykark1/lmm-model-validation/actions/workflows/test-coverage.yaml) [![release](https://img.shields.io/badge/release-v0.1.0-blue)](NEWS.md)

## Model card

| | |
|---|---|
| **Purpose** | Price and risk-manage vanilla and Bermudan swaptions with a LIBOR/forward market model, and validate it against analytic results, a Hull-White 1F benchmark, QuantLib and 19 years of ECB curve data |
| **Intended use** | Research, teaching and model-validation practice: challenger model, benchmark studies, backtests |
| **Out of scope** | Production pricing or hedging, smile-dependent products, multi-curve basis risk, anything that needs market-calibrated vols |
| **Data** | Synthetic or illustrative curves and vols for pricing. ECB AAA Svensson curves (2004-2026) and €STR fixings (2019-2026) for the risk and RFR studies ([SOURCE.md](inst/extdata/SOURCE.md)) |
| **Key assumptions** | Single-curve LMM with OIS discounting, lognormal or displaced-lognormal forwards, abcd vol with exponential or estimated correlation, Longstaff-Schwartz exercise |
| **Known weaknesses** | No smile in the LMM, displacement set by hand, vols not market-calibrated (correlation fit RMSE 249 vol bp), 20 bp HW1F-vs-LMM Bermudan model risk, Gaussian VaR too thin in the tails ([findings](#validation-findings)) |
| **Headline checks** | Martingale tests pass under 2 measures and 2 schemes. Bermudan duality gap 1.5 bp. HW1F prices match QuantLib to 0.0001 bp (Jamshidian) and 0.02 bp (Bermudan tree). The G2++ Bermudan is within 0.2 bp of QuantLib |

**Headline result.** Hull-White 1F and the LMM, both calibrated to the same co-terminal European swaptions (they agree to within 4.5 bp), price the same 5y Bermudan 20 bp apart: 170.2 bp against 149.7 bp. With forward correlation estimated from ECB data the LMM moves by only 3.7 bp, so the gap is mainly the choice of model, not its inputs.

![Headline chart](Headline.png)

[Vector chart](Headline.pdf) · [Saved results](validation/results/cross_model.rds) · [Method](R/validation_studies.R) · reproduce with `Rscript validation/run_studies.R cross_model 8`

Built with AI coding assistants (Claude, Codex). Every result is reproducible from the scripts in this repo and checked by CI on each push.

## Quick start

Install (see [Run it](#run-it)), then, in about 7 seconds:

```r
library(rateslmm)
ext <- function(f) read.csv(system.file("extdata", f, package = "rateslmm"))
val <- as.Date("2025-01-02")

# 1. Curves: OIS discounting, 3M projection
ois  <- ois_bootstrap(ext("ois_example.csv"), val)
proj <- projection_curve_bootstrap(ois, val, float_freq = "3M",
                                   deposits = ext("deposits_3m.csv"), swaps = ext("swaps_3m.csv"))
tn   <- tenor_from_projection(proj$forwards, val)

# 2. Vols: strip caplets from cap quotes, fit abcd with per-forward k_i
cal <- calibrate_abcd(tn$T_fix, strip_caplet_vols(tn, ois$interpolate(tn$ends), ext("cap_vols_illustrative.csv"))$vol)
round(c(cal$par, rmse_bp = cal$rmse_bp), 4)   # abcd shape; k_i then fits each caplet exactly
#>      a       b       c       d rmse_bp
#> 0.0340  0.3623  1.4537  0.1262 60.0158

# 3. LMM Monte Carlo: an ATM caplet against Black with the same integrated vol
fx  <- study_fixture()                  # 5y annual tenor structure used in the report
sim <- lmm_simulate(fx$F0, fx$deltas, fx$T_fix, fx$T_pay, vol = fx$vol, beta = 0.1,
                    n_paths = 20000L, antithetic = TRUE, P0_fix1 = fx$P0_fix1, seed = 1L)
i <- 12L; K <- sim$F0[i]
v <- sqrt(integrate(function(t) sapply(t, function(u) fx$vol(u)[i]^2), 0, fx$T_fix[i])$value / fx$T_fix[i])
mc <- price_caplet_mc(sim, i, K)
c(mc = mc$price, se = mc$se, black = price_caplet_black(sim, i, K, v)) * 1e4   # bp of notional
#>      mc      se   black
#> 11.1089  0.1307 11.2437

# 4. Bermudan payer swaption by Longstaff-Schwartz, exercisable at 4 dates
unlist(price_bermudan_lsm(sim, c(5L, 9L, 13L, 17L), 20L, 0.031, m = 4L)[c("price", "se")]) * 1e4
#>    price       se
#> 157.8127   0.9293
```

The original coursework tests missed errors in the LMM engine, the Rebonato approximation and the Bermudan pricer. [Validation findings](#validation-findings) rates each one by severity and links the test that now catches it.

Short on time? Read the [one-page summary](docs/summary.md): three findings, three figures.

## What it does

| Area | Implementation |
|---|---|
| Curves | OIS bootstrap (exact repricing, log-linear DF) and 3M/6M projection curves with OIS discounting |
| LMM | Term rates (LIBOR-style) or compounded overnight rates (€STR/SOFR forward market model), displaced diffusion for negative rates, terminal and spot measures, Euler, predictor-corrector or Glasserman-Zhao (arbitrage-free) stepping, PCA factor reduction, antithetic variates and numeraire-deflated pricing |
| Volatility | Rebonato abcd instantaneous vol with per-forward k_i and cap-to-caplet stripping |
| Calibration | Caplets fix the vols, while swaptions fix the correlation decay through the Hull-White (2000) formula (Rebonato optional) |
| Scenarios | Swaption P&L under parallel, twist and butterfly OIS curve shocks, by full revaluation of the annuity and forward |
| Hedging | Delta-hedge backtest of a swaption with the forward swap along LMM paths, at any rebalancing frequency and hedge vol |
| Real-data risk | One-day and ten-day VaR and expected shortfall for five swap books using the ECB AAA euro-area curve |
| Products | Caplets, European payer swaptions (any fixed-leg frequency), Bermudan swaptions |
| Bermudan | Longstaff-Schwartz with a reusable exercise policy, an out-of-sample lower bound, and an Andersen-Broadie upper bound by nested simulation |
| Benchmark | Hull-White 1F: Jamshidian swaption pricing, calibration, and a trinomial tree for Bermudans |

## LIBOR is gone, so why an LMM?

Because the same engine prices the rates that replaced it. With `rate = "rfr"` the simulator becomes the forward market model of Lyashenko and Mercurio (2019): each forward keeps moving through its accrual period with linearly decaying vol, and a coupon is known only when it is paid, as for €STR or SOFR compounded in arrears. On real €STR fixings (2019–2026) the unknown part of a 3-month compounded rate shrinks during the period almost as the model says. With `shift > 0` the forwards are displaced lognormal, so the model also handles the 2014–2021 negative-rate curves and normal-vol quotes.

## Validation at a glance

| Check | Result |
|---|---|
| OIS / projection quotes reprice on the final curve | 1.8e-12 bp / exact |
| Deflated bonds are martingales (2 measures x 2 schemes, time-dependent vol) | all z-scores within 3.5 SE |
| Terminal vs spot measure prices agree | within 3 SE |
| Caplets: Monte Carlo vs Black | within 3 SE. 95% intervals cover 93-94% over 500 seeds (within noise, and a fresh-seed probe found no bias) |
| Monte Carlo error vs paths, 1k to 1M paths | slope -0.496 (theory -0.5). Antithetics cut variance 1.36-1.47x |
| Rebonato / Hull-White (2000) swaption vols vs Monte Carlo (4M paths per cell) | Rebonato -20.2 vol bp, HW2000 +0.5 vol bp mean. The gap is explained by frozen weights against an annual fixed leg |
| HW1F Jamshidian vs direct Gaussian integration | 1e-8 |
| Independent cross-check with QuantLib 1.44: same curve, (a, sigma), strike and 5y Bermudan ([script](validation/quantlib_crosscheck.py), [results](validation/results/quantlib_crosscheck.csv)) | Jamshidian Europeans agree to 0.0001 bp. The Bermudan agrees to 0.02 bp (QuantLib tree) and 0.07 bp (QuantLib finite differences) once our tree uses 256 steps a quarter. The 32-step tree in the report is 0.4 bp high |
| Delta hedge of a 2y x 3y swaption, 2 to 512 rebalances (200k paths) | error falls with slope -0.47 to a 3.6 bp floor (5 bp with humped vols). With a vol 3 pts off, mean P&L = vega x error (14.4 bp) and its sign holds on 99-100% of paths |
| Same Bermudan, HW1F tree vs LMM, both fitted to the same co-terminal Europeans (max European 112 bp in both) | HW1F 170 bp vs LMM 150 bp. The Europeans agree within 4.5 bp and the LMM bounds are 1.6 bp apart, so most of the 20 bp is model risk: mean reversion vs correlation, which the Europeans do not pin down |
| Same Bermudan, LMM with forward correlation estimated from ECB data (5 structures x 4 dates x 2 windows, all fitted to the same Europeans) | Prices span 147.9-151.6 bp, about 10% of the premium and far below the 20 bp HW1F-vs-LMM spread. One factor is 1.6 bp low against the full matrix, three components match it, and a fitted exponential is 0.9 bp high |
| Bermudan 5y annual ATM: lower / upper bound | 150.8 / 152.3 bp, with a duality gap of 1.47 +/- 0.04 bp (20k x 2k nested paths) |
| ECB euro curve risk, 27 Gaussian variants, Aug 2007 to Nov 2026 (4,925 days) | All 27 breach their one-day 99% VaR on more than 1% of days, and the plain lognormal model cannot run in the 2014-2021 negative-rate years. Period breakdown in section 10 of the [validation report](https://tonykark1.github.io/lmm-model-validation/validation_report.html) |
| €STR forward market model: RFR caplets vs Black with decayed variance and real €STR fixings 2019-2026 | MC within 1 SE. The unknown part of a compounded rate decays like (1-f)^1.86 (model 1.5, no-decay 0.5) |
| Swaption scenario P&L, parallel / twist / butterfly shocks | Zero bump gives zero P&L, payer minus receiver P&L equals the forward swap's P&L to 1e-12, and small bumps match Black delta to 1e-6. Full revaluation sits above the delta estimate on both sides (gamma), +281 / -173 bp for a +/-100 bp parallel move |
| Shifted LMM on the ECB curve of 9 Mar 2020 (all forwards -79 to -108 bp) | caplets match shifted Black (max z 1.5). Terminal and spot agree. Normal-vol round trip 1e-10 |
| ECB euro curve risk, Student-t vs Gaussian shocks (1-day 99% VaR, 20 variant-book pairs) | Mean breach rate 1.71% Gaussian, 1.15% t(5), 1.36% fitted-df t. The t(5) model has a lower FZ0 score in all 20 pairs, significantly lower in 6 after a Holm correction for 20 tests (13 uncorrected) |
| ECB euro curve risk, Gaussian forecasts recalibrated from their own past errors (500-day window, 90 variant-book pairs, 4,425 days) | Rescaling the width leaves 85/90 one-day forecasts failing Kupiec. A rolling conformal multiplier on the 99% VaR leaves 2/90. For the 10-year payer book the variance is about right but the 99% quantile is about 12% short: a tail-shape error. Breaches still cluster (Christoffersen rejects 40/90) |

The tests check the checks. With the LMM drift sign flipped, as in the original code, the caplet and martingale tests fail by up to 22 standard errors:

![drift check](docs/figures/04_drift_check.png)

More figures: [curves](docs/figures/01_curves.png), [caplet calibration](docs/figures/02_caplet_calibration.png), [MC convergence](docs/figures/03_mc_convergence.png), [Rebonato vs MC](docs/figures/05_rebonato_vs_mc.png), [hedge P&L](docs/figures/06_hedge_pnl.png), [HW1F vs LMM Bermudan](docs/figures/07_cross_model_bermudan.png), [ECB risk backtest](docs/figures/08_risk_backtest.png), [Student-t shocks](docs/figures/09_risk_backtest_t.png), [€STR](docs/figures/10_rfr_estr.png), [negative rates](docs/figures/11_negative_rates.png), [scenario P&L](docs/figures/12_scenario_pnl.png), [recalibrated risk forecasts](docs/figures/13_risk_recalibration.png), [correlation model risk](docs/figures/14_corr_model_risk.png).

## Further validation studies

* **How much does the European fit tell us?** Seven LMM correlation settings price all four co-terminal Europeans within 2 bp of the reference LMM. The 5y Bermudan ranges from 148.49 to 164.06 bp. At the high end the duality gap is 9.74 bp, so exercise error matters too. [Prices by model](validation/grid.csv)
* **A weak exercise rule hides model risk.** Between correlation decays 0.02 and 1.0 the standard rule shows a 15.9 bp spread. A rule that sees the whole curve shows 24.1 bp, and its price is within 0.7 bp of its upper bound. Decay 1.0 is a stress case. [Bounds](validation/exercise_inputs/README.md#what-it-means-for-model-risk)

![same Europeans, different Bermudans](docs/figures/16_same_europeans.png)

* **G2++ against QuantLib.** On the same curve and exercise dates, the two-factor model gives 153.17 bp by Monte Carlo (SE 0.65 bp) and 152.97 bp by finite differences in QuantLib. The four European prices agree to better than 0.000001 bp. [Cross-check](validation/g2/independent.py)
* **Does a neural network improve the exercise policy?** Over 12 runs it gains 0.80 bp on cubic Longstaff-Schwartz when it also sees the spread between the short forward and the swap rate. Give both regressions just the swap rate and the difference falls to -0.003 bp (95% interval -0.091 to 0.085 bp). [Paired runs](validation/repeats.csv)
* **Better inputs or a better algorithm?** In 4,530 larger runs, regression that also sees the first and last forward rate beats a network with the same inputs in all nine cases. With the full curve the network wins all nine, by 0.07 to 1.08 bp. In the stress case regression still gets 96% of the network's 7.90 bp gain at the central strike, but at low decay it does worse than the simple cubic. [Study](validation/exercise_inputs/README.md) · [Chart](docs/figures/15_exercise_inputs.png)
* **EUR swaptions.** Two DTCC reports on 17 December 2026 give an implied normal vol of 55.4 bp if the call and put have the same settlement terms and the premiums are paid upfront. The normal SABR study uses a separate OpenGamma test surface. Neither study supplies the LMM calibration. [Data and filters](validation/free_data/README.md)

[Run the R studies](validation/FRONTIER.md) · [QuantLib, exercise policies and the DTCC example](validation/EVIDENCE.md)

## Validation findings

**Scope and intended use.** Pricing and risk of vanilla and Bermudan swaptions in a single-curve LMM with OIS discounting, for research and model-validation practice. It is not a production pricing library. Inputs are illustrative except the ECB and €STR data (see [Limitations](#limitations)).

Findings are written up as a model-validation team would. **Severity**: High = prices or risk wrong by more than noise, Medium = wrong in some cases or not usable, Low = cosmetic. **Status**: Fixed (a test fails on the old behaviour), Mitigated (the default avoids it and the residual is measured), or Open (accepted and disclosed).

| ID | Area | Finding | Severity | Status | Evidence |
|---|---|---|---|---|---|
| F1 | LMM drift | Drift summed over j >= i with a + sign, which matches no valid measure | High | Fixed | `test-lmm-martingale.R`. With the old sign the caplet checks fail by up to 22 SE (report section 2) |
| F2 | LMM correlation | Transposed Cholesky sub-block gave the wrong shock covariance | High | Fixed | `test-lmm-core.R` (factor loadings, caplets vs Black) |
| F3 | LMM fixings | Forwards recorded only if the time grid hit the fixing date, so most were empty | High | Fixed | `test-lmm-core.R` (no NA fixings) |
| F4 | Swaptions | Each forward taken at its own fixing, deterministic discounting under a stochastic measure | High | Fixed | `test-lmm-martingale.R` (terminal and spot measures agree) |
| F5 | Rebonato | Normal instead of Black variance, wrong weights, and a test that built its target with the function under test | High | Fixed | `test-lmm-mapping.R` (identities, Monte Carlo, known-beta recovery) |
| F6 | Bermudan | One snapshot returned the European price to make a failing test pass | High | Fixed | `test-bermudan-lsm.R` (>= every European, dual upper bound) |
| F7 | OIS bootstrap | Coupons between pillars priced on a half-built curve, quotes off by up to 2e-5 | Medium | Fixed | `test-bootstrap-ois.R` (reprices to < 1e-6 bp) |
| F8 | Projection bootstrap | Could not run (Date class lost in a loop), with sawtooth forwards | Medium | Fixed | `test-projection-curve.R` |
| F9 | Rebonato approximation | Frozen float-leg weights against an annual fixed leg bias swaption vols by -20 vol bp | Medium | Mitigated | Hull-White (2000) is the default (+0.5 vol bp), report section 5 |
| F10 | Time stepping | One step per period biases a 1y caplet by 4 SE (Euler) | Low | Mitigated | Bias within noise from 2 steps per period (report section 4) |
| F11 | Model risk | HW1F and LMM fitted to the same Europeans price the Bermudan 20 bp apart | Medium | Open, disclosed | Report section 9. Correlation estimated from data moves the LMM only 3.7 bp |
| F12 | Market risk | Gaussian one-day 99% VaR on the ECB curve breaches too often (mean 1.71%) and breaches cluster | Medium | Mitigated | Student-t shocks 1.15%, conformal recalibration passes Kupiec in 88/90, clustering remains (report section 10) |
| F13 | Calibration data | Illustrative cap and swaption sets are not jointly consistent (correlation fit RMSE 249 vol bp) | Medium | Open, data | The pipeline reports the RMSE. No free market vols exist |
| F14 | HW1F tree | At 32 steps a quarter the tree overprices the Bermudan by 0.4 bp against QuantLib (0.2% of the price) | Low | Open, accepted | Converges to QuantLib at 256 steps a quarter, negligible against the 20 bp model gap ([cross-check](validation/results/quantlib_crosscheck.csv)) |
| F15 | Bermudan exercise rule | The default cubic rule sees only the swap rate. It leaves 1.5 bp to its upper bound in the base case and 9.1 bp in the high-decay stress case | Medium | Open, disclosed | A rule that sees the full curve cuts the gaps to 0.6 and 0.7 bp ([study](validation/exercise_inputs/README.md)) |

## Layout

```
R/                      package source (curves_*, vol_*, lmm_*, hw1f, hw1f_tree, bermudan_lsm, hedge_backtest, validation_studies)
man/                    help pages, generated from roxygen comments
tests/testthat/         package regression tests. Run with R CMD check --as-cran
inst/extdata/           synthetic / illustrative inputs and ECB AAA curve data, with SOURCE.md
validation/             report source, study and backtest runners, figure script, saved results
docs/                   rendered validation report and figures
scripts/run_all.R       end-to-end pipeline: curves -> HW1F -> caps -> abcd -> correlation
```

## Numerical reproducibility

Eigenvector signs differ between LAPACK builds (reference BLAS vs OpenBLAS). They leave the covariance unchanged but change individual Monte Carlo paths for a fixed seed, so the regression fixture pins the signs used when the golden results were recorded. Pricing code is unaffected. A deep out-of-the-money caplet in the first accrual period can have no positive payoffs, so its sample standard error is zero. That case is checked against numerical integration instead.

## Run it

The package needs R 4.2 or later and only base R packages. The tests use testthat. The scripts also use yaml, knitr (report) and png (`validation/check_same.R`), and the report is rendered with Quarto. Run all commands from the repository root.

```sh
R CMD build . && R CMD INSTALL rateslmm_0.1.0.tar.gz
R CMD check --as-cran rateslmm_0.1.0.tar.gz
Rscript scripts/run_all.R                                 # curves -> HW1F -> caps -> abcd -> correlation
Rscript validation/run_studies.R report 8                 # MC convergence, coverage, time step, Bermudan bounds (~2 min)
Rscript validation/run_studies.R hedge 10                 # also: cross_model, corr_risk, approximations, caplet_probe
Rscript validation/run_studies.R rfr_shift 200000         # ESTR forward market model + negative rates (~2 min)
Rscript validation/run_risk_backtest.R gauss 20 20000 10  # ECB risk, 27 Gaussian variants, checkpointed
Rscript validation/score_risk_backtest.R gauss 1370
Rscript validation/run_risk_backtest.R t 20 20000         # Student-t shocks (~1 h on 20 cores)
Rscript validation/score_risk_backtest.R t                # t vs Gaussian, FZ0 Diebold-Mariano
Rscript validation/score_risk_backtest.R recal            # recalibrate from past errors (~1.5 min)
Rscript validation/quantlib_inputs.R && python validation/quantlib_crosscheck.py   # QuantLib cross-check (pip install QuantLib)
Rscript validation/make_figures.R                         # all 14 figures (~4 min)
cd validation && quarto render validation_report.qmd      # then move the HTML to docs/
```

The example runs all ECB forecasts at 20,000 paths. To reproduce the saved
mixed-path study from an empty checkpoint directory, run the first 137 chunks
at 200,000 paths with `RISK_MAX_CHUNKS=137`, then clear that variable and resume at
20,000. The `1370` passed to the scorer marks those first forecast dates. Both runs use 10 forecast dates per chunk.

### Overnight reference run

`Rscript validation/run_studies.R overnight 10` (1 h 47 min on 10 cores) reruns the studies at reference size. The report uses `validation/results/overnight.rds` when present. It showed:

- Time-step bias is significant only at one step per period (Euler 4.2 SE, predictor-corrector 3.4 SE).
- An apparent 0.044 bp caplet bias (z = -2.4 at 1M paths) was noise from shared seeds: a fresh-seed probe found all |z| < 0.7.
- The ~20 vol bp Rebonato gap comes from frozen float-leg weights against an annual fixed leg. Hull-White (2000) with moving weights matches Monte Carlo (+0.5 vol bp mean). Report section 5 has the hypothesis table.

## Limitations

- Single-curve LMM. Bonds come from simulated forwards. The OIS-projection basis is not modelled.
- Shift and RFR. The displacement is set by hand (no market smiles to calibrate it). The RFR model runs under the terminal measure only.
- No smile. Cap stripping ignores the smile, and the Rebonato weights are frozen.
- Data. Pricing and calibration inputs are synthetic or illustrative ([SOURCE.md](inst/extdata/SOURCE.md)). The illustrative cap and swaption sets are not jointly consistent, so the correlation fit (Hull-White 2000) leaves 249 vol bp RMSE, and the pipeline reports it.
- Real-data risk. The ECB AAA government curve proxies for swap curves. Risk forecasts use the terminal-measure drift.
- Schedules are unadjusted, and the curve is anchored at spot.

## License

MIT. Copyright (c) 2026 Antonios Karkantzelis.
