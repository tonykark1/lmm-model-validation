# LMM model validation: a tested LIBOR / €STR market model in R

[![R-CMD-check](https://github.com/tonykark1/lmm-model-validation/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/tonykark1/lmm-model-validation/actions/workflows/R-CMD-check.yaml)

An R package (`rateslmm`) that builds multi-curve discount and projection curves and calibrates a LIBOR/forward market model (LMM) to caps and swaptions. It prices European and Bermudan swaptions, with a Hull-White one-factor benchmark. **Every model is checked by an automated validation suite** and a reproducible [validation report](https://tonykark1.github.io/lmm-model-validation/validation_report.html).

The project began as CQF-style coursework spread across ten snapshot folders. Consolidating them showed that the original LMM engine, the Rebonato approximation and the Bermudan pricer were wrong, and that their tests could not detect it. This repo is the rewritten, tested version. The list of what was wrong and how it was found is part of the deliverable (see [Issues found and fixed](#issues-found-and-fixed)).

**Short on time?** Read the [one-page summary](docs/summary.md): three findings, three figures.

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
| Delta hedge of a 2y x 3y swaption, 2 to 512 rebalances (200k paths) | error falls with slope -0.47 to a 3.6 bp floor (5 bp with humped vols). With a vol 3 pts off, mean P&L = vega x error (14.4 bp) and its sign holds on 99-100% of paths |
| Same Bermudan, HW1F tree vs LMM, both fitted to the same co-terminal Europeans (max European 112 bp in both) | HW1F 170 bp vs LMM 150 bp: a 20 bp model-risk spread from mean reversion vs correlation, which the Europeans do not pin down |
| Bermudan 5y annual ATM: lower / upper bound | 150.8 / 152.3 bp, with a duality gap of 1.47 +/- 0.04 bp (20k x 2k nested paths) |
| ECB euro curve risk, 27 Gaussian variants, Aug 2007 to Nov 2026 (4,925 days) | All 27 breach their 99% VaR on more than 1% of days, and the plain lognormal model cannot run in the 2014-2021 negative-rate years. Period breakdown in section 10 of the [validation report](https://tonykark1.github.io/lmm-model-validation/validation_report.html) |
| €STR forward market model: RFR caplets vs Black with decayed variance and real €STR fixings 2019-2026 | MC within 1 SE. The unknown part of a compounded rate decays like (1-f)^1.86 (model 1.5, no-decay 0.5) |
| Swaption scenario P&L, parallel / twist / butterfly shocks | Zero bump gives zero P&L, payer minus receiver P&L equals the forward swap's P&L to 1e-12, and small bumps match Black delta to 1e-6. Full revaluation sits above the delta estimate on both sides (gamma), +281 / -173 bp for a +/-100 bp parallel move |
| Shifted LMM on the ECB curve of 9 Mar 2020 (all forwards -79 to -108 bp) | caplets match shifted Black (max z 1.5). Terminal and spot agree. Normal-vol round trip 1e-10 |
| ECB euro curve risk, Student-t vs Gaussian shocks (1-day 99% VaR, 20 variant-book pairs) | Mean breach rate 1.71% Gaussian, 1.15% t(5), 1.36% fitted-df t. The t(5) model has a lower FZ0 score in all 20 pairs, significantly lower in 6 after a Holm correction for 20 tests (13 uncorrected) |

The tests check the checks. With the LMM drift sign flipped, as in the original code, the caplet and martingale tests fail by up to 22 standard errors:

![drift check](docs/figures/04_drift_check.png)

More figures: [curves](docs/figures/01_curves.png), [caplet calibration](docs/figures/02_caplet_calibration.png), [MC convergence](docs/figures/03_mc_convergence.png), [Rebonato vs MC](docs/figures/05_rebonato_vs_mc.png), [hedge P&L](docs/figures/06_hedge_pnl.png), [HW1F vs LMM Bermudan](docs/figures/07_cross_model_bermudan.png), [ECB risk backtest](docs/figures/08_risk_backtest.png), [Student-t shocks](docs/figures/09_risk_backtest_t.png), [€STR](docs/figures/10_rfr_estr.png), [negative rates](docs/figures/11_negative_rates.png), [scenario P&L](docs/figures/12_scenario_pnl.png).

## Issues found and fixed

| Area | Original behaviour | Fix |
|---|---|---|
| OIS bootstrap | Coupons between pillars priced on a half-built curve, with quotes off by up to 2e-5 | Root-solve each pillar on the final interpolated curve |
| Projection bootstrap | Could not run (Date class lost in a loop), with sawtooth forwards | One flat forward per pillar segment, solved exactly |
| LMM drift | Sum over j >= i with a + sign: no valid measure | Correct terminal and spot drifts |
| LMM correlation | Transposed Cholesky sub-block gave the wrong covariance | Eigen factor loadings with unit diagonal |
| LMM fixings | Recorded only if the time grid hit the date, so most were empty | Every fixing date is a grid point |
| Swaptions | Each forward taken at its own fixing, with deterministic discounting under a stochastic measure | Forwards at expiry and numeraire deflation |
| Rebonato | Normal instead of Black variance, wrong weights, and a circular test | Corrected formula, tested against identities and Monte Carlo |
| Bermudan | One snapshot returned the European price to make a failing test pass | LSM policy, out-of-sample lower bound, dual upper bound |

## Layout

```
R/                      package source (curves_*, vol_*, lmm_*, hw1f, hw1f_tree, bermudan_lsm, hedge_backtest, validation_studies)
man/                    help pages, generated from roxygen comments
tests/testthat/         package regression tests; run with R CMD check --as-cran
inst/extdata/           synthetic / illustrative inputs and ECB AAA curve data, with SOURCE.md
validation/             report source, figure script, study runner, saved results
docs/                   rendered validation report and figures
scripts/run_all.R       end-to-end pipeline: curves -> HW1F -> caps -> abcd -> correlation
```

## Run it

```sh
R CMD build . && R CMD INSTALL rateslmm_0.1.0.tar.gz
R CMD check --as-cran rateslmm_0.1.0.tar.gz
Rscript scripts/run_all.R
Rscript validation/make_figures.R                 # about 4 min
Rscript validation/run_studies.R report 8         # about 2 min on 8 cores
Rscript validation/run_hedge.R 10                 # hedge backtest, about 2 min on 10 cores
Rscript validation/run_cross_model.R 10           # HW1F vs LMM Bermudan, about 2 min on 10 cores
Rscript validation/run_risk_backtest.R 20 20000 10 # ECB risk, checkpointed
Rscript validation/fig_risk_backtest.R             # figure 08 after the ECB run
Rscript validation/run_risk_backtest_t.R 20 20000  # Student-t shocks, about 1 h on 20 cores
Rscript validation/score_risk_t.R                  # t vs Gaussian, FZ0 Diebold-Mariano
Rscript validation/fig_risk_backtest_t.R           # figure 09
Rscript validation/run_rfr_shift.R 200000          # RFR + negative rates, about 2 min
Rscript validation/fig_rfr_shift.R                 # figures 10-11
Rscript validation/fig_scenario_pnl.R              # figure 12, seconds
cd validation
quarto render validation_report.qmd                # then move the HTML to docs/
```

The example runs all ECB forecasts at 20,000 paths. To reproduce the saved
mixed-path study from an empty checkpoint directory, run the first 137 chunks
at 200,000 paths with `RISK_MAX_CHUNKS=137`, then clear that variable and resume at
20,000 with `RISK_HIGH_PATH_DAYS=1370`. Both runs use 10 forecast dates per chunk.

### Overnight reference run

`Rscript validation/run_studies.R overnight 10` runs the studies at reference size. It took 1 h 47 min on
10 cores and saved `validation/results/overnight.rds`, which the report uses when present. What it showed
beyond the report-size run:

- **Time-step bias** is significant at one step per period (Euler 4.2 SE, predictor-corrector 3.4 SE),
  and within noise from two steps on.
- **An apparent caplet bias** (0.044 bp, z = -2.4 at 1M paths) turned out to be noise. The midpoint-vol
  explanation was rejected analytically: it gives +0.0008 bp, the wrong sign and 50 times too small. A
  fresh-seed probe with 1M paths per cell found no bias at any step size (all |z| < 0.7). The 256k-1M
  convergence points share seeds, which made the fluctuation look persistent.
- **The Rebonato gap** (~20 vol bp, 1-1.5% of the vol) is explained. It is the same across measures,
  schemes, step sizes, horizons, day counts and curve shapes, and the Hull-White (2000) formula with
  moving weights matches Monte Carlo (+0.5 vol bp mean over 25 cells). Rebonato's frozen float-leg
  weights do not fit swaptions that pay an annual fixed leg against quarterly floats (+12 to +28 vol bp in
  every setup tried). With matching legs the formulas coincide on a flat curve and are within about 6 vol bp
  on a realistic slope. See section 5 of the report for the hypothesis table.

## Limitations

- **Single-curve LMM.** Bonds come from simulated forwards. The OIS-projection basis is not modelled.
- **Shift and RFR.** The displacement is set by hand (no market smiles to calibrate it). The RFR model runs under the terminal measure only.
- **No smile.** Cap stripping ignores the smile, and the Rebonato weights are frozen.
- **Data.** Pricing and calibration inputs are synthetic or illustrative ([SOURCE.md](inst/extdata/SOURCE.md)). The illustrative cap and swaption sets are not jointly consistent, so the correlation fit (Hull-White 2000) leaves 249 vol bp RMSE, and the pipeline reports it.
- **Real-data risk.** The ECB AAA government curve proxies for swap curves. Risk forecasts use the terminal-measure drift.
- **Schedules** are unadjusted, and the curve is anchored at spot.

## License

MIT. Copyright (c) 2026 Antonios Karkantzelis.
