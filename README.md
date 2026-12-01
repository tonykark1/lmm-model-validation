# rates-lmm: a validated LIBOR market model in R

An R package (`rateslmm`) that builds multi-curve discount and projection curves and calibrates a LIBOR/forward market model (LMM) to caps and swaptions. It prices European and Bermudan swaptions, with a Hull-White one-factor benchmark. **Every model is checked by an automated validation suite** of 207 checks and a reproducible [validation report](docs/validation_report.html).

The project began as CQF-style coursework spread across ten snapshot folders. Consolidating them showed that the original LMM engine, the Rebonato approximation and the Bermudan pricer were wrong, and that their tests could not detect it. This repo is the rewritten, tested version. The list of what was wrong and how it was found is part of the deliverable (see [Issues found and fixed](#issues-found-and-fixed)).

## What it does

| Area | Implementation |
|---|---|
| Curves | OIS bootstrap (exact repricing, log-linear DF); 3M/6M projection curves with OIS discounting |
| LMM | Terminal and spot measures; Euler or predictor-corrector; PCA factor reduction; antithetic variates; numeraire-deflated pricing |
| Volatility | Rebonato abcd instantaneous vol with per-forward k_i; cap-to-caplet stripping |
| Calibration | Caplets fix the vols; swaptions fix the correlation decay through the Rebonato formula |
| Products | Caplets, European payer swaptions (any fixed-leg frequency), Bermudan swaptions |
| Bermudan | Longstaff-Schwartz with a reusable exercise policy, an out-of-sample lower bound, and an Andersen-Broadie upper bound by nested simulation |
| Benchmark | Hull-White 1F: Jamshidian swaption pricing and calibration |

## Validation at a glance

| Check | Result |
|---|---|
| OIS / projection quotes reprice on the final curve | 1.8e-12 bp / exact |
| Deflated bonds are martingales (2 measures x 2 schemes, time-dependent vol) | all z-scores within 3.5 SE |
| Terminal vs spot measure prices agree | within 3 SE |
| Caplets: Monte Carlo vs Black | within 3 SE; 95% intervals cover 93-94% over 500 seeds (small residual bias, see below) |
| Monte Carlo error vs paths, 1k to 1M paths | slope -0.496 (theory -0.5); antithetics cut variance 1.36-1.47x |
| Rebonato swaption vol vs Monte Carlo | within noise on a synthetic structure; ~20 vol bp gap (1-1.5%) on the curve-based one, significant at 4M paths; day-count cause ruled out (open item) |
| HW1F Jamshidian vs direct Gaussian integration | 1e-8 |
| Bermudan 5y annual ATM: lower / upper bound | 150.8 / 152.3 bp; duality gap 1.47 +/- 0.04 bp (20k x 2k nested paths) |

The tests check the checks. With the LMM drift sign flipped, as in the original code, the caplet and martingale tests fail by up to 22 standard errors:

![drift check](docs/figures/04_drift_check.png)

More figures: [curves](docs/figures/01_curves.png), [caplet calibration](docs/figures/02_caplet_calibration.png), [MC convergence](docs/figures/03_mc_convergence.png), [Rebonato vs MC](docs/figures/05_rebonato_vs_mc.png).

## Issues found and fixed

| Area | Original behaviour | Fix |
|---|---|---|
| OIS bootstrap | Coupons between pillars priced on a half-built curve; quotes off by up to 2e-5 | Root-solve each pillar on the final interpolated curve |
| Projection bootstrap | Could not run (Date class lost in a loop); sawtooth forwards | One flat forward per pillar segment, solved exactly |
| LMM drift | Sum over j >= i with a + sign: no valid measure | Correct terminal and spot drifts |
| LMM correlation | Transposed Cholesky sub-block gave the wrong covariance | Eigen factor loadings with unit diagonal |
| LMM fixings | Recorded only if the time grid hit the date, so most were empty | Every fixing date is a grid point |
| Swaptions | Each forward taken at its own fixing; deterministic discounting under a stochastic measure | Forwards at expiry; numeraire deflation |
| Rebonato | Normal instead of Black variance, wrong weights, and a circular test | Corrected formula, tested against identities and Monte Carlo |
| Bermudan | One snapshot returned the European price to make a failing test pass | LSM policy, out-of-sample lower bound, dual upper bound |

## Layout

```
R/                      package source (curves_*, vol_*, lmm_*, hw1f, bermudan_lsm, validation_studies)
man/                    help pages, generated from roxygen comments
tests/testthat/         207 checks; R CMD check --as-cran is clean (about 2.5 min)
inst/extdata/           synthetic / illustrative data, with SOURCE.md
validation/             report source, figure script, study runner, saved results
docs/                   rendered validation report and figures
scripts/run_all.R       end-to-end pipeline: curves -> HW1F -> caps -> abcd -> correlation
```

## Run it

```sh
R CMD build . && R CMD INSTALL rateslmm_0.1.0.tar.gz
Rscript -e "testthat::test_dir('tests/testthat', package = 'rateslmm', load_package = 'installed')"
Rscript scripts/run_all.R
Rscript validation/make_figures.R                 # about 4 min
Rscript validation/run_studies.R report 8         # about 2 min on 8 cores
quarto render validation/validation_report.qmd    # then move the HTML to docs/
```

### Overnight reference run

`Rscript validation/run_studies.R overnight 10` runs the studies at reference size. It took 1 h 47 min on
10 cores and saved `validation/results/overnight.rds`, which the report uses when present. What it showed
beyond the report-size run:

- **Time-step bias** is significant at one step per period (Euler 4.2 SE, predictor-corrector 3.4 SE),
  and within noise from two steps on.
- **A residual caplet bias** of 0.044 bp (0.4% of price, z = -2.4) shows up at 1M paths. This matches
  93-94% interval coverage. The likely cause is midpoint vol per time step instead of exact integrated
  variance (roadmap item B).
- **The Rebonato gap** (~20 vol bp) is real. Replacing ACT/360 accruals with ACT/365 periods moves it
  by only 0.3 vol bp, so the day-count explanation is rejected.

## Limitations

- **Single-curve LMM.** Bonds come from simulated forwards; the OIS-projection basis is not modelled.
- **Lognormal forwards.** There is no displaced diffusion, so negative rates are not supported.
- **No smile.** Cap stripping ignores the smile, and the Rebonato weights are frozen.
- **Data.** All data is synthetic or illustrative ([SOURCE.md](inst/extdata/SOURCE.md)). The illustrative cap and swaption sets are not jointly consistent, so the correlation fit leaves 237 vol bp RMSE, and the pipeline reports it.
- **Schedules** are unadjusted, and the curve is anchored at spot.

## License

MIT
