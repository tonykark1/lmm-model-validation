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
| Caplets: Monte Carlo vs Black | within 3 SE; 95% intervals cover 96-98% over 100 seeds |
| Monte Carlo error vs paths | slope -0.47 (theory -0.5); antithetics cut variance 1.3-1.5x |
| Rebonato swaption vol vs Monte Carlo | within noise on a synthetic structure; 10-36 vol bp gap on the curve-based one (open item) |
| HW1F Jamshidian vs direct Gaussian integration | 1e-8 |
| Bermudan 5y annual ATM: lower / upper bound | 150.3 / 152.1 bp; duality gap 1.8 +/- 0.3 bp |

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
tests/testthat/         207 checks, run by R CMD check (about 2.5 min)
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

### Overnight reference run (prepared, not yet run)

`Rscript validation/run_studies.R overnight 10` runs the same studies at reference size. It saves
`validation/results/overnight.rds` after each study, and the report picks that file up automatically.

| Study | Overnight size | Aim |
|---|---|---|
| MC convergence | up to ~1M paths | the 1/sqrt(N) law over three decades |
| Interval coverage | 500 seeds | test the 3-SE test limits with numbers |
| Antithetics | 40 seeds x 40k paths | stable variance-reduction factors |
| Time-step bias | Euler vs PC, 1-32 steps, 100 x 40k paths each | resolve the bias the report-size run cannot |
| Bermudan bounds | 20k outer x 2k inner | duality gap to about 0.1 bp |
| Rebonato gap | 4M paths per swaption, ACT/360 vs ACT/365 accruals | explain or confirm the 10-36 vol bp gap |

Estimated at 2.5-3.5 hours on 10 cores, scaled from the report-size timings (not yet measured).
Memory stays under about 1 GB per worker.

## Limitations

- **Single-curve LMM.** Bonds come from simulated forwards; the OIS-projection basis is not modelled.
- **Lognormal forwards.** There is no displaced diffusion, so negative rates are not supported.
- **No smile.** Cap stripping ignores the smile, and the Rebonato weights are frozen.
- **Data.** All data is synthetic or illustrative ([SOURCE.md](inst/extdata/SOURCE.md)). The illustrative cap and swaption sets are not jointly consistent, so the correlation fit leaves 237 vol bp RMSE, and the pipeline reports it.
- **Schedules** are unadjusted, and the curve is anchored at spot.
- **Help pages** (Rd) are not generated yet. Functions are documented in roxygen-style comments in `R/`.

## License

MIT
