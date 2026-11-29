# rates-lmm

R package (`rateslmm`) for interest-rate modelling:

- OIS discount curve and multi-curve (3M/6M) projection-curve bootstrapping
- LIBOR/forward market model (LMM) Monte Carlo, with Euler and predictor-corrector schemes and PCA factor reduction
- Rebonato swaption-vol approximation and LMM vol calibration to ATM swaptions
- Hull-White one-factor calibration and swaption pricing
- Bermudan swaptions by least-squares Monte Carlo (LSM)
- SABR smiles, Black greeks and scenario risk

> **Status: consolidation in progress.** This repo replaces ten coursework snapshots
> (`fixed_income_lmm_r`, `_m2` ... `_m11`). The code is currently the m11 snapshot,
> ported unchanged into package form. Known model bugs are being fixed and a validation
> suite is being added. Until that work is done, the numbers are **not** validated.

## Layout

```
R/                 package source (curves_*, vol_*, lmm_*, hw1f, bermudan_lsm, risk_*)
tests/testthat/    unit tests (run with R CMD check or testthat::test_local())
inst/extdata/      example market data (synthetic) and holiday calendars
validation/legacy/ original walkthrough scripts, to be replaced by a validation report
scripts/run_all.R  end-to-end pipeline driven by configs/default.yaml
```

## Quickstart

```sh
R CMD build .
R CMD INSTALL rateslmm_0.1.0.tar.gz
Rscript -e "testthat::test_dir('tests/testthat', package = 'rateslmm', load_package = 'installed')"
Rscript scripts/run_all.R configs/default.yaml
```

## Current test baseline (m11 code, unchanged)

21 expectations pass and 13 fail:

- OIS par repricing is off by up to ~2e-5.
- Some tests build date vectors that lose their `Date` class.
- The LMM simulation crashes when more than one forward is alive.

Each of these is tracked in the consolidation plan.

## License

MIT
