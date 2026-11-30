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

## Validation status

| Check | Tolerance | Result |
|---|---|---|
| V1 OIS quotes reprice on the final curve | < 1e-6 bp | 1.8e-12 bp (10 quotes) |
| V1 3M / 6M projection swaps and deposits reprice | < 1e-6 bp | exact (0 bp) |
| V1 DFs decreasing, forwards positive, flat between pillars | n/a | pass |
| V2 Black / Bachelier put-call parity and closed forms | 1e-12 | pass |
| V2 implied Black vol round trip | 1e-10 | pass |
| LMM, Rebonato, Bermudan | n/a | **not validated yet**: the LMM simulation crashes when more than one forward is alive |

Current suite: 77 pass, 2 fail (both in the LMM tests; the LMM engine rewrite is next).

### Curve fixes made so far
- OIS bootstrap: coupon dates between pillars were valued on an intermediate curve
  with flat extrapolation, so quotes did not reprice on the final curve (errors up to 2e-5).
  P(T_k) is now root-solved with the final interpolation.
- Projection bootstrap: a `for` loop over a Date vector dropped the Date class, so the
  bootstrap could not run. Also, intermediate forwards were set to the swap rate
  (a sawtooth curve); they are now one flat forward per pillar segment, solved exactly.
- Interpolation: unsorted nodes now raise an error instead of being silently re-sorted.
  Beyond the last pillar the last forward is extended; before, DFs were held flat,
  which meant a zero forward rate.
- Schedules are built from the start date, so month-end dates no longer drift
  (Jan-31, Feb-28, Mar-31 instead of Mar-28).
- `implied_vol_black` returns `NA` outside its range instead of silently returning 1e-6.

Conventions: the curve is anchored at spot (P(spot) = 1), and schedules are unadjusted.

## License

MIT
