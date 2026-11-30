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
| LMM caplets vs Black, terminal and spot measure | 3 SE | pass (9 strikes/expiries per measure) |
| LMM terminal vs spot measure agree | 3 SE | pass |
| V4 deflated bonds are martingales: 2 measures x 2 schemes, time-dependent vol | 3.5 SE max, mean < 2 | pass |
| V4 swaptions agree across measures; caplets match Black with integrated variance | 3 SE | pass |
| Bermudan >= co-terminal Europeans, monotone in strike | 2 SE | pass |
| V3 cap stripping recovers known caplet vols; caps reprice | 1e-10 vol / 1e-12 price | pass |
| V3 abcd calibration recovers known parameters | < 0.01 vol bp RMSE | pass |
| V3 illustrative caps: abcd-only fit RMSE; k_i range | n/a | 60 vol bp; k_i in [0.93, 1.06] |
| V3 calibrated LMM reprices stripped caplets by MC | 4 SE (4 correlated caplets) | pass |
| V6 Rebonato: swap rate = model curve, one period = caplet vol, rho = 1 limit | 1e-12 | pass |
| V6 Rebonato vs LMM MC, synthetic tenor (1x2 to 5x5) | 0.5 vol pt + 3 SE | pass; gap within MC noise (< 1 SE at 16 steps/period) |
| V6 Rebonato vs LMM MC, curve-based tenor (5x5 grid, figure 5) | n/a | Rebonato 10-36 vol bp below MC (0.5-1.7% relative), largest at short expiry; cause not yet isolated |
| V6 correlation calibration recovers a known beta | 1e-5 | pass |
| MC convergence, HW1F | n/a | **not validated yet** (figure 3 shows SE slope -0.54) |

Vol data is synthetic or illustrative (no free cap or swaption quotes); see `inst/extdata/SOURCE.md`.
The two illustrative sets are not jointly consistent: calibrating the correlation to the coursework
swaption table gives beta = 0.045 with 237 vol bp RMSE, because the long swaption vols exceed what the
cap curve allows even with perfect correlation. That is reported by `scripts/run_all.R`, not hidden.

### Rebonato fix
The coursework formula returned a normal variance (it never divided by S0^2), put an extra
1/(1 + delta F) in the weights, and mixed a fixed-leg annuity with float accruals. Its test built the
targets with the same function, so it always passed. It now uses frozen weights delta_i P_i / A and
integrated abcd covariances. It is tested against identities and against Monte Carlo, and the correlation
calibration is tested by recovering a known beta.

Figures: `docs/figures/` (regenerate with `Rscript validation/make_figures.R`).

Current suite: 176 checks, all pass. With the drift sign flipped, the caplet checks miss by 5-7 SE and
the bond martingale check by 22 SE, so they catch the original bug.

### LMM engine fixes
The original simulation could not run: it crashed with more than one live forward. Its design also had these errors:
- Wrong drift: it summed j >= i with a + sign. Now terminal (-sum over j > i) or spot (+sum over live j <= i).
- Wrong correlated shocks (transposed Cholesky sub-block). Now factor loadings from an
  eigen-decomposition, with optional PCA reduction and unit diagonal kept.
- Forwards were dated at their payment date, and fixings were only recorded if the time grid
  happened to land on them. Now every fixing date is a grid point, and fixing uses the start date.
- Swaptions used each forward at its own fixing. Now all bonds come from the forward vector at expiry.
- Payoffs were discounted with deterministic OIS factors under a stochastic measure. Now every
  payoff is deflated by the simulated numeraire (P(t,T_N) or the rolled bank account).
- The predictor-corrector scheme and antithetic variates are options of one engine (`lmm_simulate`).
- The Bermudan LSM was rebuilt on the same numeraire framework.

Limitation: single-curve LMM. Bonds are implied by the simulated forwards; the OIS-projection
basis is not modelled.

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
