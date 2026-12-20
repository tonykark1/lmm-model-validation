# How much do four European prices tell us about a Bermudan?

On the synthetic five-year fixture, seven LMM specifications match all four
European point estimates within 2 bp of notional. Their estimated Bermudan
prices span **148.49 to 164.06 bp**. The highest estimate also has a 9.74 bp
duality gap in the saved experiment, so exercise policy error deserves attention.

## Reproduce

From the repository root with R 4.2 or newer, run
`Rscript validation/run_frontier.R`. The first run downloads the pinned
OpenGamma fixture if missing. Add `--dtcc` to separately retrieve the
17 December 2026 public trade report. See [data provenance](free_data/README.md).
The external inputs stay local. The scripts use base R and the existing
[reference run](results/cross_model.rds) from commit 84a72a7.
Use `Rscript -e "testthat::test_local()"` for package regression tests.

## Calibration tolerance

[Study](frontier.R) · [Individual models](grid.csv) · [Ranges](ranges.csv)

| Max absolute European error (bp) | LMM settings | HW settings | Bermudan range (bp) |
|---:|---:|---:|---:|
| 1 | 5 | 0 | 148.49–157.05 |
| 2 | 7 | 0 | 148.49–164.06 |
| 5 | 7 | 1 | 148.49–169.88 |
| 10 | 7 | 7 | 144.81–169.88 |

The reference is the saved beta 0.1 LMM at a common strike. Each row screens
four co-terminal payer swaptions. The grid parameter is correlation decay for
LMM and annual mean reversion for Hull–White. European prices come from saved
Monte Carlo estimates for LMM and Jamshidian repricing for Hull–White.
Bermudans use saved LSM and tree estimates respectively. Sampling noise can
change membership near the threshold. The ranges describe this finite grid.
They provide neither confidence intervals nor arbitrage bounds.

## Independent experiments

* [G2++](g2/README.md) targets the Hull–White European vector separately.
  Fitting two additional mean-reversion speeds cuts maximum European error
  from 2.05 to 0.27 bp and changes the Bermudan estimate from 153.17 to
  168.64 bp against 170.24 bp. Both speeds reach constraints.
* [Exercise policy](policies.csv) uses 8,000 training and 16,000 fresh paths.
  A 32-unit tanh network with fixed random hidden weights and ridge output
  improves estimated payoff over cubic LSM by 0.92 bp (paired SE 0.37).
  It also observes the short forward spread. A single split cannot isolate the
  effect of the architecture. Neither policy has a new dual certificate.
* [Normal SABR](smile/README.md) yields 6.39 normal volatility bp RMSE on
  withheld wings versus 26.55 for flat ATM on 18 OpenGamma test slices.
  The original joint cap and swaption fit remains unchanged.
* [Accrued caplets](accrued.R) combine realized ECB overnight compounding
  with a flat last-fixing forecast and synthetic shifted volatility.
  The remaining rate has linear accrual decay. The scenario uses
  `regime=c(0.75,2)` in `lmm_simulate`, so instantaneous variance alternates
  between 0.25 and 1.75 times baseline at two expected switches per year.
  The simulator scales drift and variance together, using the start-of-step
  state. Independent switching precludes leverage. Nested dual restarts
  are disabled for this model. [Prices](accrued.csv) are bp of notional.
  This single-curve example assumes prior fixings are available.
* [Reverse-mode deltas](adjoint/README.md) reproduce 18 finite differences
  within 3.1e-11 for terminal-measure Euler caplets under fixed calibration.
* [Robust expected shortfall](robust/README.md) uses 5,184 rolling forecasts
  of ECB 10-year yield changes. A chosen Wasserstein radius of 0.05 yield bp
  increases average 97.5% ES from 10.59 to 12.59 yield bp by construction.

## What remains open

A historical executable EUR cube with synchronized discount and projection
curves is still missing. DTCC transactions lack sufficient context for direct
use as a volatility grid. Next steps include joint calibration, stochastic
basis dynamics, repeated policy comparisons with independent dual estimates,
and propagation of calibration sensitivities through the pricing stack.

See [updated evidence](EVIDENCE.md) for the same-input control, QuantLib checks and DTCC estimate.
