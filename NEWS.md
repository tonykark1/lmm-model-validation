# rateslmm (development version)

* Independent cross-check of the Hull-White 1F prices with QuantLib 1.44
  (`validation/quantlib_crosscheck.py`): Europeans agree to 0.0001 bp, the Bermudan to 0.02 bp
  with a 256-step tree. The 32-step tree in the report is 0.4 bp high (finding F14).
* Model card at the top of the README.
* Optional two-state variance process in `lmm_simulate()`. The default leaves
  the paths unchanged. Nested Bermudan bounds require the original process.
* G2++ European and Bermudan prices checked against QuantLib 1.44.1.
  The Bermudan differs by 0.20 bp (Monte Carlo SE 0.65 bp).
* Compare exercise policies on fresh paths, vary the tolerance on the four
  European prices and check caplet deltas against central differences.
* Regression and neural exercise rules compared on identical inputs, with upper bounds
  (`validation/exercise_inputs/`). The default rule is 9.1 bp low in the high-decay stress case (finding F15).
* Corrected that comparison. The regression penalty had not been tuned. With both methods tuned, the network
  no longer beats regression in any of the nine cases (finding F16).
* `price_bermudan_lsm()` has an optional exercise rule, `rule = "ends"`, which sees the first and last remaining forward
  as well as the swap rate. On 60,000 fresh paths of a flat-curve test case it adds 0.3, 1.0 and 3.9 bp at correlation
  decay 0.02, 0.1 and 1. The default is unchanged.
* Separate studies of normal SABR smiles, DTCC premiums, partly accrued
  overnight caplets, basis risk and expected shortfall in `validation/`.

# rateslmm 0.1.0 (2026-12-15)

First public release. The package was rebuilt from ten coursework snapshots: the original
LMM engine, the Rebonato approximation and the Bermudan pricer were wrong, and their tests could
not tell. See "Validation findings" in the README for the full list with severities.

## Pricing and calibration
* OIS bootstrap with exact repricing, and 3M/6M projection curves with OIS discounting.
* LMM engine rewritten: correct terminal- and spot-measure drifts, eigen factor loadings with PCA
  reduction, every fixing on the time grid, and numeraire-deflated payoffs.
* Euler, predictor-corrector and Glasserman-Zhao (arbitrage-free) stepping, and antithetic variates.
* abcd vols with per-forward k_i, caplet stripping, and correlation calibrated to swaptions with
  the Hull-White (2000) formula (corrected Rebonato formula optional).
* Bermudan swaptions by Longstaff-Schwartz, with an out-of-sample lower bound and an
  Andersen-Broadie upper bound. Hull-White 1F Jamshidian pricing, calibration and trinomial tree.
* Forward market model for compounded overnight rates (€STR/SOFR) and displaced diffusion for
  negative rates.

## Validation studies
* Martingale and measure-equivalence tests. Monte Carlo convergence, coverage and time-step bias.
* Rebonato vs Hull-White (2000) vs Monte Carlo swaption vols, with the source of the 20 vol bp gap.
* Swaption delta-hedge backtest and scenario P&L by full revaluation.
* Cross-model Bermudan (HW1F tree vs LMM) and correlation model risk from ECB-estimated correlation.
* 19-year VaR/ES backtest on the ECB AAA curve: Gaussian vs Student-t shocks, recalibration from
  past errors, and Kupiec, Christoffersen, Basel, Acerbi-Szekely, Berkowitz and FZ0 scoring.

## Engineering
* R CMD check --as-cran on every push. 420 tests, including golden results that pin every number
  and stay stable across BLAS/LAPACK builds.
* Reproducible Quarto validation report published with GitHub Pages.
