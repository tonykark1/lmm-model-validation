# G2++ challenger

Run `Rscript validation/g2/run.R` from the package root. Uses base R and the
committed synthetic study in `validation/results/cross_model.rds`. The script
sources the current package code and fails on a failed numerical check.
No data download or installed package is required.

The targets are the four saved **common-strike HW1F Jamshidian payer prices**.
They differ from the original ATM volatility targets. Both G2++ fits minimize
the unweighted sum of squared price errors in bp and hold correlation at -0.65.
Neither fit uses the Bermudan price.

| Synthetic study | Largest absolute European residual (bp) | Bermudan (bp of notional) | MC SE (bp) |
|---|---:|---:|---:|
| Saved HW1F tree | n/a | 170.24 | n/a |
| G2++ with second volatility zero, original HW1F parameters | <0.000001 | 169.49 | 0.64 |
| G2++ speeds fixed at 0.1 and 0.8 | 2.05 | 153.17 | 0.65 |
| G2++ speeds fitted in [0.01,0.35] and [0.55,2] | 0.27 | 168.64 | 0.64 |

The fixed-speed fit has diffusion scales 0.00973 and 0.02258. Fitting speeds
pushes both to the closest permitted values (0.35 and 0.55) and yields scales
0.01538 and 0.02431. Speed constraints are illustrative. With the tighter fit
most of the price gap vanishes. These points cannot identify a pure factor-count
effect or establish worst-case bounds.

## Model and checks

Use a single discount curve and two correlated Gaussian OU factors with a
deterministic shift that reproduces the initial curve. Times are year fractions.
Exercise starts a swap immediately, at the first reset or a later coupon date.
Pass positive accruals and a nonnegative decimal strike. The discount function
must accept a vector of times. The simulation resets the R random seed.

* European prices condition on one factor under the expiry measure. The
  remaining shock has a monotone exercise boundary, so integration uses a
  scalar root and normal tails inside Gauss-Hermite quadrature. Checks cover
  the one-factor limit, doubling quadrature order and exchanging factors.
* The Bermudan simulation uses exact centered OU transitions under the final
  bond measure. With covariance V and centered state X, the time-zero-scaled
  price of a U-bond relative to the final T-bond is
  `P0(U) exp(d'X - d'Vd/2)`, where `d = B(T-t)-B(U-t)`.
  This avoids discretizing the short-rate integral. Each simulated European
  must agree with the conditional formula within five standard errors.
* Cubic least-squares continuation functions use 30,000 training paths.
  Another 60,000 paths evaluate the policy. Reported standard errors condition
  on the fitted policy and exclude regression bias, training variability and
  calibration uncertainty. The policy provides a lower estimate in expectation.
  The one-factor run is checked against the saved tree with a tolerance for
  discretization and exercise bias. No dual upper bound is computed here.
