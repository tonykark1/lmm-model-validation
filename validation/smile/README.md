# Normal SABR smile study

From the repository root, run the base R checks and study.

```sh
Rscript validation/smile/check.R
Rscript validation/free_data/fetch.R
Rscript validation/smile/study.R validation/free_data/normal.csv validation/smile/results.csv
```

The fetch step requires network access and can be skipped if the CSV already exists. The first study argument defaults to that CSV. Omit the second argument to print without writing. See [data provenance](../free_data/README.md).

## Results

The OpenGamma test fixture has 18 expiry and swap tenor combinations with nine normal quotes each. The pooled fit error is 1.97 normal volatility bp. Refitting on just the seven interior strikes and predicting both outer strikes gives 6.39 bp RMSE across 36 withheld quotes. Applying the ATM quote at both wings gives 26.55 bp. The largest two-wing RMSE is 10.30 bp at three months into five years. All 18 original and fitted slices pass the sampled strike checks. This measures extrapolation within one fixture. It gives no evidence about future dates, live prices or the LMM correlation fit.

## Method and units

Supply a CSV for one valuation date and convention, with columns expiry and tenor in years, moneyness equal to strike minus forward, and vol in annualized absolute normal volatility. Enter 80 bp as 0.008. Each slice needs at least five distinct strikes including ATM and points on both sides. With beta zero the forward and strike can be translated together, so no yield curve is required to compare smiles. Actual swaption values require the correct forward, expiry and discounted annuity.

The code uses the first-order Hagan normal SABR approximation with beta fixed at zero ([formula and discussion, section on normal SABR](https://research-api.cbs.dk/ws/portalfiles/portal/98729776/1617240_modelling_the_volatility_smile_v20230514.pdf#page=33)). Three optimizer starts minimize mean squared normal volatility error. The function accepts positive custom weights. Alpha relative to the nearest ATM quote is bounded between exp(-4) and exp(4), absolute rho at 0.995, and nu times square root of expiry between zero and three. Boundary flags identify constrained solutions. Flat smiles can leave rho unidentified.

The package Bachelier function prices payer and receiver options through normal_swaption(). The checks require annuity-normalized payer prices to cover intrinsic value, adjacent slopes to lie in [-1, 0], and slopes to increase weakly across strikes. The fitted grid includes the observed knots and 201 uniformly spaced points between the extremes, merging near duplicates. These diagnostics cannot rule out violations between grid points, in the tails or across expiries. The smile fits do not change the LMM dynamics.

## Using the functions directly

```r
source("R/vol_black.R")
source("validation/smile/normal_sabr.R")
x <- subset(read.csv("validation/free_data/normal.csv"), expiry == 1 & tenor == 5)
fit <- fit_normal_sabr(0, x$moneyness, 1, x$vol)
print(fit$residuals)
print(subset(fit$fitted_grid, below_intrinsic | vertical | butterfly))
```
