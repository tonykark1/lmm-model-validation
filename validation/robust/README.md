# Robust expected shortfall of ten-year yield changes

Run from the package root with base R.

```sh
Rscript validation/robust/check.R
Rscript validation/robust/study.R validation/robust/results.csv
```

The [ECB AAA government curve](../../inst/extdata/ecb/SOURCE.md) supplies one Svensson fit per observation date. Loss is the increase in the constant-maturity 10-year continuous zero rate in yield bp. This proxy for long duration risk ignores carry, convexity and changes in DV01. It is separate from the swap-book LMM simulation.

Each forecast uses the 500 preceding observed changes. The realized move on the forecast date enters scoring only. The historical VaR q is the empirical 97.5th percentile. The empirical expected shortfall is q plus the average positive part of loss minus q divided by the tail probability p = 0.025, including fractional weight on the quantile.

For an unrestricted real-valued loss and a Wasserstein-1 ball of radius r measured in yield bp, the worst-case ES equals empirical ES + r/p. For any fixed q the excess loss function is 1-Lipschitz, so transport can add at most r/p to ES. Moving the highest p fraction of probability upward by r/p costs r and achieves this bound, splitting an atom when necessary. The radius grid is a sensitivity exercise with no fitted confidence level.

Across 5,184 forecasts from 16 August 2006 through 30 November 2026, historical ES averaged 10.59 bp. A radius of 0.05 bp raises this average to 12.59 bp by construction. The empirical VaR breach rate was 3.11%, above the nominal 2.5%. Only ES is stressed, so VaR breaches stay unchanged.

The reported residual is q + max(realized loss - q, 0)/p - forecast ES. It has mean zero at correct conditional VaR and ES. A positive sample average suggests insufficient tail allowance at the chosen threshold, but VaR misspecification can affect this diagnostic too. No inference about statistical significance or optimal radius is made.
