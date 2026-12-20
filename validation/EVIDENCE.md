# Independent checks and market evidence

Run from the repository root with R and Python (QuantLib 1.44.1).

## Does the network help?

Run `Rscript validation/repeat.R`. [Twelve paired splits](repeats.csv)
each use 8,000 training and 16,000 fresh evaluation paths. With access to
the short forward spread the network beats the cubic regression on 12/12
splits by 0.804 bp on average (95% paired t interval 0.634 to 0.975).
Holding random weights fixed and removing the spread gives -0.003 bp
(-0.091 to 0.085). The single-run advantage cannot be attributed to
neural architecture. These intervals describe simulation variability on
one synthetic fixture. The benefit of the extra state in cubic LSM is untested.

## Independent engine

Run `Rscript validation/g2/independent.R` then
`python validation/g2/independent.py`. Annual 30/360 synthetic schedules
preserve the original year fractions. QuantLib independently prices four
Europeans with errors below 0.000001 bp. Its G2 finite-difference Bermudan
prices are 153.026, 153.006 and 152.973 bp at 50, 100 and 150 spatial
nodes per factor. R Monte Carlo gives 153.173 bp (SE 0.647). This checks
the fixed-speed case. Black–Karasinski uses fixed mean reversion 0.1
and fits only the first European on an 80-step tree. The 240-step price
is 144.315 bp. Its calibration differs, so the gap cannot isolate model risk.

## One conditional market estimate

Download the [DTCC rates archive](https://pddata.dtcc.com/ppd/api/report/cumulative/cftc/CFTC_CUMULATIVE_RATES_2026_12_17.zip)
as day.zip and run `python validation/free_data/parity.py day.zip`.
Two reports at 14:04:50 UTC with opposite option types each show
EUR 323,330 premium on EUR 62 million at 3.255%. Under identical
physical settlement and upfront premiums, equal prices imply an ATM
forward by parity. The records could be linked or allocated straddle
legs. Settlement details and independent price formation remain unverified.

Use 20 same-day spot-starting OIS reports at eight tenors, taking medians
and bootstrapping with QuantLib €STR conventions. Several tenors have
only one trade. These are daily proxies, with possible later trades.
Assume ten annual unit coupons from January 2028 and ACT/365 expiry.
Annuity 8.5199 implies 55.40 normal volatility bp for 28 days into
ten years. Moving OIS quotes by ±25 bp gives 54.67–56.13 bp.
This checks sensitivity to discounting only. Repricing is an inversion
check. No independent market price or full swaption surface was validated.

## Basis risk

Run `Rscript validation/basis.R`. A one-year fixing with semiannual
payment accrual and correlated Gaussian OIS and spread shocks under the
payment measure matches analytic caplet prices within five standard errors.
This [example](basis.csv) covers one coupon. Joint tenor dynamics remain open.
