# ECB euro-area yield curve (real data)

`ecb_aaa_svensson_daily.csv`: daily Svensson parameters of the euro-area
yield curve for **AAA-rated central government bonds**, 6 Sep 2004 to 30 Nov 2026
(5,685 business days).

- Source: ECB Data Portal, series `YC.B.U2.EUR.4F.G_N_A.SV_C_YM.{BETA0,BETA1,BETA2,BETA3,TAU1,TAU2}`,
  downloaded 2 Dec 2026 from
  `https://data-api.ecb.europa.eu/service/data/YC/B.U2.EUR.4F.G_N_A.SV_C_YM.BETA0+BETA1+BETA2+BETA3+TAU1+TAU2?format=csvdata`.
- Reshaped to one row per date. No values changed. Columns: `date, beta0, beta1, beta2, beta3, tau1, tau2`.
- Spot rate in percent, continuous compounding:
  z(m) = b0 + b1 (1 - e1)/x1 + b2 ((1 - e1)/x1 - e1) + b3 ((1 - e2)/x2 - e2), x = m / tau, e = exp(-x).
- Methodology: ECB technical notes,
  https://www.ecb.europa.eu/stats/financial_markets_and_interest_rates/euro_area_yield_curves/
- Reuse: ECB statistics may be reused free of charge with the source acknowledged.

This is a government bond curve, not a swap (EURIBOR or €STR) curve. In the risk
backtest it stands in for the forward curve the LMM models.
