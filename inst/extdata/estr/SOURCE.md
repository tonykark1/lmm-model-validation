# Euro short-term rate (€STR), real data

`estr_daily.csv`: daily €STR fixings in percent, 1 Oct 2019 to 3 Dec 2026, one row per
TARGET2 business day. Columns: `date, estr`. The date is the trade date the rate applies to.

- Source: ECB Data Portal, series `EST.B.EU000A2X2A25.WT` (volume-weighted trimmed mean rate),
  downloaded 4 Dec 2026 from
  `https://data-api.ecb.europa.eu/service/data/EST/B.EU000A2X2A25.WT?format=csvdata`.
- Reduced to the date and value columns. No values changed.
- Reuse: ECB statistics may be reused free of charge with the source acknowledged.

Used to compound backward-looking 3-month €STR rates (ACT/360, each rate applied for the
calendar days until the next business day) and to measure how the uncertainty of a
compounded rate decays through its accrual period.
