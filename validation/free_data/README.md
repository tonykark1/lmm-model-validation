# Public EUR swaption inputs

Run these commands from the repository root. Both support a local file
instead of downloading. Generated CSVs are excluded from Git. Check provider
terms before redistribution or commercial use. Public access alone does
not establish redistribution rights.

## Dated volatility fixture

`Rscript validation/free_data/fetch.R` optionally accepts the local Java file.
[OpenGamma Strata](https://github.com/OpenGamma/Strata/blob/171b1c3c9347e36534f014779064b1ff1bc19216/modules/pricer/src/test/java/com/opengamma/strata/pricer/swaption/SwaptionCubeData.java)
labels its EUR data 29 February 2016. Copyright OpenGamma, Apache 2.0
[source license](https://github.com/OpenGamma/Strata/blob/main/LICENSE.txt).
The script verifies the pinned file checksum and extracts DATA_ARRAY_FULL
into normal.csv. Six expiries and three swap tenors in years each have nine
strike offsets from -200 to +200 bp. Moneyness and annual normal volatility
are decimal rates. These are software test inputs with no verified dealer
provenance, timestamped bid/ask or matching curves.

## Reported transactions

`Rscript validation/free_data/dtcc.R 2026-12-17` optionally accepts a local
ZIP after the date. Source is the [DTCC public dissemination dashboard](https://pddata.dtcc.com/)
CFTC cumulative rates archive. On the reference date 23,399 reports yield
seven eligible EUR European swaption records in dtcc_2026-12-17.csv.
Read identifiers as character strings. Premium and notional are EUR and
premium_bp is 10,000 times their ratio. The script filters new standalone
same-day trades, drops capped amounts and excludes identifiers referenced
by later events in that file. Subsequent corrections on other dates are
not reconciled. This sample covers publicly disclosed trades only.
Do not infer a market mid or volatility without verifying settlement,
premium timing, underlying conventions and matching intraday curves.
