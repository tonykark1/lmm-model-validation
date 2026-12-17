# Data sources

All data in this folder is **synthetic or illustrative**, except `ecb/` (real ECB yield curves, see `ecb/SOURCE.md`) and `estr/` (real €STR fixings, see `estr/SOURCE.md`).

| File | What it is | Origin |
|---|---|---|
| `ois_example.csv` | OIS par rates, 1M–10Y | Synthetic, upward-sloping, from the original coursework |
| `deposits_3m.csv`, `swaps_3m.csv` | 3M deposit and 3M-float par swaps | Synthetic, from the original coursework |
| `deposits_6m.csv`, `swaps_6m.csv` | 6M deposit and 6M-float par swaps | Synthetic, from the original coursework |
| `atm_swaptions.csv` | ATM Black swaption vols | Synthetic, from the original coursework |
| `cap_vols_illustrative.csv` | ATM flat lognormal cap vols, 1Y–10Y | Illustrative. The shape (humped, peaking at 2Y) is typical of lognormal cap vols, but the levels are chosen by hand and are **not** quotes from any date or vendor |
| `holidays/*.csv` | A few TARGET / USNY holidays | Partial lists, for calendar tests only |

Cap and swaption vol quotes are not freely available, so calibration is validated two ways:
1. **Known-truth recovery.** Vols are generated from fixed abcd parameters and the calibration must recover them (see `tests/testthat/test-lmm-calibration.R`).
2. **Illustrative curve.** The full chain (strip caplets, calibrate abcd, simulate, reprice) is run on `cap_vols_illustrative.csv`.

To use real data, replace these files with quotes from a data vendor. For curves, the free ECB euro-area yield curves or US Treasury par yields work.
