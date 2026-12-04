# Roadmap: next extensions

Each extension builds on the package's pricing or validation work. Every item keeps the
project's rule: **no new model without a validation test that would catch it being wrong.**
Estimates are focused hours. References are from the standard texts; verify them before
citing them.

| # | Extension | Why | Est. |
|---|---|---|---|
| A | Displaced-diffusion LMM + normal-vol quoting | Market quotes normal vols; lognormal cannot handle negative rates | 6–8 h |
| B | Swaption-approximation and discretisation study | Closes the open 10–36 vol bp Rebonato gap | 8–10 h |
| C | RFR Forward Market Model (SOFR / €STR) | LIBOR has ceased; this is the post-LIBOR version of the model | 10–12 h |
| D | Cross-model Bermudan: HW1F vs LMM | Classic model-risk exercise | 8 h |
| E | Hedge-P&L backtest (chosen: validation roles) | Shows how the model behaves as a hedging tool | 6 h |
| R | Real-data risk backtest | Tests VaR and expected shortfall against observed euro curve moves | Done |

**Before starting:** let the overnight run finish. A changes `lmm_simulate()`, and the running
workers load the installed package.

---

## A. Displaced-diffusion LMM and normal vols

*Brigo & Mercurio (2006); Rebonato (2002).* Each forward follows a lognormal process in
L_i + s_i: dL_i = (L_i + s_i)(mu_i dt + sigma_i dW_i).

**Tasks**
1. `lmm_simulate(shift = 0)`: simulate X_i = L_i + s_i. Drift terms use
   delta_j (L_j + s_j) / (1 + delta_j L_j). Store the shift in the sim object.
2. `price_caplet_black(..., shift)`: shifted Black (F + s, K + s). Add `implied_vol_bachelier()`
   and `normal_to_shifted_vol()` (match ATM prices).
3. Rebonato with shifted forwards (weights on L + s, divided by (S0 + s)^2).
4. Cap stripping from **normal** vols: `strip_caplet_vols(..., quote = "normal")`.
5. Data: an illustrative normal-vol cap curve, plus a curve with negative short-end rates.

**Validation**
- With s = 0, every existing test and result is reproduced exactly (regression guard).
- Caplets vs shifted Black within 3 SE, including with negative forwards.
- The V4 martingale tests pass with s > 0 under both measures.
- Normal vol -> shifted vol -> price -> normal vol round trip to 1e-10.

**Done when** the report has a "negative rates" section, and the README limitation is removed.

## B. Swaption approximations and arbitrage-free discretisation

*Hull & White (2000); Jäckel & Rebonato (2003); Glasserman & Zhao (2000).*

**Tasks**
1. `swaption_vol_hw2000()`: Hull-White refinement. Weights include dS/dF_i terms instead of
   frozen delta P / A.
2. Use the overnight `study_rebonato_gap` results (ACT/360 vs ACT/365 accruals) to confirm or
   rule out the day-count explanation. Report the outcome either way.
3. Heatmap of Rebonato, Hull-White 2000 and MC over the 5x5 grid, at two vol levels and two
   correlation levels. This shows where frozen weights break.
4. `lmm_simulate(scheme = "gz")`: Glasserman-Zhao scheme under the terminal measure. It
   discretises the deflated bond differences, so it is martingale exactly on the grid.

**Validation**
- For one-period swaptions, all approximations equal the caplet vol (identity).
- The Glasserman-Zhao scheme passes the V4 martingale tests at **1 step per period**, where
  Euler is expected to fail. That is a direct, testable claim from the paper.
- Time-step study: GZ vs Euler vs predictor-corrector bias (reuses `study_timestep`).

**Done when** the open item in the README and report is closed with a measured explanation.

**Status: done (2026-12-01).**
- `swaption_vol_hw2000()` and `lmm_simulate(scheme = "gz")` are implemented and tested.
- **The gap is explained.** Rebonato's frozen float-leg weights do not fit an annual fixed leg against
  quarterly floats. The Hull-White (2000) formula matches Monte Carlo (+0.5 vol bp mean over 25 cells,
  4M paths each), against -20.2 for Rebonato. Day count, Monte Carlo measure/scheme/step/horizon, and
  curve specifics were ruled out first. A mid-investigation claim that "HW2000 is lower still" came
  from a quick check with a quarterly fixed leg, and is superseded.
- **The Glasserman-Zhao claim is confirmed:** deflated bonds stay martingale at one step per period
  with 40% vols.
- **A side finding:** a stress case (annual periods, 8%, 50% vol) gives heavy-tailed terminal-measure
  deflators, where the Monte Carlo SE itself is unreliable. Don't use it to compare schemes.
- **Not done:** the planned exact per-step variance. Its motivating bias turned out to be noise.

## C. RFR Forward Market Model

*Lyashenko & Mercurio (2019), "Looking Forward to Backward-Looking Rates".* The forward
compounded rate R_i keeps evolving through its own accrual period [T_(i-1), T_i]. Its vol
decays to zero at T_i, so the rate is only fully known at payment.

**Tasks**
1. `lmm_simulate(rate = c("term", "rfr"), decay = "linear")`:
   - forwards stay alive until T_pay;
   - vol is multiplied by g_i(t) = min(1, (T_i - t)/(T_i - T_(i-1)))+ inside the accrual period;
   - every T_pay is a grid point;
   - the numeraire is unchanged.
2. Caplet on the compounded rate, paid at T_i. Black price with the effective variance
   int_0^(T_i) sigma^2 g^2 dt (closed form for linear decay).
3. Swaptions: unchanged at expiry (no accrual started), so this is a regression check.
4. Data: illustrative SOFR forward curve and cap vols. Optional: real SOFR fixings from FRED
   (needs your OK to download).
5. Rename the user-facing docs to "forward market model (LIBOR and RFR)".

**Validation**
- With decay switched off, the result equals the term-rate LMM exactly.
- RFR caplet MC vs effective-variance Black within 3 SE, for several accrual positions.
- V4 martingale tests with rate = "rfr".
- In-arrears check: a caplet that has started accruing has lower vol than its term-rate twin.

**Done when** the README answers "LIBOR is gone, so why an LMM?" with a working RFR model.

## D. Cross-model Bermudan: Hull-White 1F vs LMM

*Andersen & Piterbarg (2010); Longstaff, Santa-Clara & Schwartz (2001).*

**Tasks**
1. `hw1f_tree()`: Hull-White trinomial tree fitted to the OIS curve, with
   `hw1f_bermudan_tree()` for Bermudan payers.
2. Calibrate both models to the **co-terminal** ATM swaptions of the 5y Bermudan: HW1F
   (a, sigma), and the LMM (abcd + beta via Rebonato).
3. Price the same Bermudan with HW1F (tree), the LMM with 1 factor, and the LMM with full
   rank. Show the bound interval for each LMM.
4. Explain the gap: one factor means perfect correlation, which makes switching between
   co-terminal swaps worthless. Plot the Bermudan premium over the max European against beta.

**Validation**
- The tree reprices zero-coupon bonds and the Jamshidian Europeans within 1e-4.
- The tree converges in the number of steps.
- The 1-factor LMM Bermudan approaches the HW1F number when both fit the same Europeans.

**Done when** the report has a model-risk section: same instrument, same Europeans,
different Bermudan, with the mechanism explained.

**Status: done (2026-12-01).** Report section 9, figure 7, `tests/testthat/test-hw1f-tree.R`,
`validation/run_cross_model.R`. Calibration used HW2000 rather than Rebonato, per item B.
- The tree reprices bonds to 1e-13 and Europeans within 0.3 bp of Jamshidian, which itself
  matches direct integration to 1e-9.
- Same Europeans (max 112 bp): HW1F 170 bp vs LMM 150 bp (beta = 0.1). Both premiums grow with
  intertemporal decorrelation: beta in the LMM (37 bp at one factor, 52 bp at beta = 1),
  mean reversion in HW1F (28 bp at a = 0, 58 bp at the fitted a = 0.51).
- Expectation corrected: the one-factor LMM does not converge to HW1F. Both are one-factor, but
  cross-date correlation comes from mean reversion in HW1F and from the vol term structure in
  the LMM. They match at a of about 0.15.
- The LSM duality gap grows with decorrelation (0.06 / 1.6 / 10 bp at beta = 0 / 0.1 / 1), so a
  richer regression basis is needed for strongly decorrelated LMMs.

## E. Choose one, depending on target role

**E1 — Pricing roles: pathwise Greeks** (*Glasserman & Zhao, 1999*)
- Pathwise delta and vega for caplets and swaptions in the LMM (differentiate the payoff along
  the path; the indicator gives a smooth estimator).
- Compare against bump-and-revalue with common random numbers, and against Black analytic
  Greeks.
- Show the variance of the pathwise estimator vs the bump estimator across bump sizes.

**E2 — Validation roles: hedge-P&L backtest**
- Sell a swaption and delta-hedge it with the underlying forward swap along LMM paths, at
  rebalancing frequencies from 1 to 64 per year.
- The hedge-error distribution should shrink like 1/sqrt(rebalances) (Black hedging under
  the model).
- Then hedge with a **mis-specified** vol: P&L drift should match the vega x vol-error
  prediction. This is a model-risk result.

**Done when** the report has the chosen section, with a figure and a test.

**Status: E2 done (2026-12-01).** Report section 8, figure 6, `tests/testthat/test-hedge.R`,
`validation/run_hedge.R` (200k paths per setup, 2 min on 10 cores).
- At the right vol the hedge error falls with slope -0.47 (one-forward Black case: -0.5). It
  levels off at about 5 bp under humped vols, because a constant hedge vol cannot follow a
  time-varying swap vol. Under flat vols there is almost no floor.
- With the vol 3 points wrong, the mean P&L matches vega x error (about 14.4 bp). The sign is
  near-certain at 512 rebalances (99-100% of paths), and the spread stays above the right-vol floor.

---

## R: real-data risk backtest

**Status: done (2026-12-03).** Section 10 of the validation report and figure 08 use
ECB AAA euro-area government curves to test 1-day and 10-day risk forecasts on five
swap books. The 27 Gaussian variants compare three volatility estimators, three
forward dynamics and three correlation structures across three rate regimes.

The plain lognormal risk model loses coverage when non-positive forwards enter its
calibration window. The shifted-lognormal and normal risk variants retain coverage.

Follow-up (done): multivariate Student-t shocks on 8 of the variants, scored with the
FZ0 joint (VaR, ES) loss and Diebold-Mariano tests. Fat tails bring the mean 1-day 99%
breach rate from 1.71% to 1.15% (5 df) and never score significantly worse at 1 day.
Item A tracks displaced diffusion for the pricing and calibration engine.

---

## Order (target: model-validation roles; E2 chosen)

1. **B** -> milestone: "Rebonato gap explained". It closes the open item, uses the overnight
   results, and benchmarking an approximation against Monte Carlo is core validation work.
2. **E2** -> milestone: "hedge-P&L backtest". Validation teams use hedge-error distributions
   and mis-specified-vol P&L to judge a model.
3. **D** -> milestone: "model-risk study". Same instrument, same Europeans, different Bermudan.
4. **A** -> milestone: "negative rates supported".
5. **C** -> milestone: "post-LIBOR model".

E1 (pathwise Greeks) is dropped for now.

Each milestone ends the same way: tests pass, R CMD check is clean, report re-rendered,
README scoreboard updated, one commit.
