# Do Bermudan exercise rules need a neural network, or better inputs?

An exercise rule can improve because the method is better or because it sees more of the curve.
This study separates the two by giving regression and a neural network the same inputs.

## Result

Gain in Bermudan value over cubic Longstaff-Schwartz on the swap rate alone, at the central strike
(bp of notional, standard errors 0.01 to 0.03):

| Correlation decay | Regression, 2 rates | Network, 2 rates | Regression, full curve | Network, full curve |
|---:|---:|---:|---:|---:|
| 0.02 | **0.20** | 0.02 | -0.65 | 0.04 |
| 0.1 (base case) | **1.07** | 0.88 | 0.04 | 0.99 |
| 1.0 (stress) | 5.13 | 4.81 | 7.62 | **7.90** |

"2 rates" means the first and last remaining quarterly forward. Every rule also sees the swap rate.

* With the two rates, regression beats the network in all nine cases (three decays, three strikes).
* With the full curve, the network beats regression in all nine. At decay 1.0 the regression still gets
  89% to 99% of the network's gain. At decay 0.02 it is worse than the simple cubic.
* The full-curve regression fits up to 172 terms on the in-the-money part of 12,000 paths, so overfitting is a
  likely reason for its weak results at low decay. We did not test this directly.
* With the swap rate alone, the network gains nothing at decays 0.02 and 0.1 and at most 0.20 bp at 1.0.

![gain by input set](../../docs/figures/15_exercise_inputs.png)

Which input set works best was read off the test results, so choosing it in advance would need its own check.

## What it means for model risk

Seven correlation settings match the four co-terminal Europeans within 2 bp ([grid](../grid.csv)). With the
standard cubic rule, the prices at decays 0.02 and 1.0 are 15.9 bp apart. With the full-curve network they are
24.1 bp apart. The simple rule hid about a third of the spread, because it leaves the most value behind
exactly where correlation is lowest.

| Decay | Cubic, fresh paths | Network, fresh paths | Network upper bound | Cubic gap to its bound |
|---:|---:|---:|---:|---:|
| 0.02 | 148.63 | 148.76 | 149.01 | 0.37 |
| 0.1 | 150.16 | 151.02 | 151.62 | 1.47 |
| 1.0 | 164.50 | 172.83 | 173.48 | 9.15 |

Standard errors are 0.13 to 0.15 bp on the prices and at most 0.02 bp on the gaps, for the fitted rules.

![same Europeans, different Bermudans](../../docs/figures/16_same_europeans.png)

Decay 1.0 is a stress case: rates one year apart correlate 0.37. Correlation estimated from ECB data
moves the price by only 3.7 bp under the standard rule.

## Method

* 5y annual payer Bermudan, four exercise dates, synthetic curve and vols from `study_fixture()`.
  Vols are refitted to the same Europeans at every correlation setting.
* **Matched inputs** ([results](matched_inputs.csv)): 4,530 batches over nine cases. Each trains on 12,000 paths and
  scores on 24,000 separate paths shared by all rules. The cubic must match the R package to 1e-6 bp.
  Regression is polynomial with a small ridge penalty. The network has two tanh layers (32 and 16 units) and
  maximises the exercise payoff directly, as in Becker, Cheridito and Jentzen (2019).
* **Bounds** ([results](bounds.csv)): one cubic and one network (two layers of 128) per setting, 5.9 million outer
  paths in total and 1,024 inner paths, Andersen-Broadie (2004) upper bound.
* Standard errors come from the variation between batches. They exclude model error and, for the bounds, the
  effect of training a different network.

## Reproduce

From the repository root, with R 4.2+, Python 3.12, numpy and scipy:

```sh
python validation/exercise_inputs/policy.py 1 0 12000 701000000   # one saved batch: cubic 163.94419
Rscript validation/exercise_inputs/figures.R                      # both figures
```

The first line should give `poly_full_gain` 7.46746 and `deep_full_gain` 7.17115. One batch is noisy. The table
averages about 500 per case. The bounds need PyTorch and an NVIDIA GPU:

```sh
Rscript validation/exercise_inputs/bounds/export.R
python validation/exercise_inputs/bounds/run.py test
python validation/exercise_inputs/bounds/run.py 2027-01-01T04:00:00+02:00   # runs until this time
python validation/exercise_inputs/bounds/report.py
```
