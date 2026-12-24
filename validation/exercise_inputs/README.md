# Do Bermudan exercise rules need a neural network, or better inputs?

An exercise rule can improve because the method is better or because it sees more of the curve.
This study separates the two by giving regression and a neural network the same inputs.

## Result

**Correction, December 2026.** The first version of this page said the network beats regression in all nine
cases when both see the full curve. That regression used a penalty we never tuned. With both methods tuned
with the same care, the network no longer wins any case.

Gain in Bermudan value over cubic Longstaff-Schwartz on the swap rate alone, at the central strike
(bp of notional, both methods tuned):

| Correlation decay | Regression, 2 rates | Network, 2 rates | Regression, full curve | Network, full curve |
|---:|---:|---:|---:|---:|
| 0.02 | 0.17 | 0.00 | **0.22** | 0.14 |
| 0.1 (base case) | 1.10 | 0.94 | **1.21** | 1.19 |
| 1.0 (stress) | 5.17 | 4.88 | **8.19** | 8.12 |

"2 rates" means the first and last remaining quarterly forward. Every rule also sees the swap rate.

* **Full curve.** Regression is ahead in seven of the nine cases (three decays, three strikes) and level in
  two. The largest gap is 0.19 bp, so in practice the network adds nothing here.
* **Two rates.** Regression beats the network in all nine cases, as in the first version.
* **Inputs matter more than the method.** In the stress case the full curve is worth 1.9 to 3.9 bp more than two
  rates. At decays 0.02 and 0.1 it is worth 0.02 to 0.19 bp to the tuned regression.

![gain by input set](../../docs/figures/15_exercise_inputs.png)

### What was wrong

The full-curve regression fits up to 172 terms on the in-the-money part of 12,000 paths. The first version
used a ridge penalty of 0.5, which is far too weak for that. On separate tuning batches 500 was best.
Network minus regression on the same exam paths, full curve, in bp:

| Decay | Strike | Published settings | Both tuned |
|---:|---:|---:|---:|
| 0.02 | -50 bp | +0.33 ± 0.07 | -0.15 ± 0.05 |
| 0.02 | 0 | +0.69 ± 0.07 | -0.08 ± 0.04 |
| 0.02 | +50 bp | +0.79 ± 0.06 | -0.19 ± 0.05 |
| 0.1 | -50 bp | +0.64 ± 0.08 | -0.13 ± 0.05 |
| 0.1 | 0 | +1.00 ± 0.08 | -0.02 ± 0.05 |
| 0.1 | +50 bp | +1.12 ± 0.07 | -0.07 ± 0.04 |
| 1.0 | -50 bp | +0.06 ± 0.09 | -0.10 ± 0.07 |
| 1.0 | 0 | +0.20 ± 0.08 | -0.07 ± 0.06 |
| 1.0 | +50 bp | +0.55 ± 0.07 | +0.03 ± 0.05 |

The ranges are 95% intervals, widened to hold for all nine cases together.

The chosen network setting was the gentlest one in its grid, so after seeing these results we gave the network
ten more settings and left the regression alone. On 100 batches per case regression is then ahead in four
cases and level in five. The network is ahead in none.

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
* **Tuned retest** ([batches](tuned_batches.csv), [settings](tuned_settings.csv)): 20 tuning batches per case pick one
  setting per method and input set, by mean gain over the nine cases. Regression had six penalties, the network
  three learning rates by two training lengths. The exam is 1,825 fresh batches with the settings frozen. The plan
  was fixed before the run. Paths, path counts and network shape are those of the first version.
* **First version** ([results](matched_inputs.csv)): 4,530 batches over nine cases. Each trains on 12,000 paths and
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
python validation/exercise_inputs/tuned.py report                 # tuned results from the saved batches
python validation/exercise_inputs/tuned.py exam 4                 # rerun one exam batch: reg_full 0.93684
python validation/exercise_inputs/policy.py 1 0 12000 701000000   # one batch of the first version
Rscript validation/exercise_inputs/figures.R                      # both figures
```

The third line should give `cubic` 163.94419, `poly_full_gain` 7.46746 and `deep_full_gain` 7.17115. One batch is
noisy. The tuned table averages about 200 per case. The bounds need PyTorch and an NVIDIA GPU:

```sh
Rscript validation/exercise_inputs/bounds/export.R
python validation/exercise_inputs/bounds/run.py test
python validation/exercise_inputs/bounds/run.py 2027-01-01T04:00:00+02:00   # runs until this time
python validation/exercise_inputs/bounds/report.py
```
