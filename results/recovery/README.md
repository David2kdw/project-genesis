# G3 · A small late population has a large effect on unanimity

[Question](../../research/design/G-recovery.md) · [Derivation](../../docs/theory/recovery.md) · [Frozen design](../../research/design/G-recovery-check.md) · [Numerical forecasts of passage](passage.csv) and [of fixed-date outcomes](date.csv) · [Main scores](scores.csv) · [Contrasts](contrasts.csv) · [Equal-cell errors](summary.csv)

A loss temporarily removes a component. An acquisition can make a pair complete again. Count each acquisition from a state without the full pair as a new origin, even if it recovers the previous setting. At the first census with at least the ceiling of \(K^{3/8}\) complete pairs, either continue to allow acquisition (open) or stop **all** subsequent acquisition (stop), leaving copying and loss in place. A late origin is one first completed after this census. Some late acquisitions at finite capacity can still come from the original unequipped controllers. This policy is experimentally imposed. No actor decides to suppress innovation.

![Different measurements of the impact of late acquisition](../../figures/png/recovery.png)

A and B use K = 2²⁶ sites, H = √K and 1% loss per circuit per copy. Lines summarize analytical brackets as the threshold changes. Symbols are simulated means conditional on passage and bars ±1.96 SE. Each arm reuses the same launches across the three thresholds. C shows the fraction of late carriers averaged **within hits**, with a logarithmic y-axis. The largest target at H = 8,192 is 98,304 complete controllers.

## Primary test

At 4H in the largest main case, 10,108 of 12,288 open launches and 10,027 of 12,288 stop launches hit the target. All outstanding hits in the entire 307,200-launch panel were resolved by the caps. Each row except the first below averages among hits in the respective arm. Differences are open minus stop. Independent replicate histories give the SE, with no simultaneous-error guarantee.

| Statistic | Open | Stop | Difference ± SE | Predicted difference |
|---|---:|---:|---:|---:|
| Reach 4H | .82259 | .81600 | +.00659 ± .00491 | 0 |
| One common setting | .49495 | .59759 | −.10263 ± .00698 | [−.10570, −.10405] |
| One uninterrupted origin | .07885 | .37349 | −.29464 ± .00552 | [−.29958, −.29743] |
| No mismatched pair anywhere | .82954 | 1 | −.17046 ± .00374 | [−.17703, −.17427] |
| One common setting among early origins alone | .59715 | .59759 | −.00044 ± .00691 | 0 |
| Two complete carriers sampled with replacement have different origins | .26962 | .26667 | +.00295 ± .00356 | 0 |
| Living late origins | 1.55016 | 0 | +1.55016 ± .01242 | [1.54681, 1.57386] |
| Share belonging to late origins | .000563 | 0 | +.000563 ± .000016 | 0 in the limit |

The mean share of internally mismatched carriers is 0.00000602 in the open arm. Yet 17% of its successful histories have **at least one** such carrier. The share averaged across late origins' carriers is not identical to the probability that a late origin exists. Under open acquisition the median number of late carriers is 4, the mean 18.62, the 99th percentile 252.93 and the maximum 1,149. Of the 1.550 late origins on average, .438 are younger than 4 rounds, 1.107 younger than 32 and 1.340 younger than 64. The youngest estimate is 2.15 SE below the bracket. The late share at powers 14, 20 and 26 fell from 3.956% to .394% to .056%. The open minus stop effect on the fraction of agreeing labels among the early families was small. Strict measurements give every currently living branch the power to disprove unanimity even if its weight is arbitrarily small.

The theory bounds subsequential limits because the target can be overshot. These intervals describe deterministic uncertainty from the lattice phase. They do not include Monte Carlo uncertainty or error at finite K. At the largest size the mean absolute distance outside the common-setting brackets at 4H was .00720 over the six fixed-loss open settings including the zero-loss case. Dropping the late term gave .08988. The corresponding distances for one origin were .00461 and .28015. Some fractions tending to zero can be many SE from zero. The finite observation of a nonzero late share, for example, is expected even where the limiting share is zero.

## A different clock for observations at a fixed round

For each of three loss rates of the form \(1-\exp[-\beta_L/(2\log_\rho H)]\), I observed cumulative reads at round \(\lfloor\log_\rho H\rfloor\) of the zero-loss system. At K = 2²⁶ this is round 240. Each row used 8,192 new histories, retaining zero activity and accumulated counts on extinguished histories.

| \(\beta_L\) | Reads ± SE | Ignore loss | Limiting attenuation | Finite attenuation | Thin all branches |
|---:|---:|---:|---:|---:|---:|
| .10 | 36.527 ± .742 | 42.311 | 34.641 | 34.662 | 35.497 |
| .30 | 24.614 ± .512 | 42.311 | 23.221 | 23.261 | 24.996 |
| .60 | 14.465 ± .307 | 42.311 | 12.744 | 12.788 | 14.791 |

The vanishing probability of losing a circuit each step need not make its cumulative effect vanish. Averaged across all three capacities and the three delay rows, absolute errors in mean contact count are 17.56, 1.61, 1.58 and .96, in table order. But mean absolute errors for the scaled number of complete carriers are 1.775, .086, .084 and .122. The fuller substitution is not uniformly superior. The [formulas](../../docs/theory/recovery.md) derive asymptotic limits and motivate finite corrections. They do not prove the order of the remaining error.

The original loss rule .35/H also received new observations. At the largest size \(W^2-N\) at the fixed date was 187.70 ± 17.53 vs 190.43 ignoring loss, 175.44 with the finite attenuation alone, and 177.79 with full thinning. All three are plausible with this sample. The previous independent 65,536-history [replication](../assembly/replication.csv) gave 167.74 ± 3.86. Its measured origin-share component was 178.10 ± 3.17 against 177.79 from the new calculation. The signed-setting component in that sample was −10.57 ± 2.84 relative to the measured shares. This is a retrospective comparison after choosing the correction. A low share contribution is largely explained, while a residual in the signed labels remains. The new sample lacks the precision to settle that residual.

## Reproduction

    export OPENBLAS_NUM_THREADS=1
    python -m unittest tests.test_recovery tests.test_recovery_counts tests.test_recovery_scores
    python -m experiments.recovery
    python -m experiments.recovery_sample --workers 4
    python -m experiments.recovery_score
    python -m figures.recovery

[Configuration](../../configs/recovery.json), [solver](../../genesis/recovery.py), [settings and date rules](../../experiments/recovery.py), [samples and column checks](../../experiments/recovery_sample.py), [analysis](../../experiments/recovery_score.py). Forecasts were saved at Git 9ab2443, finite data at b50c610. The first scoring smoke test failed because a numerical string was looked up as a column name. That code was corrected after viewing the first early threshold and checked with synthetic missed-hit and blank-target tests. Neither forecasts nor simulated values changed.

Compressed [per-history data](histories/) store counts and two large power sums separately, axes field, observation, launch. Fields and observations are embedded. Use the load function to reconstruct variables as arrays indexed by launch then observation. The early offset code gives the setting plus one only when there is at least one earlier living origin and all earlier carriers agree. Zero denotes an empty or non-unanimous earlier group. The column later_age4 counts living origins with age strictly less than 4, not all births in that window. The score file's outside field is the signed difference to the nearest end of the forecast interval, or zero within it.
