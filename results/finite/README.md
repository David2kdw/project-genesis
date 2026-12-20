# B3a · Finite survival versus long-run growth

[Design and follow-up](../../research/design/B-finite.md) · [rules](../../docs/theory/finite.md) · [configuration](../../configs/finite.json) · [all policies](policies.csv) · [endpoint comparisons](survival.csv)

```sh
OPENBLAS_NUM_THREADS=1 python -m experiments.finite
OPENBLAS_NUM_THREADS=1 python -m experiments.cohort_check
```

No seeds after the start, one mark, initially empty. A world survives to T if at least one carrier is present after T replacements. The reported persistence winner is the best **tested** reliance among 41 grid points and the two infinite-cohort benchmarks. The near-minimum and near-maximum columns bound the tested values within 10⁻⁸ of that finite survival maximum. In saturated cases the point estimate of an optimum is uninformative.

## When the ranking changes

Among the 180 output-weighted designs, switching from private-only responses to the growth optimizer gained more than 0.01 survival probability in 47, lost more than 0.01 in 49 and changed less in 84. The corresponding counts for the invasion-resistant policy were 39, 55 and 86. For 77 of the 180 designs the best tested policy beat the growth optimizer by more than 0.01. These counts are properties of the chosen factorial design. There are repeated and nested comparisons, no random sample of parameter values.

Selected contrasts at the reference yields H = 2.1, L = 0.16, u = 0.64, e = 0.01. The first two rows vary only capacity and proportional starting size. The last row was selected after viewing the grid for the largest drop from the first to the second survival column.

| q | K | Initial | T | Private only | Growth optimum | Invasion resistant | Best tested | Reliance there |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.12 | 16 | 8 | 100 | 0.0918 | 0.1046 | 0.0745 | 0.2396 | 0.325 |
| 0.12 | 32 | 16 | 100 | 0.7098 | 0.4473 | 0.3465 | 0.8485 | 0.225 |
| 0.12 | 32 | 1 | 100 | 0.2340 | 0.1776 | 0.1386 | 0.3134 | 0.275 |
| 0.01 | 128 | 64 | 1,000 | 0.999980 | 0.025546 | 0.000079 | 0.999999 | 0.125 |

Substantial losses do not require endogenous writing. Among 72 external designs there were 13 losses and 37 gains above the same threshold for the growth optimizer compared with private-only. Growth and invasion benchmarks agree with each other under this control. With uniform writing the infinite-cohort benchmarks both gave zero reliance in the included designs, yet in 16 of 72 the best tested finite policy beat that by more than 0.01. For example, a single founder in K = 4, q = 0.01, T = 10 gave 0.4037 survival at reliance one versus 0.1231 private-only. Starting from a single action, a successful founder's sign is highly informative conditional on recruitment. The survivor distribution is tilted by past successes. A fixed stationary infinite-population record need not reflect that information.

An inverse ordering by capacity is possible because the private policy already has a multiplier above one with no common bad sign. With substantial reliance, an occasional sequence of wrong signs can shrink a population that normally grows fast. The [scaling analysis](../../docs/theory/scaling.md) examines the distinction as capacity increases. The exact step checks against conditional death, occupied fraction and normalization were within 1.57 × 10⁻¹⁴. Finite powers near one can lose precision. No claim about strict ordering uses a rounding-scale margin.

## Separate path simulation

[Survival validation](simulation.csv). Eight independent path ensembles of 32,768 worlds each produced ten readouts. Two slow-switch ensembles had measurements at both 100 and 1,000, so those endpoint comparisons are paired. The interval columns are central 95% exact binomial intervals. The smallest unadjusted two-sided binomial p was 0.0815. In the highlighted slow-switch case the growth optimizer gave 828 survivors (0.02527) versus a prediction of 0.02555. Zero were counted in the invasion-resistant arm against 2.59 expected. Even under the exact model the probability of zero in that arm is about 7.5%. Also, no full-copying worlds survived in the q=0.12, K=32 reference sample, though the integrated probability is 0.00002393. Zero measured successes cannot establish impossibility.

[Large K check](large.csv). At K = 200,000, all 2,048 worlds per design survived 750 steps. Comparison uses the final 600 steps and the log of **conditional expected pre-competition** yield per carrier. For majority reading with no ties this statistic and sign accuracy are affine transformations of one another. The largest difference from the infinite-cohort prediction was 2.001 world-level Monte Carlo standard errors rounded up, for external records. This is a check at one large capacity, not an empirical proof of convergence.

## Remaining dependence on definitions

Selection against a rare policy, growth without crowding, mean first-loss time, survival at a finite endpoint and establishment from one founder are different estimands. Aggregating the finite trials into a single score would discard the differences under investigation. A claim about persistent **civilization** would additionally require a justified mapping from surviving carriers to a capability process, which these fixed-policy tests do not supply.
