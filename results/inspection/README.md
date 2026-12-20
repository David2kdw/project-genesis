# H4f · Rare at birth, common in a snapshot

[Design](../../research/design/H-inspection-test.md) · [Proof and observer assumptions](../../docs/theory/inspection.md) · [Prism mechanism](../../docs/theory/prism.md) · [Cohort arithmetic](../../genesis/inventory.py)

![Following histories and inspecting a snapshot](../../figures/png/inspection.png)

One of three planned cells, the 0.3% target at K = 125 million. **A** At age 3,916 updates, 59 of 16,384 newly initiated histories are still active. All 59 are still active at the end of observation, 4,009,984 updates. Their *remaining* lifetimes are unknown. **B** Conditional on being detected, what fraction has reached at least this age? Independent starts have a constant Poisson rate over a window ending at the present. A uniform detection under full visibility has estimated probability 94.39% of reaching this age at the widest window. If recording efficiency falls as \(\exp(-j/979)\) at age j, this drops to 0.0114%. A visible trace that lasts an additional 62,656 dates after activity ends gives a high old-age share with 80.33% of all detections **post-activity**. **C** For the same widest window and 100 expected initiations the respective chances of seeing anything are 31.69%, 1.41% and 85.60%. These are model-based plug-in estimates, with no assertion about the actual number of extraterrestrial initiations.

## Three cohorts, no extrapolated dates

| Capacity | Nominal target | Age j | New histories still active at j | Full window H | Age ≥ j in active detections, ± one SE | Conservative lower limit |
|---:|---:|---:|---:|---:|---:|---:|
| 4,096,000 | 1% | 3,196 | 106 / 8,192 (1.294%) | 818,176 | 93.76 ± 0.54% | 73.64% |
| 125,000,000 | 1% | 3,916 | 105 / 8,192 (1.282%) | 1,002,496 | 93.47 ± 0.57% | 73.44% |
| 125,000,000 | 0.3% | 3,916 | 59 / 16,384 (0.360%) | 4,009,984 | 94.39 ± 0.68% | 74.57% |

Each cell has its own signal parameter selected before sampling. In every cell the actual numbers still active at \(2t,4t\) and all later censuses through H were the same, with \(t=j/4\). Extinction is absorbing. Histories continuing at H are **right censored**. No empirical unrestricted mean is calculated. All sums over ages end at \(H-1\). Results cost 454,709,831 updates. The integer update in these experiments has no external time calibration.

A subtlety about those targets matters. In both 1% groups the observed incidence exceeds the prediction and the pointwise 95% Wilson interval misses it. The 0.3% prediction lies inside its interval. The [finite-variance alternative](../prism/) gives 1.275%, 1.159% and 0.366%, closer in this set. Exponentiating the leading logarithmic rate alone gives 3.625%, 3.625% and 1.223%. These discrepancies are retained. The rare-event theorem takes a cost tending to infinity. The design targets **fixed** probabilities at finite K, not its limiting regime. The finite inventory results use the actual event histories only.

## How the sampling calculation works

The [shared archive](paths.npz) contains the field names and one set of arrays per ID in [the predictions](predictions.csv), with the [prism conventions](../prism/). Each positive first-empty date T contributes \(\ell=\min(T,H)\) active dates to the window, including age zero and excluding age T. A censored history contributes H. The old-age weight is \(a=\max(0,\ell-j)\). At a random observation within this constant-arrival model, the estimated fraction is \(\hat r=\sum a/\sum\ell\), a ratio over histories. The delta-method simulation error is the sample SE of \(a-\hat r\ell\) divided by the mean of \(\ell\). The same calculation extends to geometric sums with fading or to \(\min(T+64t,H)\) with traces. The probability of at least one detection, for expected number of starts M, is \(1-\exp(-M E[\ell]/H)\), with the appropriate weight. Using a different arrival intensity changes the chance of obtaining a sample. Conditional age composition does not change in this independent Poisson model.

For a conservative bound independent of the within-history duration distribution, let p be the fraction surviving **past H** in the parent process. Each such history supplies \(H-j\) old dates and no history supplies more than j young dates. Thus \(r\ge (H-j)p/[j+(H-j)p]\). The table substitutes the exact one-sided 95% Clopper–Pearson lower limit for p, using independent histories, to give a pointwise lower confidence limit for r. It still exceeds one half in all cells. No approximation to the late survival tail enters. This does not account for uncertainty about the observer, the rule, a population of differing environments, or dependence of arrivals.

The smallest recorded window containing at least 50% old active detections is 57,424, 73,672 and 241,891 updates respectively, found by integer bisection on the empirical ratios. This can be between the scheduled censuses because the end date of each history is recorded or known to exceed H. With fading there is no such window within the run. For traces it is \(8t\) exactly, since every start is recorded for at least \(64t\).

## Reproduce

```bash
export OPENBLAS_NUM_THREADS=1
python -m experiments.inspection_plan
python -m experiments.inspection_sample --workers 4
python -m experiments.inspection_score
python -m figures.inspection
```

The first two commands are unnecessary for reanalysis. Use [the configuration](../../configs/inspection.json) and the forecasts frozen at cbd902b. The sampler can resume expensive batches saved locally by the same version if given `--resume`. The [brackets](brackets.csv) enclose the numerical inputs to the normal approximation. The [summary](summary.csv), [all incidences and losses](incidence.csv), [observers at each horizon](census.csv) and [events](events.csv) are reproducible from the archive. Raw dates use -1 only for censored outcomes. A printed probability of 1 in a Poisson column can be a rounded number.
