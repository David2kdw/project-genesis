# H4g · The number of access classes changes the clock

[Motivation](../../research/design/H-contrast-drift.md) · [Proof](../../docs/theory/growing-parts.md) · [Test plan](../../research/design/H-parts-test.md) · [Numerics and checks](../../docs/theory/parts-numerics.md) · [Settings](../../configs/parts.json)

Each of h parts can read all marks **except** those of its own part. For each h the source is adjusted to put balanced activity at its deterministic tangency. There is one short-lived mark per active site, no inflow and no innovation. K is capacity, \(m=K^{1/3}\), and one normalized time unit is \(Dm\) updates. The experiment starts at the center, rounded as specified. Low time is the first date at or below half the tangency density. Extinction is first zero. Survival in the main comparisons concerns **not yet reaching low**. No path is censored.

![Observed and predicted clocks and departure](../../figures/png/parts.png)

A–B show means with pointwise ±1.96 simulation standard errors, and dashed lines for the limiting forecasts. Dashed gray at 4.18 also gives the prediction ignoring changes in relative abundance for all h. C shows squared distance of shares from equal proportions, scaled by \(m^2\), among histories still eligible, with the time-dependent forecast. The denominator falls from 512 initially to 430 and 324 for m and 4m parts. D shows each main absolute error and the average horizontal bar per forecast. The logarithmic axis there measures errors, not time.

## Comparing the eight prespecified conditions

Predictions frozen in Git 2239e9a. With h=m and 4m choose the corresponding ratios \(\gamma=1,4\). Below S1 and S2 give measured survival to the nearest update at 1 and 2 normalized units. Each pair lists observation / prediction. MCSE refers to the low mean. Each cell uses 512 independent draws. An apparent zero for a probability can also reflect rounding.

|Placement|m|h|Mean low|MCSE|Predicted|S1|S2|Mean extinction|
|---|---:|---:|---:|---:|---:|---:|---:|---:|
|One|160|160|1.347|.017|1.346|.840 / .821|.051 / .067|1.569|
|One|160|640|1.083|.009|1.059|.631 / .604|.000 / .000|1.308|
|One|320|320|1.364|.018|1.346|.840 / .821|.078 / .067|1.492|
|One|320|1280|1.074|.008|1.059|.633 / .603|.000 / .000|1.202|
|Retry|160|160|1.784|.026|1.744|.947 / .932|.320 / .287|2.023|
|Retry|160|640|1.529|.017|1.510|.920 / .918|.111 / .117|1.769|
|Retry|320|320|1.758|.027|1.744|.963 / .932|.293 / .287|1.896|
|Retry|320|1280|1.540|.017|1.510|.938 / .918|.141 / .117|1.677|

Unweighted mean absolute errors from [summary.csv](summary.csv) in that group follow. Estimates for outcomes from one cell are dependent. The proxy method equals the evolving prediction by construction on growing sequences.

|Treatment of imbalance|Low mean|S1|S2|
|---|---:|---:|---:|
|None, fixed-graph limit|2.74484|.13315|.56521|
|Stationary immediately|.55147|.51837|.10260|
|Linear growth forever|.22311|.16649|.09583|
|Evolving with relaxation|.02001|.02013|.01196|
|Root mean square MCSE|.01857|.01526|.01368|

The selected model underpredicts **all eight** means and S1 values. Individual mean misses range from .06 to 2.76 MCSE. The maximum absolute mean miss is .03970. At m=20 the corresponding four mean errors have the opposite sign. I treat the pattern as a reason to [investigate finite-size errors](../../research/design/H-parts-residual.md). The leading law for time to extinction matches that for low time asymptotically but has a much larger main mean absolute error here, .20228. Interpreting the last report as the end of all activity would compound this problem.

At .25 units all 4,096 main paths remain eligible. The mean absolute error of the predicted squared departure is .00861, the maximum .02745, with typical MCSE .00950 on scales 2.46–3.93. The cross product between consecutive departures, which directly modifies the expected benefit of records, is below this prediction in all eight, with average gap −.01363. At time 1 the conditional mean square has mean absolute error .14618 versus typical MCSE .02796. Deviation, density, date of exit and the set of histories used in that mean all change. The share limit along paths stopped near the center does not quantify this selection error. In particular there need not be enough surviving paths at time 2 for a departure estimate.

There is a separate warning at *fixed* h. The average absolute error over 15 low means is .931 for the true fixed-graph limit, .099 for forcing the evolving formula at the finite ratio h/m, .126 for immediate stationarity there and .088 for the fixed-h lag covariance approximation. With one attempt, h=12 and m=20, the mean of 1.541 compares with 1.555 by lag covariance and 4.180 asymptotically. Even at m=320 this series still gives 3.644 (SE .123). A steady correction can work for fixed h and fail badly as h grows. These are results for the specified balancing, graph, tuning and placement rules. Nothing in this experiment compares populations at a common external signal for different h.

## Rerunning and rescoring

Run from the project root. The sample stage took about 79 minutes with four workers on the original machine. It used 75,305,381 updates and 12,611,734,882 part-updates. Incomplete batches can be resumed using the same source and environment with the additional flag `--resume`.

```sh
export OPENBLAS_NUM_THREADS=1
python -m experiments.parts_audit
python -m experiments.parts_plan --workers 2
python -m experiments.parts_compare
python -m experiments.parts_repeat
python -m experiments.parts_sample --workers 4
python -m experiments.parts_score
python -m figures.parts
python -m unittest tests.test_parts
```

* [tiny](tiny.csv) checks independent enumeration and one-step frequencies. [inputs](inputs.csv) contains tuning, sizes, dates in steps per unit and constants. [forecast](forecast.csv) and [checkpoints](checkpoints.csv) use [58 clock laws](numerics.csv) at multiple resolutions. [oscillator](oscillator.csv) and the [selected repeat](repeat.csv) give independent numerical checks with paired samples in the corresponding NPZ files.
* [paths.npz](paths.npz) contains integer observations by input id. Decode with [the sampler](../../experiments/parts_kernel.py) and [score code](../../experiments/parts_score.py). Suffixes are dates, hits (low and extinction), stats (by scheduled date, now and old totals, active part count, current square sum, cross product, old square sum and largest part), and first (usable encounters, viable tickets, initial seats, retries and new seats). Counts after disappearance of both layers are zero. No complete record of intermediate assignments is required to rescore.
* [times](times.csv) includes step and scaled means, quantiles, variance and Laplace transforms. [census](census.csv) includes unconditional survival, alive count, current level and eligible composition summaries. [scores](scores.csv) is observed minus predicted. Missing scores denote unmeasurable comparisons, including standardized residuals with zero estimated uncertainty. Summary fields use available measurements only with explicit denominators. Signed and absolute differences have no correction for sampling noise.
