# H4i · Where the finite-size error comes from

[Design and timing](../../research/design/H-parts-residual.md) · [Definitions and control proof](../../docs/theory/residual.md) · [Original experiment](../parts/) · [Next hypothesis](../../research/design/H-scheduled.md)

For each m, an individual outcome is the number of updates before activity first reaches at most half the critical density, starting near the critical center. Capacity is \(K=m^3\). F denotes the mean for the graph in which every class can read all other classes. S uses a single class with the predicted loss of readability imposed at each date. P uses the limiting mean times \(Dm\), in updates. Only F contains stochastic class shares. All three use the corresponding placement rule and evolving cost in the leading approximation. The number of classes in F is listed with the rule.

![Comparison and precision](../../figures/png/residual.png)

Panel A shows S−P and B shows F−S. Points at the same m are separated slightly for readability. C subtracts the [constant-environment coefficient](../../docs/theory/saddle-mean.md) from each slope of S−P against natural log of K over the four largest m. Bars in all three are ±1.96 simulation SE without any adjustment for selection, multiplicity or numerical error. D compares errors before and after using centered draws on the same trajectories. Dotted diagonal gives equal standard error.

|Rule, classes|S−P slope (SE)|Homogeneous coefficient|F−S slope (SE)|F−S levels, m=20,40,80,160,320|
|---|---:|---:|---:|---|
|One, m|10.376 (.047)|10.219|−1.396 (.857)|−17.7, −17.8, −14.5, −16.0, −27.0|
|One, 4m|10.280 (.026)|10.219|.172 (.328)|1.3, −.1, 2.0, −1.1, 2.1|
|Retry, m/5|10.423 (.180)|9.906|−.797 (1.402)|34.8, 37.7, 32.1, 42.5, 28.7|
|Retry, m|10.048 (.061)|9.906|2.624 (1.006)|−4.4, −7.9, −3.6, −2.3, 9.9|
|Retry, 4m|10.178 (.042)|9.906|.529 (.431)|3.7, 4.4, 3.7, 5.1, 7.6|

The scheduled chain alone reproduces the change from negative to positive timing residuals as m grows. All five fitted slopes exceed the comparator, by 2.32–6.45 MCSE. Switching to the previous forward resolution changes each fitted slope by at most .00701. Slopes between adjacent sizes can be on either side of the coefficient. A term bounded in updates may still affect slopes over a fixed capacity ratio. A new test changes the starting density and extends the size range.

The difference F−S can have either sign, including persistent differences in **levels** at low apparent slope. One attempt with m classes shortens the mean by at least 14.5 updates in each estimate (4.71–13.11 SE below zero). Retries with m/5 classes lengthen it by at least 28.6 (3.30–12.41 SE above zero). Only the slope for retry with m classes lies more than two SE from zero (2.61). Four of the five are too imprecise to exclude effects of order one update per log K. These numbers do not isolate the effects of fluctuations, correlations, the deterministic loss profile or its coefficient. There is no claim of bounded F−S as capacity tends to infinity.

## Audit and reuse

All stored integer statistics in the 12,800 selected H4g paths agree upon replay. These data had already been inspected. S uses 102,400 fresh paths. Standardized control means range from −2.065 to 1.426 across both sets. Estimated raw over adjusted variance ratios range from 10.65 to 1,002 in F and 24.94 to 10,980 in S. These diagnostics allow independent investigation of implementation or centering errors.

* [means.csv](means.csv) reports refinements. Here m is the angular grid size, distinct from the capacity parameter. Clock indexes point to the H4g inputs. [precision.csv](precision.csv) gives raw, control and adjusted means, standard errors, variance gains and elapsed time from low to extinction. All times in this file are in updates.
* [controls.npz](controls.npz) holds the control for each path keyed by replay or scheduled, condition id and control. For S it also contains paired low and extinction dates (hits) and first-step observations (first). F observations come from [paths.npz](../parts/paths.npz) in identical order. [gaps.csv](gaps.csv) and [slopes.csv](slopes.csv) give all differences and the four-size and adjacent regressions. An SE for the sum must account for the shared S. See [scoring](../../experiments/parts_offsets.py).
* The replay stage took about 82 minutes on the original four-worker setup. Use `--resume` only with the same code and configuration and intact intermediate batches. Rescore directly with the third command to use archived data.

```sh
export OPENBLAS_NUM_THREADS=1
python -m experiments.parts_refine
python -m experiments.parts_replay --workers 4
python -m experiments.parts_offsets
python -m figures.residual
python -m unittest tests.test_parts_residual
```
