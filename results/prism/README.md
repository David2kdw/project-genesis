# H4d · Can the deterministic separation predict how often an imbalance wins?

[Theory](../../docs/theory/prism.md) · [Trial plan](../../research/design/H-prism-test.md) · [Configuration](../../configs/prism.json) · [Numerics](../../docs/theory/prism-arithmetic.md) · [中文记录](../../research/journal/37-prism.md)

Six labels on the triangular prism start with equal numbers on both dates. Within one triangle the fraction reading useful marks grows when the triangle gains share. At zero imposed bias, fluctuations may start the imbalance before activity declines too far. The prediction uses a random **equivalent** starting bias, propagated on the deterministic two-triangle slice. The draws retain all six labels and their fresh randomness at each update.

For each of two settings, six capacities and three desired probabilities, we computed the source repeat probability by inverting the deterministic classification of the equivalent bias. A fourth condition per cell uses the leading border of [H4c](../moving/). Prediction and comparison rules were set without fitting the stochastic outcomes. Trial source probabilities were rounded to 13 decimal places. Opposite deterministic fates at nearby initial biases were established at each rounded source input (terminating decimal). Actual random draws use binary floating probabilities. The original [predictions](predictions.csv) and [bounds](brackets.csv) are from c9f8229. The [formula ranges](formula.csv) added after scoring propagate the deterministic brackets to normal probabilities with integer interval arithmetic. All targeted values are inside those ranges, whose widths are below \(8.6\times10^{-8}\).

![Target errors, influence of observation dates and behavior on the leading border](../../figures/png/prism.png)

## Observed errors

1,024 starts in each of 48 cells. The primary event was **any occupation at \(4t\)**. Here \(t=\lceil(1/(2J)+1/|\log a|)\log K\rceil\) depends on capacity and setting. The last dates range from 1,888 to 8,832. Positive durations are right censored. The table is for the six targeted conditions per capacity. Reported errors use percentage points. Signed error is observed minus predicted. The column headed “outside” counts formula predictions outside pointwise 95% Wilson intervals. The final column gives the root mean square of Monte Carlo standard errors for scale.

|K|Signed mean|Mean absolute|Outside / 6|Finite variance MAE|Step rule MAE|MCSE scale|
|---:|---:|---:|---:|---:|---:|---:|
|8,000|−6.20|8.71|6|9.41|27.13|1.34|
|64,000|−.94|4.30|4|4.52|26.27|1.29|
|512,000|+.75|1.63|2|1.47|24.97|1.22|
|4,096,000|−.08|1.04|1|1.25|23.49|1.20|
|32,768,000|+.83|1.09|1|1.04|23.58|1.20|
|125,000,000|−.20|1.34|0|1.21|23.70|1.20|

* At K = 8,000 and setting .13, targeting .90 gave 719/1,024 or .702 [.673, .729]. The same setting targeting .10 gave .128 [.109, .150]. The finite variance recalculation uses the evolving reference instead of its limiting variance. It does not consistently improve accuracy. The coarse step classifier takes the sign of the difference from the leading border alone. It discards the transition width by construction.
* On the border at K = 125,000,000, the normal predictions were .87002 and .78645 at .13 and .15. Observations were 897/1,024 and 819/1,024, intervals [.854, .895] and [.774, .823]. The analytic asymptotic ordering on the **unrounded** border is opposite. At K = 8,000 the same forecasts were .857 and .762 against .679 and .665. Four of twelve border forecasts were outside pointwise intervals.
* At t, 29,672 were live. Of these, 1,919 had been at or below .35 of tangency and 1,920 would be gone at \(2t\). At \(2t\) and \(4t\) the same 27,752 were live. Every one of these had entered the deterministic comparison region and none had gone low. No post-entry deaths were observed. This cannot determine a mean or a probability of permanent survival. The [H4b](../critical_graphs/) entry rule, horizon and low threshold differ. The horizon effect motivated a [separate analysis](../../research/design/H-terminal.md).

## Archive

[Events](events.csv), [censuses](census.csv) and [grouped errors](summary.csv) report all conditions. See [the H4b data dictionary](../critical_graphs/) for common columns, denominators and the [array archive](paths.npz) layout. Replace graph and K prefixes by the prediction id. Here the three amplitude cuts are .1, .25 and .5. The fifth event is named half in the event table and uses the inherited moving slot in the arrays. Entry requires two consecutive densities at least \(\theta\) and both exposure and potential at least \((B_*/b+2/3)/2\) on the same date. The censuses give cumulative entry by date, live outside that cumulative set, and subsequent observed deaths among those currently live. The archive at d68afc0 supports reanalysis of the exact dates of loss.

~~~sh
export OPENBLAS_NUM_THREADS=1
python -m experiments.prism_plan --workers 3
# The probability enclosure script also reads the committed H4c comparisons.
python -m experiments.prism_bounds
python -m unittest tests.test_prism tests.test_prism_bounds
python -m experiments.prism_sample --workers 4
python -m experiments.prism_score
python -m figures.prism
~~~

The study tests a single growing contrast, symmetry within triangles, a shrinking adverse gap, exact inheritance and a prescribed nearly critical preparation. The proof allows a fixed observation coefficient strictly larger than that of t in the bounded transition range. It gives no calibrated error rate at these finite horizons. A fixed-precision source representation cannot define arbitrarily tiny gaps for an infinite sequence.
