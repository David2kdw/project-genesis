# H4e · Two kinds of discrepancy at a random deadline

[Follow-up design](../../research/design/H-discount.md) · [Independent sample settings](../../configs/discount.json) · [Effective-time formula](../../docs/theory/discount.md) · [Numerical controls](../../docs/theory/passage-numerics.md) · [中文记录](../../research/journal/38-discount.md)

The duration T is either time to half the critical density or time to zero in the [single-label experiment](../saddle/). A deadline independent of T is exponential with rate \(q=s/(DK^{1/3})\), \(s=.1,.5\). We estimate \(p=E[e^{-qT}]\), the probability of finishing before the deadline. Effective duration is \(-\log(p)/q\). When the time scale is large, an apparently small discrepancy in the probability can mean many updates. A survey that samples **while a process is active** poses a different question, studied in [H4f](../inspection/).

## Selection and independence

Eight mean-control flags and one transform discrepancy were selected after seeing 126 earlier cells. The new experiment covers all 42 critical scenarios plus the other four flagged conditions. It uses 1,024 independent histories per cell, 47,104 histories and 310,292,135 updates through extinction. The two rates, the two outcomes, and the different control statistics on each path are dependent.

* All eight selected mean controls are now within 1.63 estimated standard errors (SE) of zero. The old maximum absolute discrepancy of 3.074 became −.344 on new draws. Among all 46 new mean checks, two exceed 1.96 in absolute value. The largest difference of old and new adjusted low-time means has magnitude 2.69 combined SE (partial retry at K = 512,000, offset +.5, high start).
* The discount controls have 20 of 184 absolute discrepancies above 1.96, with maximum 2.75. The two endpoints have identical standardized control discrepancies by construction. This leaves 4 of 46 at s = .1 and 6 of 46 at s = .5, with shared underlying noise. Raw-to-adjusted transform variance ratios range from 4.33 to 13,592. None of these comparisons certifies the random sampler.
* At K = 5, three independently enumerated transition laws give 12 probabilities for these outcomes and rates. Against 65,536 paths per law the largest absolute adjusted discrepancy is 2.55 SE and two exceed 1.96. At this size all control means lie within 1.93 SE of zero. The tests also check that enabling the extra controls leaves events and original controls unchanged.

![Initial flags, replay, effective-time residual and slope sensitivity](../../figures/png/discount.png)

## A selected transform

Full retry, high initial density, zero scaled gap, K = 125,000,000, low threshold, s = .5. The limiting prediction is .09739651. The original raw estimate was .09110593 ± .00186273, 3.38 SE below it. A new raw estimate .10078288 ± .00277897 was 1.22 SE above. With a predictable control the new estimate is .09770488 ± .00004266, **7.23 SE above the limit**. The variance ratio is about 4,244. This corresponds to 11,878.45 ± 2.23 updates in effective duration against 11,894.60 in the limit calculation, a residual of −16.14. Here the predicted log coefficient is zero. A bounded residual is permitted.

In a [post hoc replay](../../research/design/H-discount-replay.md) we regenerated the 33,755,696 updates of the 2,048 old paths with the new statistics enabled. Each original event record, first-update count vector and original control matched exactly. This checks archived summaries rather than a complete saved sequence of states. [The same draws](replay.csv) gave an adjusted estimate .09776328 ± .00003067, a time residual of −19.20 ± 1.60 updates. In that selected cell, the deadline control mean was −.00665736, or −3.56 SE. Subtracting it more than removes the original −.00629058 departure from the limit. Old and new adjusted estimates differ by about 1.11 combined SE, both above the limit. The replay was selected by the original raw value and is not another independent replication.

## Logarithmic duration shift

Extract effective time by taking the log of a **mean adjusted transform**, never by averaging logs of individual adjusted values. For each of the 24 critical rule, start, outcome and rate combinations, regress effective duration minus its leading prediction on log K with equal cell weights. The mean-duration calculation predicts the slope without a fitted coefficient. At the four largest capacities all 24 discrepancies are within 1.72 estimated SE, the largest for partial retry from center to low at s = .5 (5.124 ± .403 against 4.431). With just the two largest they are within 1.20 SE, but uncertainty is large. With **all seven** capacities the maximum is 5.71 SE (one visit, center, low, .5), showing why an asymptotic shift alone does not give a finite-size fit. At the largest K that scenario has a +94.96 ± 3.06 time residual, against +190.52 for the log term alone. The \(O(1)\) remainder may be substantial.

Effective-time errors are delta-method SE. Across 184 estimates the largest ratio of the leave-one-out bias magnitude to SE is .00710 or less, and the largest relative discrepancy in the two SE calculations is below .000316. Plot bars are ±1.96 SE, shaded areas in A and D are ±1.96 standard errors on the vertical scale. All are marginal diagnostics.

## Reproduce

The original [saddle archive](../saddle/) supplies predictions, flags and the replay reference. The tiny check is independent of both main batches.

~~~sh
export OPENBLAS_NUM_THREADS=1
python -m unittest tests.test_discount
python -m experiments.discount --tiny
python -m experiments.discount --workers 2
python -m experiments.discount_score
python -m experiments.discount_replay
python -m figures.discount
~~~

* [paths.npz](paths.npz) uses the earlier cell naming and event layout with three control columns (time, transforms .1 and .5). [replay.npz](replay.npz) contains only the additional two columns for that old cell. Use NumPy with pickle disabled.
* [controls](controls.csv) compares the old and new mean controls. [clocks](clocks.csv) contains raw, control and adjusted values, logarithmic fits to individual expectations and uncertainty diagnostics. In both, selected refers to flags defined **before** this independent batch and **after** the original batch.
* [slopes](slopes.csv) gives a separate comparison for each size window, with the four largest marked as primary. [tiny](tiny.csv) reports the small-chain check. Draws and initial scores were archived at c034c83.
