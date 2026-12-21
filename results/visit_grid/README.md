# I4b–h, I4n–o · Depth, recurrence and the cost of silent fields

[Original trials](../../research/design/I-visit-trials.md) · [Exact risk](../../docs/theory/visit-risk.md) · [Integer and continuous optimization](../../docs/theory/visit-optimization.md) · [Two exact return curves and mixture inequality](../../docs/theory/reciprocal-returns.md) · [Different estimators](../visit_sharp/)

A visit reads the next pre-existing binary report in one independent field at a cost of one. Eligible fields have at most probability \(H_j\) of no hit through visit j. Ineligible fields never hit. The target is the fraction eligible. The assumptions exclude false positives, variation in visit prices and use of elapsed time. Treating a long follow-up as physically unconstrained is a significant simplification. Every result below is conditional on a survey model. No sky data enter these calculations.

## Separating three comparisons

![Profiles, losses and reversal](../../figures/png/visit_grid.png)

**A and B.** At B=128 and \(H_j=1/(j+1)\), the best common-depth ever-positive estimate takes 16 fields to depth eight. Its maximum squared loss in expectation is \(1/48\), the dotted line in B. The threshold design from [I4b](../../docs/theory/visit-budget.md) plans 37 fields on the first visit and reaches five fields at depth ten. The return design of [I4d](../../docs/theory/stationary-visits.md) checks 64 initial bits. After a hit, credit the additional wait to a second hit, capped at 11. A miss gives zero credit. Average the credits, stopping at the upper clip. All three project to [0,1] in B.

The uniform eligible law, with fixed latent hit probability per field drawn uniformly and then independent visits, is enough to establish two strict comparisons. At eligible fraction .75 the projected threshold risk is in [.02347279,.02372737], and the projected return risk is about .03165380. Hence even their **projected** worst risks exceed the common-depth worst risk. The thin gold band comes from integer rounding of weights in the certificate. These are mathematical bounds for specific designs. The exact values for other fractions in B use the same reference law.

Optimizing the **raw** inverse-weighted first-hit family over every integer profile changes the ranking. The unique optimum on the general temporal class is the green schedule in A. It has raw worst risk .01996867, 4.15% below \(1/48\), and hence has projected worst risk no larger than .01996867. Its own projected optimum and the optimum over other statistics are separate questions. In 41,959,382,089 possible nonempty profiles costing at most 128 visits, exact dynamic bounds leave only 11 to compare directly.

**C.** At each tested power of two, the green curve shows the first-hit upper bound multiplied by B. The verified lower bounds are close by, within .084% of the upper throughout. The red curve uses the exact stationary optimum over the second-hit cap with the specified n. At powers \(2^7,\dots,2^{21}\) the optimized first-hit raw family wins. At \(2^{22},\dots,2^{32}\) the return family wins. These inequalities hold for **any** eligible class between the uniform reference with unknown eligible fraction and all stationary laws with the given silence upper bounds. The dashed leading terms cross much too early. Neither asymptotic formula alone ranks finite designs.

**D.** At 17 more closely spaced budgets from \(2^{21}\) through \(2^{22}\), use the same first-hit bounds and recompute the return optimum for two temporal classes. Plot 100 times the return-to-first risk ratio minus 100, with bounds so narrow that they are difficult to see separately. Above zero favors first. In the three shaded cases the two raw rankings disagree. Each bracket below is rounded outward and is in units of \(10^{-6}\) squared loss.

|Budget|First, either class|Return, any unknown iid mixture|Return, any stationary law|
|---:|---:|---:|---:|
|2,359,296|[10.3042, 10.3047]|[10.2902, 10.2903]|[10.4044, 10.4045]|
|2,490,368|[9.8482, 9.8487]|[9.7919, 9.7920]|[9.9005, 9.9006]|
|2,621,440|[9.4340, 9.4345]|[9.3414, 9.3415]|[9.4445, 9.4446]|

In the smaller class U is arbitrary under the silence bounds, with repeats independent conditional on U. The larger class also permits random phases of periodic signals. At every tested budget the brackets separate. Two budgets below this triple on the fine grid favor first in both classes, and the remaining twelve above it favor return. These points give no exact cutoff, and the differences are small. The full grid was chosen after the initial powers-of-two comparison. I4n first checked the uniform versus stationary classes. The [I4o bound](../../docs/theory/reciprocal-returns.md) extends the reversal to **unknown** mixtures. A finite risk advantage here does not rank adaptive methods in general or even these same estimates after clipping.

## Sensitivity to the source of silence

![Independent synthetic survey checks](../../figures/png/visit_stress.png)

All simulations in this directory set the eligible fraction to .4. Each of the 96 configurations uses 4,096 independent repeated surveys. All sampled outputs respect the budget. Equal and threshold skip future visits after success without reallocating them. Return uses the theoretical crossing rule for M and Other uses the minimum of a conservative upper bound. The projected estimate is realized exactly by early stopping, with credit known at the last possible visit even without the final bit. See [implementation](../../genesis/horizons.py). Computing the unclipped estimator for comparison can require hypothetical extra visits.

* Uniform and random periodic phases have the same reciprocal silence curve. Use period k with probability \(2/[(k+1)(k+2)]\), one hit per period and a uniform phase. The two designs based on first hits, and these two on a single return, have identical respective output distributions under these two laws. A full word can distinguish them. A different latent process need not show up in a chosen summary.
* Replace .1%, 1% or all eligible uniform fields by versions that never report after their **first** hit. The first-hit law is unchanged. The default return rule at B=32,768 uses \(M=181\). With one-shot fraction f its mean before clipping is \(.4[(1-f)(1-1/182)+181 f/2]\). The long silence following an exceptional success counts as a large credit, raising the mean by .358 when f=.01. This is why error can **increase** with a larger budget.
* Long tail uses actual \(h_j=1/\sqrt{j+1}\) under a reciprocal design. The latent \(U=1-e^{-G}\) uses a shape 1/2, rate 1 gamma variable. Bright and faint use fixed .20 and .05 under a .20 lower-bound design. Both types of violation cause systematic underestimation in at least one method.

Here are projected mean estimates at 32,768 visits. In A and C, intervals for means or squared errors are ±1.96 Monte Carlo SE, often smaller than the markers. In B the lines connect the three tested budgets.

|Eligible law|Equal|Threshold|Return|Other|
|---|---:|---:|---:|---:|
|Uniform|.39239|.39829|.39802|.39697|
|Periodic|.39258|.39766|.39749|.39699|
|.1% once|.39230|.39794|.43346|.42201|
|1% once|.39199|.39744|.75598|.64795|
|All once|.39251|.39822|1|1|
|Long tail|.34415|.37036|.37020|.36474|
|Bright|.39666|.40018|.39973|.39981|
|Faint|.27063|.34841|.32264|.33716|

At the same budget the return estimator's projected MSE rises from .0001971 (SE .0000044) under uniform to .13108 (SE .00075) under 1% once. Threshold MSE is .0002955 and .0002810, respectively. Panel D compares the fast simulator to direct generation of binary symbols at B=128, with a separate 4,096 trials per configuration. Of 128 differences, 22 have zero estimated error, 6 exceed 1.96 combined SE in absolute value, and the largest standardized difference is 2.34. Across all 96 configurations the raw mean and raw squared error deviate from their analytic values by at most 2.64 and 2.52 simulation SE. These are diagnostics on related quantities without a multiplicity correction. The two simulation methods use different random streams.

## Other bounds on silence

[risks.csv](risks.csv) contains 17 budgets each for \(H_j=(1-e)^j\) at \(e=.01,.2\), three powers \((1+j)^{-a}\) at \(a=.5,1,2\), a staircase \(.6^{\lfloor j/4\rfloor}\) and \(.25+.75(.7)^j\). Each first-hit maximum is for arbitrary temporal records and each return maximum for stationary records. Check the population class before comparing columns. At \(2^{20}\) with the last curve, a return cap of 262,144 gives raw worst risk .12502 versus .06251 at the alternative cap 33. The scale calculated by an order theorem is not a finite prescription for optimizing constants. [partitions.csv](partitions.csv) also checks four cases through budget 18, including a unit step down to zero on visit four. Against the geometric .2 envelope at B=13, allowing an unspent visit improves the best integer raw first risk from .17486 to .16721. With these weights, forcing another initial visit can reduce accuracy.

## Reproduction and table guide

```sh
export OPENBLAS_NUM_THREADS=1
python -m experiments.visit_grid
python -m experiments.visit_integer
python -m experiments.visit_streams --workers 2
python -m experiments.visit_optimum --search
python -S tools/check_visit_certificate.py
python -m experiments.visit_relax
python -S tools/check_visit_relax.py --write
python -m experiments.visit_crossover
python -S tools/check_visit_crossover.py --write
python -m experiments.visit_turn
python -S -m tools.check_visit_turn --write
python -S -m tools.check_visit_mixture --write
python -m figures.visit_grid
python -m unittest tests.test_horizons tests.test_visit_experiments tests.test_visit_relax tests.test_reciprocal
```

For an independent audit use just the five `python -S` commands, dropping every `--write`. This omits the search, needs no numerical libraries and compares to the saved bounds. Search results may differ between environments. A new design should pass the corresponding checks.

* [surveys.npz](surveys.npz) uses keys `name_budget_method`, with rows of raw estimate, projected estimate, paid visits, fields and first-hit fields. The suffix `_direct` drops the first column. See [performance.csv](performance.csv), [direct.csv](direct.csv) and [sampler](../../experiments/visit_streams.py).
* [certificates.csv](certificates.csv) rounds the B=128 projected risk comparisons from [exact values](certificates.json). [optimum.json](optimum.json) and [optimum.csv](optimum.csv) record the raw optimum certificate and depths remaining after pruning. [verified.csv](verified.csv) brackets the general first-hit optima using [profile choices](profiles.csv) and [adverse witnesses](dual.csv). [relax.csv](relax.csv) gives unverified search diagnostics.
* [crossover.csv](crossover.csv) uses [reach](wide_decisions.csv) and [adverse fractions](wide_witnesses.csv) on powers of two. [turn.csv](turn.csv) adds [finer budget profiles](turn_decisions.csv) and [witnesses](turn_witnesses.csv) and sharpens the return bounds. [mixture.csv](mixture.csv) verifies the unknown mixture extension to the same points. The two endpoint budgets appear in both groups, with tighter first-hit intervals in the finer search. Lower and upper limits are rounded out. At some budgets the two displayed endpoints can differ by one final place when the internal bound is exact.
