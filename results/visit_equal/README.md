# I4a, I4m · How much can an equal-length survey tell us?

[Plan I4a](../../research/design/I-equaldemo.md) · [I4m after preliminary bounds](../../research/design/I-affine.md) · [Population proof and rates](../../docs/theory/equal-visits.md) · [Finite certificates](../../docs/theory/affine-visits.md) · [Chinese correction](../../research/journal/46a-correction.md)

Each independent field has an unknown fixed hit probability U drawn from the same arbitrary mixing law. Ineligible fields have U=0. Eligible fields have \(U\ge e\), where e must be known externally. Each of n fields receives m conditionally independent visits. We seek the fraction eligible, **not** the fraction that had any physical activity. An occasionally active source that cannot be seen at all counts as ineligible. None of the hypothetical floors in this study has been measured for extraterrestrial societies.

## Two distinct barriers

![Population and finite comparisons](../../figures/png/visit_equal.png)

* A uses six discrete probabilities, displayed as equally spaced categories with rounded labels. In the orange population, 85.48% of fields have U=0. In green, 95.27% have U=.01, and every field is eligible. B shows the common distribution for four visits on a log axis. In either case about 91.75% of fields record no hits. Equality is exact in the construction and also holds for time-ordered binary reports. C varies m and e. This is a worst case over pairs sharing the same **population distribution of records**, not the range for every possible population. Even infinitely many fields cannot resolve these pairs at that m.
* D uses [finite certificates](certified.csv). Each band lies between square roots of upper and lower bounds on the worst-case squared risk minimized over estimators. The dashed curve assumes the exact population law is given. Connections are graphical guides between the calculated integers. Population ambiguity can become negligible while finite uncertainty is large. No plotted band represents a sampling confidence interval.

For n=1,000,000 and \(e=10^{-4}\) the following are selected **squared** losses. Values are rounded for display. Consult the tables for outward bounds.

|m|Population law known|I4a lower|I4a upper|I4m lower|I4m upper|
|---:|---:|---:|---:|---:|---:|
|16|.23757|.23757|.24620|.24031|.24526|
|64|.11590|.11590|.23390|.20908|.21561|
|256|.0001394|.0007543|.18765|.12399|.13215|
|512|5.10×10⁻⁹|2.15×10⁻⁵|.13750|.06616|.07320|
|1024|6.50×10⁻¹⁸|2.50×10⁻⁷|.07499|.02234|.02632|
|4096|2.79×10⁻⁷¹|2.50×10⁻⁷|.00442|.000339|.000501|

At m=512, the full-degree population-optimal polynomial score before projection has variance of the sample mean at least \(2.50\times10^{291}\) at U=1/2. This instability was calculated directly from two adjacent counts. It does not imply that projecting or regularizing the same statistic performs that badly. A reduced-interval pair matching ten moments has eligibility separation .01102 and computed single-field TV about \(3.32\times10^{-14}\), far below the conservative rational bound \(2.92\times10^{-7}\). The pair is almost needlessly close for this n. A different pair from I4m has separation .53640, eligible proportions .46360 and .9999995, with single-field affinity at least .99999995817. Even after raising the affinity to two million, the testing lower bound on squared risk is .06615 or higher. A score with certified risk below .07320 shows that this large lower bound is informative.

![Width of finite risk bounds](../../figures/png/visit_brackets.png)

A–B use the same million-field comparison. A clips the population curve below the plotting range. C shows the target gap of each **proposed** I4m pair at minimum positive probability .0001, compared with the maximum gap under identical count laws. Positive gaps in C need not give the dominant lower bound. D counts 44 designs per floor. The median I4m ratio of upper to lower risk bound across the 132 designs is 1.103. The maximum is below 2.490, at n=100, m=128, e=.01. In 101 designs the I4m upper bound improves the I4a one. Taking the better bound on each side is valid. Neither score family is always best.

## Applying a verified score

From the repository root, after verifying the archived inputs, an example for 100 fields surveyed four times each follows. This is an illustrative histogram, not a dataset.

```python
from genesis.affine_visits import archived
s = archived(4, 100, "0.01")
print(float(s.estimate([92, 5, 1, 1, 1])))  # includes all 92 non-detections
print(float(s.upper))                      # worst-case MSE bound
```

The [reader](../../genesis/affine_visits.py) uses the stored integer score and its final category for all larger counts. It projects to the unit interval and uses the constant one half in the nine cells with a reported upper bound of .25. To use another location pass the containing folder explicitly. A verified comparison for one design does not automatically cover another design, correlated fields, insufficient entries in the denominator, false positives or changing latent probabilities. In particular, an estimator chosen by trying several plausible floors **on the same observed data** has no automatic uniform guarantee from these tables.

## Reproducing the tables

```sh
export OPENBLAS_NUM_THREADS=1
python -m experiments.visit_equal
python -m experiments.visit_pairs
python -m experiments.visit_affine --workers 2
python -S tools/check_affine.py --workers 2 --write
python -m figures.visit_equal
python -m unittest tests.test_equal_visits tests.test_affine
```

To check the saved finite brackets independently run only `python -S tools/check_affine.py --workers 2`, without the write flag. The separate floating-point search can find different witnesses on another machine. Reverify any new proposals before use.

* [limits.csv](limits.csv) includes exact-arithmetic expressions printed with directed rounding. Full and reduced lower bounds, the Bernoulli lower bound, winning upper score, endpoint, shrinkage weight and unprojected variance example are all retained. Raw variance entries can exceed binary64 range. Parse as decimal. A [recalculation](../../research/journal/46a-correction.md) corrected seven upper bounds after counterexamples to an earlier tail argument.
* [pairs.csv](pairs.csv), [nodes.csv](nodes.csv), [mixture.csv](mixture.csv) are a **numerical** audit of 8 full pairs at two floors and 11 short-interval pairs at the smallest floor where they gave the best initial lower bound. The latter include all the I4a rows satisfying that rule. The left population places mass at zero. Columns h2 and joint_h2 denote one minus affinity at a single field and at n fields. Differences use working precision before rounding. For full pairs the largest TV discrepancy at 150 digits is below \(1.6\times10^{-150}\). Tiny displayed differences for these pairs have no scientific meaning.
* [search.csv](search.csv) gives the two finite optimization diagnostics. [witnesses.json](witnesses.json) contains all integer candidate pairs and upper scores and their denominators. [certified.csv](certified.csv) gives independent rational bounds, rounded out. Atom and mesh list separate upper estimates at zero and on the positive mesh. Apply the continuous interpolation factor to the latter as in [the proof](../../docs/theory/affine-visits.md). The recorded ratio is formed before rounding. Extreme powers must use the internal high precision affinity.
