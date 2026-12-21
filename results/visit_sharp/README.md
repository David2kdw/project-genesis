# I4i–l · The value of following an already detected field

[Sharp limits](../../docs/theory/visit-constants.md) · [Stationary fixed plans](../../docs/theory/centered-visits.md) · [Stopped means](../../docs/theory/renewal-budget.md) · [Exceptions](../../docs/theory/exceptional-fields.md) · [I4k design](../../research/design/I-renewal.md) · [I4l design and timing](../../research/design/I-exceptions.md)

![Return laws, finite risks and influence of transient fields](../../figures/png/visit_sharp.png)

**All fields and reports are simulated.** The target is the fraction of eligible fields in a population of independent fields. Eligibility is a label given by the experiment. Neither an extraterrestrial detection procedure nor any actual relation between eligibility and civilization is assumed. Visits read the next bit on the local sequence. The elapsed time of all other fields is irrelevant to the experiment. One bit costs one unit, including a miss, with zero overhead to change fields.

## What the theorems compare

Let \(B\) be a hard budget and \(l=\log B\). Eligible fields may have any silence curve at most \(1/(j+1)\) through j visits. All other fields are permanently silent. In the following table an entry gives the leading term of the smallest **worst-case** mean squared error over all estimators and designs in that cell, as \(B\to\infty\). The last column assumes an unknown distribution of within-field probabilities, conditionally independent observations given such a probability. Stationarity allows dependence and does not require ergodicity.

|Plan|Unrestricted|Stationary|Conditional independence|
|---|---:|---:|---:|
|Preassigned, first detection|\(l^2/(4B)\)|\(l^2/(4B)\)|\(l^2/(4B)\)|
|Preassigned, all reports|\(l^2/(4B)\)|\(l^2/[4(1+(\log 2)/2)B]\)|\(l^2/[4\zeta(2)B]\)|
|Adaptive until first detection|\(l^2/(16B)\)|\(l^2/(16B)\)|\(l^2/(16B)\)|
|Adaptive including returns|\(l^2/(16B)\)|\(l/B\)|\(l/(8B)\)|

The two different roles of feedback are visible here. Reassigning saved visits reduces the leading cost by a factor of four when using only first detections. Waiting for a later report can remove one logarithm with suitable assumptions. The proof for unrestricted fields includes adverse alternatives that disclose nothing more through their continuation. For stationary fields a long interval to the next report, even with right censoring, can carry information about fields missed entirely. For an unknown mixture of repeat probabilities one can use several fresh waits from the same field. Precise constructions and the lower bounds for arbitrary policies are in I4i–j. The rates are conditional mathematical results. They cannot establish the reciprocal silence bound or stationarity from observations.

The finite estimators here average credits over *completed* fields until the budget ends, then clip. Credits, expenses and sample size are dependent. A stopped-sum bound in I4k permits this rule with the same leading upper bounds as in the table. It does not give finite-sample unbiasedness. There is no pilot and no independent estimate of the cost distribution.

## Populations with identical first detections

Every eligible law used in the trials has \(P(T>j)=1/(1+j)\) for its first report T, exactly in the ideal probability model. Only the continuation differs.

* `uniform` draws a field probability uniformly on \((0,1)\) and repeats independent Bernoulli trials at that probability.
* `periodic` draws period k with mass \(2/[(k+1)(k+2)]\), k from 1 onwards, and an independent uniform phase among its k positions. At j the first-hit mass is \(\sum_{k\ge j}2/[k(k+1)(k+2)]=1/[j(j+1)]\).
* `renewal` draws T directly, then has iid interarrival times G with \(P(G\ge k)=2/[k(k+1)]\). The mean gap is 2. Its equilibrium first-report mass is \(P(G\ge j)/2\) as required.
* `once` has no second report. `mixed` replaces 1% of eligible uniform fields by this one-report law. `mix001` and `mix003` replace 0.1% and 0.3%. These changes violate stationarity and preserve the first-hit law.

The analytic claims are about exact probability laws. The implementation samples at machine precision using the NumPy bit generator and inverse transforms. Rounding probabilities for extremely late returns have no bearing on the exact proofs.

## Ten procedures and three budgets

[performance.csv](performance.csv) contains 330 settings at budgets 128, 2,048 and 32,768 with 4,096 independent surveys each. All five main populations at eligible fraction .4, plus the three stationary ones at .5 and .95. Of these settings, 96 deliberately violate the procedure's assumptions (`admissible=0`). The indicator is a statement about the data generator, never available to the procedures.

* `fixed` and `recycle` draw a random maximum with survival \(1/j\) through \(M=\lfloor\sqrt B\rfloor\) and credit the first report's index if seen. Only the latter reuses spare visits. `center` uses detections on both sides of a random center, `count` the number of reports under conditional independence. Both have preassigned lengths.
* `single` credits the capped return after a first-visit success. `block` averages capped returns for a short set of starting visits, reusing all overlapping observations. `wait` searches briefly then records fresh rounded waits under conditional independence. At these budgets this is only two or three starts with **one** wait. `wait4` deliberately uses four starts and four waits. See I4k for formulas.
* `nested` and `return` are [I4f comparators](../visit_grid/), with deterministic first-hit depths or the original projected second-hit rule. They need not spend the entire budget. They were already studied under other seeds. Do not count repeat runs of the same law as additional populations.

Results below use \(B=32{,}768\), \(\pi=.4\). The first three columns are mean estimates. The final two columns give mean squared loss and Monte Carlo standard error, both multiplied by \(10^4\), for uniform visibility and for 1% one-report fields mixed into it.

|Procedure|Uniform|Periodic|Renewal|Uniform loss|Mixed loss|
|---|---:|---:|---:|---:|---:|
|Fixed|.3973|.3979|.3981|3.03 ± .07|3.24 ± .07|
|Centered|.3960|.3968|.3969|2.86 ± .07|6.04 ± .21|
|Count|.3968|.4407|.3544|2.55 ± .06|4.55 ± .15|
|Recycle|.3978|.3979|.3981|2.22 ± .05|2.24 ± .05|
|Single|.3978|.3977|.3980|1.43 ± .03|1302.65 ± 6.89|
|Block|.3978|.3980|.3979|1.32 ± .03|318.98 ± 2.21|
|Wait|.3975|.4233|.3617|1.16 ± .03|317.42 ± 2.10|
|Four waits|.3980|.4229|.3620|1.34 ± .03|208.44 ± 2.09|
|Threshold|.3978|.3976|.3980|2.82 ± .06|2.70 ± .06|
|Return|.3979|.3980|.3980|2.04 ± .05|1302.31 ± 7.42|

Under uniform visibility at .4 the recycle rule completed about 7,952 fields, versus 5,678 with fixed first-hit lengths. Single completed 23,443, versus 8,793 with block. Despite completing fewer fields, block had slightly smaller squared loss than single. Under the periodic and renewal laws, count and both wait rules have substantial biases of opposite sign. Recycling first detections has comparable loss to wait or lower at .95 even under uniform visibility (.000231 versus .000252), and lower than block under all three stationary populations studied at .95. The near-boundary comparison illustrates how a low cost of finding the many eligible fields can dominate a large-budget rate comparison.

## Can a small exceptional population be accommodated?

In I4l only the **aggregate** silence bound on eligibles is needed. If the proportion departing from stationarity among them is at most a supplied \(\epsilon\), the optimal squared risk up to universal factors is
\[
 \frac{l^2}{B\min\{l,\,1+\log_+(l/(\epsilon\sqrt B))\}}.
\]
For a fixed positive exception fraction, even a fully adaptive policy loses the logarithmic improvement. A stronger silence bound separately on each component leads to a distinct open problem for some shrinking fractions. The lower bound in I4l uses phase-selective exceptions. A one-report mixture in these experiments is a different example.

The implemented survey assigns at most one nonunit gap to a designated date, in layers with ratio q and a randomized maximum. Its mean credit conditional on a complete sequence and averaged over independent horizon draws is at most \(1+2q\), although a realized credit can be larger. [layers.csv](layers.csv) gives 126 settings with 4,096 repetitions each. We tested q of 2, 4, 8, 16 and tuning by two supplied bounds .001 and .01. These bounds are sensitivity parameters, including cases where they understate the true exception share. They do not estimate that share. The q=2 continuation outside the theorem's small-exception regime is exploratory.

At the same budget and fraction as above, with one-report share \(\rho\), a fully observed credit has expectation
\[
 .4\left[(1-\rho)\frac{181}{182}+\rho\frac{181}{1+d_*}\right],
 \qquad d_*=\max\{q^j:q^j\le181/2,\ j\ge0\}.
\]
The largest demand is 64 for q of 2, 4 and 8, but only 16 at q of 16. This explains the sharp jump between the last two settings. Figure C also shows discontinuities at other integer ratios. Figure D compares their finite-sample accuracy.

|q|One-report share|Predicted credit|Mean estimate|Squared loss × \(10^4\)|Completed fields|
|---:|---:|---:|---:|---:|---:|
|2|1%|.40496|.40499|7.74 ± .19|7,177|
|4|1%|.40496|.40527|6.54 ± .17|8,617|
|8|1%|.40496|.40504|5.36 ± .14|9,927|
|16|1%|.43641|.43592|21.11 ± .41|13,226|
|8|0%|.39780|.39781|3.40 ± .08|10,168|

At 1%, single gave .75583 and block .57430. Layering greatly reduced the distortion. **All six layer settings still lost to recycle first detections on that mixed population** at this budget. The formula for .01 chose q=2, again worse in these trials than q=8. The q=8 observation is a comparison after looking at the table, without a holdout. No finite optimum is claimed. Across 126 cells the largest absolute discrepancy between the mean raw stopped value and the unstopped credit prediction divided by the raw standard error was 3.23 (renewal, q=4, 32,768). This comparison is diagnostic only, since stopping changes the expectation and there are many cells.

## Reproduction and checks

```sh
OPENBLAS_NUM_THREADS=1 python -m experiments.visit_sharp --workers 2
OPENBLAS_NUM_THREADS=1 python -m experiments.visit_layers --workers 2
python -m figures.visit_sharp
python -m unittest tests.test_centered tests.test_visit_sharp tests.test_assignment
```

Master seeds 139831 and 4103751 with separately named streams for survey design and field law. Worker count does not affect the stream keys. The [C++ engine](../../experiments/visit_sharp.cpp) reads the same random stream format as the Python references. Unit tests check histories on the same draws, exhaustive short sequences and conservation under shifts. [surveys.npz](surveys.npz) has one 4,096 × 4 array per `family_method_budget_fraction` and [layers.npz](layers.npz) one per `family_budget_setting` plus the string array `columns` in both. Columns are credit before final clipping, cost, completed fields and discarded visits. The original `return` comparator already implements projection by stopping at the ceiling. Standard errors in the CSVs are sample standard deviations across repetitions divided by 64. The figure's whiskers are 1.96 such errors. They are pointwise and can be shorter than a marker.
