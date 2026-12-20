# G4a · Establishment and calendar time under loss

[Question and scoring](../../research/design/G-congestion.md) · [Combined law](../../docs/theory/congestion.md) · [Earlier routing test](../crowding/README.md) · [Rules](../../configs/congestion.json)

The two circuits needed to make a complete pair are copied independently after placement. We varied the chance w of retaining each circuit already held. Loss changes the distribution of surviving founders and their scaled sizes (the random amplitude D). It also changes the growth root used in the clock from ρ to σ = w²ρ. Four calculations keep the same temporary competition for positions in all cases. They include neither change, only the time argument, only the law of D, or both. The two partial calculations diagnose which terms matter. We do not ascribe a real physical process to inconsistent clocks.

![Correction for loss in the old fragile case, a held-out linked case, and across capacities](../../figures/png/congestion.png)

The first two panels show the probabilities of first reaching H = √K by a given round. Symbols sample the empirical CDF every 12 or 15 rounds for display. Lines show interval midpoints, with the tail extended using the last bound and eventual prediction. A uses 2¹⁴ positions, B uses 2²⁶. C averages maximum excess distance from the forecast intervals through the cap over five new rules per capacity. An unconditional denominator includes failures to reach H.

## Historical check

Fragile lost each circuit with probability .8/H per copy. At H = 128 and 163 rounds, a fixed route that requires both circuits throughout has a retention factor of about .130. In a branching population surviving families compete with additional attempts, so this factor alone cannot give the probability of success. At this size the actual H-hit fraction was .32751. The original prediction was .53439. Evaluating both the retained founder distribution and the thinned growth gives .34013. Maximum interval discrepancies for the three historical cells under the common inversion grid were .2905, .0538 and .0130 when ignoring loss. With both changes they were .0126, .0104 and .0040. These are earlier data. The first rate estimate under retention was known before the new comparison.

## Fixed losses on holdout

The new rule combinations had per-slot loss .006 to .03, independently each copy. For each at 2¹⁴, 2²⁰ and 2²⁶ we ran 4,096 new histories (61,440 total). Forecasts preceded sampling in 736e986. Every H and 4H record was resolved by passage or extinction. At these fixed losses even a larger population can make predictions worse if it extends the time during which loss is ignored. In *rivals*, power 26, .00317 of histories had reached H by round 298. Ignoring loss predicts .93749–.93762. Changing just D predicts .72511–.72518 at that round, despite a very good prediction of the eventual rate (.73312 versus .73535 observed). With both changes the largest gap is .01507.

Mean absolute errors, each new cell equally weighted:

| Prediction | H clock | 4H hit | Distinct at 4H | Fixed-time tilt |
|---|---:|---:|---:|---:|
| Loss ignored | .72590 | .30259 | .17901 | .50955 |
| Only clock | .30058 | .30259 | .17901 | .09705 |
| Only D | .48948 | .01339 | .00654 | .22948 |
| Both | .01744 | .01339 | .00654 | .01007 |

The clock score is the maximum CDF gap over all integer rounds through the cap. Two draws with replacement define distinct origin, zero on misses. The tilt is exp(−J/4H) at the predesignated round floor(log H / log σ), using J complete carriers, zero carriers after extinction. The identical predictions within each pair of static columns follow from the formulas. At selection of these parameters all cases had positive growth after loss. The mixed model is not being evaluated for arbitrarily vanishing margins.

Both changes give the lowest clock error in **all 15 cells**. The cellwise .05 DKW yardstick is .02122 and the 15-cell union bound is .02794. Three cells exceed both, all at 2¹⁴. Rivals, triple and narrow have gaps .03353, .04116 and .04931. The other two small cells have .01629 and .01494. Mean clock gaps with both changes are .03104, .01007 and .01120 by increasing capacity. The small improvement at the intermediate capacity over the largest is within a regime where sampling fluctuation matters. For narrow, power 14, only .01587 had passed by round 112 versus the predicted .06517–.06722. The eventual fraction is also lower by .04432. Its post-loss root is only 1.005276. The predictions use the isolated-family limit before the finite hit, which is questionable near this boundary.

At the largest size the distinct statistic remains high in two cells by more than 1.96 Monte Carlo standard errors, narrow (.07038, SE .00252 versus .06489) and quick (.12722, SE .00317 versus .12089). Late origins can arise even if their asymptotic share is negligible. No correction was fitted to these discrepancies. This test addresses two reduced mechanisms and a specific competition rule. The samples do not measure the rate of any event in a natural system.

## Reproduction

~~~sh
export OPENBLAS_NUM_THREADS=1
python -m experiments.congestion forecast --workers 4
python -m experiments.congestion sample --workers 4
python -m experiments.congestion_score
python -m unittest tests.test_crowding tests.test_congestion
python -m figures.crowding
~~~

The historical files come from [crowding/histories](../crowding/histories). New [histories](histories) use the [G2](../assembly/README.md) format. The finite engine is unchanged. For the original slots, date and cap are the ones observed in G4. [Predictions](predictions.csv) records actual retention and that used for D, the clock, analytic moments, quadrature change (correction), tilt, and shares. [Calendar](calendar.csv) joins on cell and method, using smoothing width .002 relative to the upper scale in each band. The largest inverted interval width is under .00666. The largest initial Taylor bound is below 8.5 × 10⁻¹¹. Analytic truncation budgets exclude arithmetic errors. [Observed](observed.csv) contains the empirical H CDF. [Timing](timing.csv) and [scores](scores.csv) give per-method gaps and static estimators. See [ranks](ranks.csv) and [summary](summary.csv) for aggregation including ties. No equalities of finite truth to the asymptotic predictions are assumed.
