# H1 · Paying for access changes the information bound

[Derivation](../../docs/theory/traffic.md) · [Design](../../research/design/H-budget.md) · [Sources and reading extent](../../literature/notes/density.md)

Deterministic model calculations. Sites have supplied work and an externally correlated input. There is no local priority. An extra blind visit by a losing ticket, when allowed, does not spend a second viable ticket. The unit of information here is **nats per source transition**, independent of whether a controller was present to use that transition. No work charge for building a larger alphabet or obtaining the input is included.

![Density intersections and information floors](../../figures/png/traffic.png)

**A.** For a common compatible code, d = 8, delivery g = .99, reset R = .97, thermal high fraction x = .15, and persistence p = .96. The black line gives available viable tickets per active site at stationary density. The curves give the requirement for maintaining that density with the three routing services. The lower and upper roots are .1351 and .4439 with one visit, .0638 and .7749 with a 50% chance of a second try, and .0436 and .8914 with a guaranteed blind retry after failure. The lower point is unstable along one direction. The upper one is locally attracting in the common-setting deterministic law. There is still a stable empty state.

**B.** Ideal infimum over single-high-symbol operations, allowing the energy unit to shrink and delivery to become arbitrarily reliable. Using one blind draw per viable ticket imposes a positive information gap, **.53253 nats** even when any positive density suffices. The smaller continuous-reference infimum .53230 allows more than one high symbol. At one blind retry the unrestricted floor vanishes. At half occupancy, one shot requires at least 1.44581 nats, one retry at least .12584 nats. A harder requirement can be infeasible for every alphabet. If instead **every visit** spends a viable ticket, padding the visited list gives the first service's upper bound, even under adaptive rejection.

**C.** Numerical optima divided by the leading terms of equation (6), for full retry, full visibility, R = .97, unit L = .3. This holds L fixed while varying d and the equilibrium mass x. Delivery loss is \(10^{-j}\). The extreme exponents probe the singular mathematical limit. They cannot be represented by ordinary double precision in a finite simulator.

## How much can change at fixed operating resources?

Holding g = .99, R = .97, L = .3 and full visibility, optimizing over all integer d gives the following values at the tangent. With a slightly higher signal the nonzero attracting point separates from the unstable point.

| Chance of a blind retry | Best d | Required information | Density at tangency |
|---:|---:|---:|---:|
| 0 | 9 | 1.71343 | .27873 |
| .25 | 7 | 1.13845 | .31881 |
| .5 | 7 | .74939 | .32890 |
| .75 | 7 | .47821 | .32842 |
| 1 | 14 | .27575 | .26189 |

Across 1,600 parameter combinations, 850 fail the analytic feasibility test even with arbitrarily large d. Another 146 cannot maintain any positive state with d at most 64, the current ceiling of the general discrete controller simulator, but have an unbounded-alphabet solution at a finite d. These are counts on a deliberately chosen grid. No distribution of natural parameters is implied.

The high-reliability limit is slow. For example with loss .001 and one retry, the optimum is d = 257 at .14697 nats, while the leading size formula predicts about 586. Constraining d ≤ 64 increases the minimum to .16245. In [precision.csv](precision.csv) the logarithmic refinement to the leading information even gives a **negative** value at loss .1. It is an asymptotic expansion. For loss 10⁻⁹ the ordinary optimizer and the high-precision optimizer differ by 1,004,345 in the minimizing d, yet by less than 4.2 × 10⁻¹¹ nats in the value including the effect of input rounding. Use the high-precision table there. Alphabet counts above the present simulation ceiling are algebraic calculations only.

## Reproduction and caveats

~~~sh
python -m experiments.traffic_precise
python -m experiments.traffic
python -m unittest tests.test_traffic
python -m figures.traffic
~~~

- [resources.csv](resources.csv) gives the energy-unit, delivery, reset, visibility and retry grid. The optimum uses the interval and tail inequalities in the derivation. The d ≤ 64 columns use literal enumeration. d, p, high-group mass and tangent refer to the optimized operational threshold. Blank numeric cells indicate infeasibility.
- [retry.csv](retry.csv) and [density.csv](density.csv) vary retry or required density at ideal delivery and small cost, separately. The delivered setting is unattainable exactly at g = 1 in the model. At retry one, d = 2 in the zero-density row represents a tie for all finite d.
- [precision.csv](precision.csv) uses between 56 and 237 working decimal places, direct conditional KL and another subdivision strategy. Selected rows at powers 2, 7, 12, 32 were recomputed at 27 extra digits and agreed to displayed precision. [audit.csv](audit.csv) compares two numerical workflows down to loss 10⁻⁹. Standard numerical arithmetic has no rigorous enclosure here. The analytic proof of the large-loss-exponent behavior is independent of these observations.
- An initial high-precision implementation tested the remote tail against the last sampled integer. The procedure failed to cut the tail. The fix used the best value seen. A nonshrinking integer interval of length two was then interrupted and the split corrected to be strictly internal. Both errors occurred before storing results. The independent trial tests check the optimum against complete enumeration in moderate cases.
