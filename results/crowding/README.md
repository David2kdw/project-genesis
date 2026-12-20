# G4 · The disappearing crowd

[Initial question](../../research/design/G-routing.md) · [Pre-sample comparison](../../research/design/G-routing-test.md) · [Derivation](../../docs/theory/crowding.md) · [Follow-up on the worst miss](../congestion/README.md)

What if a rare group grows while another, much larger population competes with it? The old [G2 matching rule](../assembly/README.md) seated viable proposals in one-to-one pairs while places were available. Here each unreserved proposal picks a free position independently and only one survives at a contested position. Every finite history uses the latter rule. The four predictions use the same sparse growth matrix. They vary whether this temporary competition affects occasions for completing both circuits, subsequent growth of a complete family, both, or neither. The two partial changes diagnose the discrepancy. They are not required to be realizable services.

![Transient stock, timing and errors across capacity](../../figures/png/crowding.png)

A and B use the fast case. The pooled acceptance probability approaches one as the initially bare majority declines. In B the goal is H = √K = 8,192 complete controllers. Symbols show empirical cumulative probabilities at alternate rounds, including misses in the denominator. Lines are the midpoints of forecast intervals. C averages the **maximum** excess distance beyond the interval over rounds in each cell, across six new non-control rules. It gives each rule one vote. No finite trajectories were used to calibrate either service schedule.

## Historical discrepancy

At power 26 the previous largest calendar discrepancy of about .15 came from the known collision cell, 4,096 trials. By round 196, .36890 had reached H. Estimates computed with the new common inversion grid:

| Mechanism including collisions | Pr(hit by 196) | Maximum gap through cap |
|---|---:|---:|
| Neither | .51924–.52183 | .15034 |
| Acquisition only | .42910–.43160 | .06021 |
| Family only | .46352–.46620 | .09869 |
| Both | .37605–.37856 | .00937 |

Changing inversion resolution explains the small difference between this comparison's control and the earlier .14991 gap. The largest joint-correction discrepancy now occurs at round 270. All four historical cells reuse G2 data. Their improvement is retrospective.

## New histories

[Seven rules](../../configs/crowding.json), three capacities and 8,192 histories each, 172,032 additional trials. Frozen numerical predictions in commit 732d0a1 precede the runs. The new 95% Dvoretzky–Kiefer–Wolfowitz thresholds are .01501 per cell and .02027 for the 21 empirical curves by a union bound. These assess sampling fluctuation against a hypothesis of exact agreement with finite probabilities. There is no finite-size guarantee from the theorem. All trajectories attained each threshold or became extinct first, without censoring at the cap for those still waiting.

| Independent proposals | K = 2¹⁴ | 2²⁰ | 2²⁶ | Neither at 2²⁶ |
|---|---:|---:|---:|---:|
| Reserve, no leading-order bare pool | .04233 | .00825 | .01097 | .01097 |
| Slow | .03014 | .00948 | .00870 | .19206 |
| Ternary | .04855 | .01112 | .00628 | .05782 |
| Ordered | .03190 | .01349 | .00651 | .26225 |
| Jump | .00343 | .00700 | .00719 | .26842 |
| Fast | .02217 | .01099 | .01026 | .37862 |
| Fragile | .29069 | .05403 | .01318 | .19809 |

The first three numeric columns give the maximum gap with both changes. The reserve control produces exactly equal predictions across the four methods, even though next to the small finite target a family can already compete with its own proposals. The entire ordered ranking on **all 18 non-control clocks** is both, acquisition alone, family alone, neither. This ordering of absolute errors is an observation for these particular rules. It need not follow from the ordering of limiting probabilities.

For all seven new cells at the largest capacity the joint forecast stays inside the pointwise-in-cell DKW yardstick for the entire time axis. At the middle capacity fragile exceeds even the panel yardstick. At the smallest capacity six of seven exceed the panel yardstick. In fragile by round 198 the observed .18115 falls far short of .47184–.47215. It uses a loss of .8/H independently per circuit. [G4a](../congestion/README.md) investigates this failure.

### Other predictions

Mean absolute discrepancies in the six non-control cells at 2²⁶. The first row is the time score, the next three are on reaching 4H with zero on a miss. Distinct uses two draws with replacement from current carriers, with identities defined by uninterrupted copies of both functions. The last two are evaluated at the fixed calendar round, tilt = exp(−J/4H) with J complete carriers, and tilt times the ordered different-origin count divided by K.

| Score | Neither | Family | Acquisition | Both |
|---|---:|---:|---:|---:|
| H clock | .22621 | .16052 | .07372 | .00869 |
| 4H hit | .11012 | .09223 | .02751 | .00193 |
| Distinct | .12775 | .10951 | .01588 | .00101 |
| Writer-first share | .04680 | .04011 | .01038 | .00317 |
| Tilt | .14830 | .09246 | .04824 | .00261 |
| Tilted pairs | .66941 | .45134 | .14453 | .00896 |

Both corrections together win outright in just three of six writer-share comparisons, tying for first once (the jump rule lacks that route). Convergence of the CDF alone does not ensure agreement of all readings. For example in fast at 2²⁶ the actual cumulative public reads at the fixed date average .21619 (SE .00969) versus .19076. Tilted pairs are .13366 (SE .00391) versus .12504. These are among many correlated diagnostics. Conditioning, variance and the exposure convention matter. None of the measurements identify extraterrestrial events.

## Archive and regeneration

From repository root with the scientific dependencies and C++ compiler:

~~~sh
export OPENBLAS_NUM_THREADS=1
python -m experiments.crowd_forecast --workers 4
python -m experiments.crowd_sample --workers 4
python -m experiments.crowd_score
python -m unittest tests.test_crowding
~~~

The scoring command reads the original four [G2 histories](../assembly/histories) alongside the 21 new files in [histories](histories) with the same schema. The field **curve** retains the original G2 grouping label for historical cells. Join the new [calendar](calendar.csv) by cell and method. [Stock](stock.csv) has the first 300 pre-renewal stock censuses and next arrival means, before match thinning. [Predictions](predictions.csv) stores rates, route shares, contact and timing ingredients. [Scores](scores.csv) and [stops](stops.csv) use the G2 conventions. The common empirical CDF is in [observed](observed.csv). [Timing](timing.csv), [ranks](ranks.csv) and [summary](summary.csv) report maximum gaps, method ranks and summaries with and without reserve. Midpoints are for display. In scoring, the last lower bound and eventual upper bound extend the inversion grid through the time cap. Frequency smoothing, schedule truncation and Taylor errors apply to ideal arithmetic. The largest inverted interval width was .00443 or less, the largest estimated initial error below 3.5 × 10⁻¹¹. Varying the real integral grid and span changed recorded shares by at most 1.4 × 10⁻¹¹. The tests compare the accelerated vertical recursion with pure NumPy and with matching clocks and known laws. After the follow-up is also available, run `python -m figures.crowding` for both figures.
