# F1–3 · How a reader comes to use a vanished writer's marks

[Census model](../../docs/theory/conventions.md) · [Typical and mean](../../docs/theory/convention-life.md) · [Forecast derivation](../../docs/theory/formation.md) · [Sources](../../literature/notes/conventions.md)

Each one-use controller responds to a local symbol left on a physical stream and writes a fresh one. Its writing and reading offsets can change independently. A valid mark with matching offset gives a better chance to extract work from a specified time correlation. There is no bonus for a popular offset, no preassigned meaning of “positive”, and no requirement that a copy return home. Each operating site gets a fixed external allowance, plus or minus the work of a single thermal encounter. An allowance unit pays for an attempt, two for two attempts. Successful tickets can reserve one place at the source with probability λ if any are available. Other tickets are mixed and matched to free places without replacement. The law already provides a reversible family of maps, timing, supply, copying and an efficient allocator. These are experiments in the consequences of that substrate.

Default p=.95 for an unchanged input, x=.65 for the high setting, R=.8 bath replacement, γ=.95 viable attempt, μ=.003 per-sign change. K sites, initially occupied with independent fair signs and no informative mark. The discrete clock counts complete controller replacements. **Entry** requires full occupancy and at least 90% of K sites with the same triple (current writer, reader, previous writer), either 000 or 111. This is a strict cross-sectional indicator. Loss of entry, loss of agreement and disappearance of all activity are different events.

## One law, several summaries

![Sensitivity of a balanced trajectory and the rise of public match rates](../../figures/png/coordination.png)

**A.** At λ=.60 an exactly balanced mixture thins indefinitely, whereas giving each independent founder sign mean 10⁻⁶ leads to a rare-return witness, bottoming at .183917 of capacity at t=467 and filling at t=580. This is a **deterministic** example chosen after exploration. It does not describe the typical path at a named finite size. The [symmetric spectrum](symmetric.csv) gives the dilute factor .9980246 and the balanced threshold .6073238275. **growth** and **full_check** come from the four even moments and the full twelve-type dilute matrix. For supercritical rows **c** is a self-consistent fraction accepting pooled tickets at a full balanced fixed point. **odd_radius** is the spectral radius transverse to the balanced solution at that full point when **at_full** is one, otherwise at zero density. **amplification60** measures transient growth of the writer response to a joint founder bias. [Biased trajectories](biased.csv) record both the reduced and full implementation comparison.

For the **unbiased** finite launch law at λ=.60, a proof gives typical lifetime \(\log K/|\log .9980246\ldots|\) up to a factor tending to one, while the unconditional mean grows exponentially in K. A specified rare opening costs less in probability than the subsequent guaranteed duration gains in expectation. See the [integer enclosure](certificate.csv) and [rational inward margins](inward.csv). This conclusion is not obtained from sample averages. At accessible sizes the asymptotic regimes need not be visible. A uniform sample over occupied times is extremely different from sampling initial states.

**B.** Independent 512-history panel, λ=.57 and K=4096. Blue counts actual matches above a fair-offset baseline, normalized by K and assigning zero to blanks. Purple samples a current reader and an independent preceding writer from their respective populations, subtracting chance and weighting by current occupancy. These are expected excess matches per site. At t=10 the means are about .0866 and .0007. At 100 they are .0928 and .0875. Shading is ±1.96 world-level standard errors for each metric separately. Matching takes no account of delivery costs and neither statistic requires distinct ancestry. These diagnostics are tabulated in [snapshots](snapshots.csv), including time, live fraction, density, concordant fraction, validity, marginal bias and expected work normalized by K. Interpolation between measured times is visual only.

## Finite-size first entry

[First-passage design](../../research/design/F-capacity.md) · [Configuration](../../configs/conventions.json) · [Primary](entry.csv) · [Controls](limits.csv) · [Horizon](horizons.csv)

![Entry at intermediate sizes and a forecast that fails at small sizes](../../figures/png/formation.png)

**A.** Selected rows of 96 combinations, 2048 histories each. Bands are pointwise 95% Wilson intervals. At λ=.57, the fractions before or at 1200 renewals at K=16, 256, 4096 and 65536 are 1281/2048, 1714/2048, 1226/2048 and 117/2048. At K=16 all 767 nonentrants had already disappeared. At 67,108,864 all 2048 had neither entered nor emptied. A finite deadline cannot decide these latter outcomes.

A substantial interior peak requires two changes of at least .10 across three increasing capacities. Five of eight λ rows meet this empirical test. Four (.57, .58, .585, .59) do so even allowing for the simultaneous Hoeffding bands (±.04489, 95% family coverage over the 96 cells). See [peaks](peaks.csv). Among all triples the table gives the one maximizing the smaller change, with ties resolved in loop order. No peak is claimed from changes below threshold. The grid does not establish the globally optimal size or a continuous shape. In four additional λ controls (512 each), no reservation gave entry in 43/512 at K=16 and zero observed at larger tested sizes. At λ=1 pooled excess tickets can still carry an offset to a different site. Entry occurred in 503/512 at 16 and all 512 at each larger tested size.

**B.** The [prerecorded forecast](forecast.csv) uses random deviations from the symmetric trajectory projected onto a common initial bias at t=60. It forecasts a decreasing probability for any single λ and hence cannot explain the interior peaks. At K=4096 in the displayed row it gives .6071 against .5986 observed, where using initial variation alone gives .2278. At K=16 in the same row it predicts .9744 against .6255, the largest absolute miss on the main grid. The [errors table](errors.csv) reports forecast minus measured. Simulated points have pointwise 95% Wilson intervals. The probability scale was set before these samples.

| Mean absolute error | All 96 | Four central rows, 48 cells | K≥1024, 72 cells, post hoc |
|---|---:|---:|---:|
| Founder randomness alone | .10284 | .12374 | .07667 |
| Drop conditional pairing noise | .04391 | .04994 | .00541 |
| Full, t=60 | .04402 | .04992 | .00509 |

Errors are weighted equally by grid cell. Dropping a real source of noise slightly **improved** the score on the full grid. The smaller absolute errors at larger K include many nearly certain outcomes. On the 17 post hoc K≥1024 cells where the full forecast lies between .1 and .9 its mean absolute miss was .01259. [All scores](scores.csv) retain the preselected projection times 15, 30, 60, 90 and 120. [Linear decomposition](linear.csv) gives the founder, ticket and assignment components.

## Deadlines and loss

[Follow-up design](../../research/design/F-deadlines.md) · [Prior loss versus undecided](deadlines.csv) · [After first entry](later.csv)

The separate 512-launch panels at a fixed 1200-step horizon had identical counts for ever satisfying the three rules (1,.90), (.75,.70), (1,.97), across 30 settings. These are pairs of minimum occupancy and minimum same-triple fraction. The times need not agree. Requiring that a criterion be **sustained** changes the picture substantially. At K=64 all entrants left the main criterion at least once in every panel. None emptied by 1200. At K=256, λ=.57, 15/417 left, all 15 later returned, and none lost full occupancy.

Follow-up after seeing the primary results used fresh launches. With λ=.57 and K=67,108,864, again all 1024 at risk at 1200, then all extinct before entry by 3000. None of the 24 longer groups had any undecided histories after 12,000. At λ=.57 and K=4096 the primary .5986 and secondary .6582 prompted an additional sample of 8192, which gave .6127. The family of 25 cells × six time limits × two one-sided bounds uses Hoeffding inequalities with a Bonferroni correction. Across K=16,256,65536 for λ=.57 the longer sample gives .6406, .8193 and .0488. The two empirical differences meet .10 but the conservative lower bound on the smaller is only .0484. In the longer series .58, .585 and .59 retain a peak of at least .10 in both directions under those bounds.

Separate small-capacity samples followed 1024 launches to extinction or 12,000, with a fixed 1000-step checkpoint after entry. At λ=.57, K=16, 666 entered, all left the criterion and returned at least once, 312 ultimately emptied by 12,000. At 1000 after first entry 620/666 were active and 525/666 met the criterion. At K=64, 782 entered, all left the rule, all 782 remained active through 12,000. At 1000 after first entry 765 still or again met it. In the two tested rates no staggered checkpoint remained ambiguous, counting extinction before it as known absence.

## Transfer beyond the original grid

[Design and amendment](../../research/design/F-transfer.md) · [Frozen predictions](transfer_design.csv) · [Measurements](transfer.csv) · [Scores](transfer_scores.csv)

![Differences between measured and projected entry probability for new model settings](../../figures/png/transfer.png)

A difficult test deliberately chose λ **from deterministic predictions alone** to give predicted entry probability .5 at K=65,536, then transferred to two other capacities without adjustment. The displayed forecasts are the same across rows to the stated precision, with small numerical differences due to bisection. Dots and bars are measured minus forecast in percentage points with pointwise Wilson intervals on the measured rate. Shading marks ±5 percentage points. Use separate 4096-launch samples in each cell. Reference results are scored separately from the ten new laws with a crossing.

- At K=65,536 the ten measured fractions range from .49316 to .58398, with mean absolute error .02571. Two miss the nominal target by more than .05 (x=.76, R=.4), none by more than .10. The miss at x=.76 is .08398, exceeding .05 even allowing for a .02980 simultaneous sampling margin (36 cells). Its 1704 nonentrants were **all still at risk** at 1200. At the two outer capacities mean absolute errors are .00833 and .00523. Across all 30 cells the full score is .01309 versus .20101 using founders only.
- At the ten midpoints projecting later at t=120 gives mean error in absolute value .01081. On the initial 96 cells doing this was worse (.04950) than the specified t=60 (.04402). These are sensitivity results. Re-selecting the best time for each application would be an additional fit.
- At μ=.02 there was no crossing with a valid quantitative forecast. At the prescribed near-critical boundary no history in any of the three sets entered or emptied by 1200. The first deterministic scan also exposed five invalid sparse trial locations at that change rate, eleven at x=.76 and two at γ=.91. The letters x in **coarse_pattern** mark impossible common biases. The cases x=.76, R=1 and γ=.91 each had a separate yes-to-no transition at low reservation before their first valid no-to-yes crossing. Extrapolation from nearly empty populations can give deceptive signals.
- “Transfer” here means a change of parameters **within the same mechanism**. The criterion, external input and time window are fixed. Confidence bands describe Monte Carlo uncertainty, excluding model error, threshold search error and selection of this particular family.

## Validation and rebuild

- [Tiny chains](tiny.csv) use exact enumeration of possible ticket outcomes, labeled placements and changes of sign with matrices evaluated in doubles. K=1,2,3 give 13,91,455 census states including empty. Mean times from fundamental matrices are 7.01150, 17.35148 and 32.93176. The independent count simulations of 100,000 launches each gave 7.04606, 17.38533 and 33.09911, with no administrative censoring at 1300. Maximum absolute standardized mean discrepancy 1.09 or less.
- [Assignments](assignments.csv) compare 24,000 site-level and 250,000 count draws, each per initial census, for three explicit three-site cases with change probability .07. Across all 235 case-specific reachable outcomes the total variation distances are below .018 and .0052 respectively **within each case**. No unreachable outcome observed. The label on each child is \(6w+3r+k\), sorted and joined with dots. A blank has k=2.
- [Noise](noise.csv) checks early covariance using 16,384 histories each at λ=.50, .57, .59 with \(K=2^{24}\). Across 84 second moments and times, standardized deviations were at most 2.60. These checks share trajectories across times and metrics. They are neither independent tests nor proof of the long-time forecast.

Run at repository root. The fast kernel requires a C++17 compiler, Python headers and NumPy's distributed static random and math libraries (Linux). It calls NumPy's binomial and hypergeometric routines with the PCG64 state. No K-sized allocation is needed for these count runs. Inspect the individual [site engine](../../genesis/marks.py) for actual inputs and allocations. The fixed schedules at 1200 and 12000 are right censored, even where the tables include the count at the last step.

~~~sh
export OPENBLAS_NUM_THREADS=1
python -m experiments.convention_bound
python -m experiments.formation --workers 4
python -m experiments.convention_check --workers 3
python -m experiments.establish --workers 4
python -m experiments.convention_time --workers 4
python -m experiments.entry_score
python -m experiments.transfer_entry design --workers 4
python -m experiments.transfer_entry test --workers 4
python -m figures.conventions
python -m unittest tests.test_conventions tests.test_marks
~~~

A stream is keyed by the configuration seed, experiment, arm, parameters as encoded in each script and capacity. Independent scripts use different labels. **exact_local** is the round-trip decimal passed from the transfer design to the sampler. A different numerical library can affect a last bit in the design, cascading into stochastic changes. For direct replication of the frozen challenge, skip **design** and use the checked-in file. Do not concatenate results as if launches at different K or with different censoring designs were samples of the same parameter.
