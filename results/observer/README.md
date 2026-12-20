# C4f–g · One observer behind common routes

[Analysis](../../docs/theory/routes.md) · [Cartin and CNS5 sources](../../literature/notes/sky.md) · [plan](../../research/design/C-nullroutes.md) · [follow-up](../../research/design/C-scarce.md)

**A hypothetical sensitivity experiment.** The data in this calculation are positions. No counts of extraterrestrial visits, occupied worlds, habitability or detectable activity were measured. All probabilities of reach and hypothetical marks are stipulated.

![Panel A shows the primary simultaneous DKW envelope for the shared null and the private bounds. Panel B uses the follow-up binomial grid for both models, offset slightly in range for readability. Each vertical interval brackets an upper endpoint. Both panels use three attempts on average and an ideal receiver.](../../figures/png/routes.png)

Panel A shows the primary simultaneous DKW envelope for the shared null and the private bounds. Panel B uses the follow-up binomial grid for both models, offset slightly in range for readability. Each vertical interval brackets an upper endpoint. Both panels use three attempts on average and an ideal receiver.

## 1. Rechecking a published illustration

[arithmetic.csv](arithmetic.csv) and [fit.csv](fit.csv) implement the formulas of Cartin, arXiv:1501.05904v1 (Ca15), not its raw simulations. Multiply the three amplitudes (2074,1598,1575) at p=1 by the corresponding weights (.0232,.309,.0174) and sum. With \(x=f_\ell f_S\) the expected count is \(569.3038 x\).

| Rule or illustrative law | x | Expected count | Chance of zero under independent Bernoulli interpretation |
|---|---:|---:|---:|
| Ca15 text at 7 pc, rounded | .001710 | .9735 | .37767 |
| Eq. 4 equality with the Table II fit | .001757 | 1 | .36779 |
| Independent Bernoulli .05 inversion | .005258 | 2.9936 | .05000 |
| Poisson .05 inversion | .005262 | 2.9957 | .04989 |

The first two are limits motivated by expecting fewer than one visitor. The next two illustrate explicit sampling assumptions. We treat each fitted amplitude as a literal count of exposed systems with a Bernoulli mark of probability x times its printed weight, solely for this comparison. In this independent example even an expectation of one would often produce zero evidence. The Poisson column of the CSV evaluates \(\exp(-569.3038x)\). No claim that any of these is an empirically defensible approximation to a record of visits.

The fit itself deserves care.

- At p=1 it gives 5,247 reachable systems for **every** D in [3,7] pc. Ca14 Fig. 4 reports 2,111 and 5,138 at 3 and 4 pc from 5,481 systems. Including or excluding the receiver cannot account for the former discrepancy. The text of Ca15 gives approximately one in 585 at 7 pc, not the reciprocal 569.3 computed from the fit. Underlying simulation data or further calculation details could explain the difference. We did not obtain the original star lists or the original percolation trials.
- The fitted exponents have minima at D≈5.854, 5.772 and 5.875 pc. At fixed \(0<p<1\) all fitted counts therefore fall between 6 and 7 pc. At p=.5 the total falls from 1,555.79 to 1,071.60. In the independent fixed-p site coupling with a fixed vertex set, increasing D can only **add** edges. Do not use this fit to infer a physical decline. A true decrease requires a change in assumptions, e.g. [sharing a fixed effort budget over more destinations](../../docs/theory/dilution.md).

## 2. Comparison on a different inventory

[solar.csv](solar.csv) compares connected components with values from Ca10 (arXiv:1104.4012v1 Table I) and Ca14 (arXiv:1404.0204v1 Fig. 4). Restore the Sun at the origin. Count it in component sizes. Use the [corrected VizieR CNS5](../../literature/notes/sky.md) nominal positions at ≤15 pc for all 1,284 objects individually, a 1,139-object primary/single proxy, or 1,161 equal-weight centroids linked at .1 pc. Ca10 used 688 other systems, with different inclusion decisions. Ca14 used a 40 pc boundary. The counts belong to different populations.

| D (pc) | Ca10 largest / Solar | Modern 15 pc centroids, largest / Solar | Same internal Solar membership allowing routes out to 25 pc |
|---:|---:|---:|---:|
| 2.0 | 75 / 5 | 162 / 102 | 102 |
| 2.2 | 153 / 5 | 890 / 890 | 1,007 |
| 2.4 | 399 / 399 | 1,051 / 1,051 | 1,125 |
| 2.6 | 476 / 476 | 1,144 / 1,144 | 1,159 |
| 2.8 | 562 / 562 | 1,153 / 1,153 | 1,162 |

The sharp reach differences already appear under all three modern representations. For this boundary test only, group the inside and outside separately to keep all internal locations fixed. Including the Sun yields 5,180 vertices compared with 5,179 when grouping the 25 pc volume jointly (used below). At 2.3 pc internal Solar membership grows from 958 to 1,095 if routes can leave the inner volume. This 137-object difference isolates the boundary treatment on a fixed sample.

[geodesic.csv](geodesic.csv) uses minimum total Euclidean leg length divided by direct distance. Follow the same non-origin destinations accessible at 2.3 pc within each representation. Ca10 Table II reports means 2.885, 1.665, 1.305 for 257 targets at 2.3, 2.6, 2.9 pc. The modern centroid calculation gives 2.062, 1.590, 1.309 over 957 targets. Maxima are 6.23, 5.51, 2.07 vs Ca10's 8.97, 3.48, 2.25. Allowing the exterior changes the first mean to 2.051. A similar mean at 2.9 pc does not imply the same accessible set or any optimal range.

## 3. Same mean, different consequences of an ideal zero

The grid uses 5,178 other centroids inside 25 pc with a fixed, open Solar receiver. Each private-map donor has exactly the same probability of reaching the receiver as in the corresponding shared-map model. The marks of different donors are independent in both. The parameter f in this experiment is a probability per candidate. It is **different** from x in §1.

[limits.csv](limits.csv) contains all 112 settings including 14 deterministic full-availability controls. The primary analysis fixes the probability a of isolation analytically. It estimates expected exposure μ from the positive conditional histogram. Here is the entire directed split-attempt series at mean budget m=3. Square brackets in this section denote uncertainty due to finite map samples and, for the private bound, variation allowed by unknown individual marginals. They are simultaneous at 99% over the grid under the Monte Carlo model. The hypothetical zero is inverted separately at .05.

| D (pc) | a | Estimated μ | Shared U [lower, upper] | Private U bounds |
|---:|---:|---:|---:|---:|
| 2.0 | .04979 | 9.2 | .9933 [.9864, .9956] | [.243, .361] |
| 2.3 | .05322 | 115.4 | 1 [1, 1] | [.0153, .0292] |
| 2.5 | .05749 | 1,244.7 | 1 [1, 1] | [.00225, .00252] |
| 3.0 | .07624 | 4,052.1 | 1 [1, 1] | [.000723, .000754] |
| 3.5 | .07562 | 4,365.4 | 1 [1, 1] | [.000672, .000700] |
| 4.0 | .04888 | 4,553.1 | .8591 [.00139, .95454] | [.000649, .000670] |
| 5.0 | .02876 | 4,686.3 | .000864 [.000785, .10164] | [.000633, .000651] |

At 3.5 pc and \(f=.001\), both means are about 4.37 successful sources. The shared-map probability of zero is estimated at .0998 [.0832, .1164], compared with private bounds [.0116, .0138]. This yields opposite decisions at .05 under the different stipulated mechanisms. With a shared final barrier the chance of zero stays above .0756 even at \(f=1\). The primary private upper endpoint is below .000700. This is a high-contrast example selected *after* seeing the grid.

Across the grid, 49 shared endpoints are exactly 1. For the private endpoints, the primary upper bracket reaches 1 in 14 cases, and the lower bracket reaches 1 in only two. In 36 settings the ratio of shared lower bound to private upper bound exceeds 2. It exceeds 10 in 16 settings, 100 in 10 and 1,000 in four. These are counts of deliberately chosen tests, lacking any population interpretation. In the predesigned a=.1 stress series all shared endpoints equal 1, by construction. The independent upper bracket at 3.5 pc with bonds was .001029 or less. Deterministic full availability removes the difference entirely. The sign of the ordering was proved before reading off its magnitude.

## 4. A failed precision target and its repair

The primary interval at 4 pc, m=3 spans a factor of 687. A uniform CDF band can put too much mass near the receiver when rare small components matter. The [follow-up](../../research/design/C-scarce.md) computes the probabilities of K=1 and 2 without simulation. For this setting the values .0073018024 and .0019236113, together with \(a=.0488778396\), give [.85208, .91834] from geometry alone. They explain why a appears just below .05 and yet the shared upper endpoint can remain large. A large supply of remote origins cannot remove the chance of such small components.

[scarce.csv](scarce.csv) records a revised conditional point estimate and two **separate** simultaneous 99% simulation envelopes from the same draws. Rounding below is illustrative.

| D, mechanism | Primary U | Refined U | Refined DKW | Binomial grid |
|---|---:|---:|---:|---:|
| 4 pc, split m=3 | .85905 | .85252 | [.85208, .85854] | [.85219, .85321] |
| 5 pc, split m=3 | .000864 | .000874 | [.000863, .05606] | [.000812, .001064] |
| 2.5 pc, bonds p=.5 | .23370 | .22954 | [.15796, .35401] | [.20302, .26057] |
| 2.3 pc, sites p=.75 | .05988 | .05216 | [.01251, .13041] | [.03140, .07841] |

Of the 49 stochastic settings with a < .05 the median upper-to-lower ratio is 1.144 in the primary analysis, 1.141 with two more exact masses and DKW, and 1.270 for the binomial grid. The maxima are 687, 64.94 and 2.50. The binomial procedure helps with the weakest cases but gives coarser resolution in many ordinary cases. The exact-mass calculation by itself gives ratios above 10 in 43 of those 49 settings. It seldom determines low endpoints.

For the original histograms the largest absolute standardized deviations from theory for K=0,1,2 respectively were 2.39, 2.37, 3.46, across 73, 67, 64 cases where both expected cell counts exceed or equal 10. The K=2 outlier occurred at 2 pc, bond setting a=.1. [Independent check](near_check.csv) enumerated all \(2^{14}\) undirected masks in the 10-vertex, three-hop ball, weighting them by their probabilities. The exact K=2 probability .14696514 agrees with the rooted-set formula. The original 2,251 among 16,384 maps had a two-sided binomial p-value .000510, selected after many comparisons (Bonferroni across 204 diagnostics gives about .104). A fresh 1,048,576 eager masks, synchronous updates and PCG64 gave 154,469, or +1.01 standard deviations. No discrepancy was discarded. The two sampling algorithms also check somewhat different failure modes.

## Reproduction and data dictionary

From the repository root, Python 3.11+ with NumPy and SciPy. These commands work offline on the archived count summaries.

    python -m experiments.cartin
    python -m experiments.limits
    python -m experiments.scarce
    python -m unittest tests.test_cartin tests.test_routes

With the optional [verified CNS5 data](../sky/README.md) and C++17, rerun the acquisition-dependent calculations first, then the inversions. No object-level data are stored in these tables.

    python -m experiments.cartin --geometry
    python -m experiments.observer --workers 4
    python -m experiments.limits
    python -m experiments.scarce --measure
    python -m experiments.near_check

- [runs.csv](runs.csv) indexes the row order in [sizes.npz](sizes.npz) by seed. The histogram columns are K=0,...,5,178. Each stochastic row uses 16,384 independent map draws in the simulation model (1,605,632 total), plus one value per deterministic row. Degree is the number of immediate neighbors and in_weight sums their reciprocal degrees. The compiled sampler uses the high 53 bits of mt19937_64. Continuous thresholds are implemented to this finite precision.
- [curves.csv](curves.csv) has fixed f values plus evaluation at the fitted mean-one and Poisson cutoffs. Some extremely small products underflow to zero. [limits.csv](limits.csv) uses U for shared, UP for private, moment for the shared relaxation using only cap, atom and mean. The MCSE is conditional on positive count sample size. The factor lower bound includes the known ordering. Isolation probabilities in the primary analysis are taken from the CSV rounded to the export precision.
- [local.csv](local.csv) fixes the three small-count masses using unrounded input parameters. [scarce.csv](scarce.csv) joins by seed. Local limits use only these masses and the geometry cap. DKW and binomial columns use the remaining tail sample. Independent model bounds from the coarser binomial grid are included as pbin. No combined coverage claim.

[Growing the number of candidates](../treezero/README.md) tests whether the problem vanishes in a large system.
