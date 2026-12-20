# C3b · The sign carried from local history into space

[Design](../../research/design/C-bridge.md) · [branching reference](../../docs/theory/branching.md) · [B4a motivating comparison](../evolution/README.md). Reproduce with `OPENBLAS_NUM_THREADS=1 python -m experiments.bridge --workers 4`.

Each of 64 independent pairs of libraries contains 256 new local histories per arm (32,768 histories in total). Within each library, sparse spatial runs use 64 spatial seeds per setting for 65,536 runs overall. The same finite library can be drawn repeatedly. The reported errors treat the library pair, with its nested spatial runs, as the unit. Results target these finite-library procedures. They do not remove uncertainty in the model.

## Main result

Probability of reaching depth 10 at least once. Each point below is one **percentage point**. Contrasts subtract disabled from access. Intervals use Student-t with 63 degrees of freedom and a two-sided Bonferroni adjustment over all eight rows. This treatment of Monte Carlo errors is approximate.

| Law | Attempts | Neighbors | Access % | Disabled % | Difference in points (simultaneous 95%) |
|---|---|---:|---:|---:|---:|
| Time active | Fixed rate | 4 | 1.64 | 5.08 | −3.44 [−4.56, −2.32] |
| Time active | Fixed rate | 24 | 5.57 | 13.13 | −7.57 [−9.81, −5.32] |
| Occupied fraction | Fixed rate | 4 | 5.98 | 1.44 | +4.54 [3.35, 5.73] |
| Occupied fraction | Fixed rate | 24 | 15.43 | 3.54 | +11.89 [10.02, 13.76] |
| Time active | Matched mean | 4 | 4.52 | 4.79 | −0.27 [−1.53, 0.99] |
| Time active | Matched mean | 24 | 13.99 | 12.77 | +1.22 [−0.58, 3.02] |
| Occupied fraction | Matched mean | 4 | 4.44 | 5.00 | −0.56 [−2.03, 0.91] |
| Occupied fraction | Matched mean | 24 | 12.70 | 12.16 | +0.54 [−1.41, 2.49] |

The motivating B4a cell was chosen for a large opposing movement in local persistence and occupied fraction. Fixed rates were deliberately set to put the two episode laws on opposite sides of the mean-one threshold in the potential tree. Independent local samples retained the differences. Time-active exposure gave mean attempts 0.926 and 1.107 for access and disabled, respectively. Occupancy weighting gave 1.149 and 0.880. A reversal of **potential** attempts is therefore expected. The spatial question is whether this ordering holds for actual reach in the presence of repeated destinations and exclusion. It does for these parameter choices. Matching each library's expected attempts to 1.10 by changing its rate greatly reduces the differences. The four matched intervals include zero and do not establish equivalence.

The tree calculation gives mean probabilities across libraries of reaching depth ten of 7.57% vs 17.69% for time and 19.17% vs 5.18% for load at fixed rates. Finite results are smaller. For instance, in the latter access case, if one has four candidate targets the average number of completed-or-ongoing episodes through year 4,800 is 7.46. There are 2.16 busy refusals per run. These are temporal generations of activity. A chain can return to the same two locations again and again. See the separate analysis of timing in [C3c](../return/README.md).

## Limits and output dictionary

[Libraries](libraries.csv) contains primary reach and ancillary metrics per 64-world block. [Contrasts](contrasts.csv) contains their paired means and Monte Carlo standard errors, as fractions where relevant. **tree_survival** is an exact fresh-target probability conditional on a library, averaged *after* solving the fixed point. Occasionally the conditional library mean exceeded one despite a grand mean below one. **reach** is a binary event averaged over spatial runs. **depth10** instead averages the number of births exactly at depth ten. **active** indicates at least one active episode at the endpoint, ignoring unresolved flights. **forced_end** counts observed cap endings. Other spatial totals are averages per run. In this lattice every sender has at least one target, so each attempt leads to an acceptance, a busy refusal or a flight still in progress.

All ages after 360 are removed by design. There is no empirical year assigned to local renewal and no calibrated law for mobility. A new site is an independent draw from an initial condition distribution. The response of a descendant is not inherited from its parent. The 17 × 17 lattice, earliest-target cap and absence of immigration are experiment-specific. Reproduction in the potential tree does not imply indefinite survival on the finite lattice.
