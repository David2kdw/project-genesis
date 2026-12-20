# H3a · Prepared access experiments

[Question and interventions](../../research/design/H-shuffle.md) · [fixed design](../../research/design/H-provision.md) · [equations and comparison theorem](../../docs/theory/provision.md) · [analytic cases](../../docs/theory/provision-cases.md) · [exact counts and parameters](../../configs/provision.json)

A label is a distinct uninterrupted complete origin in these examples. The users operate at uniformly chosen sites. One update writes new marks, tests each user's input, offers viable tickets once to random sites, retains one per visited site and copies the successful labels. No priority, replenishment or change of roles. The two input layers initially have exactly the same counts. All simulations are synthetic. K is capacity, measured in sites. Neither the unit nor the duration of a step has an astronomical calibration.

## Endpoints

110,592 independent histories over 63 preparations including controls and sizes. Each entry below compares the two rates of reaching at least .15 activity at update 1,024. The denominator is 2,048 per arm except for the across-only case with 512 per arm. Raw entries are **first count / second count**. The three sizes are the base, 16 times the base and 256 times the base.

| Case | Comparison | Base K | At base | ×16 | ×256 |
|---|---|---:|---:|---:|---:|
| Four aligned origins | open vs own | 2,000 | 2,048 / 0 | 2,048 / 0 | 2,048 / 0 |
| Two different offsets | open vs own | 2,000 | 939 / 1,024 | 583 / 1,127 | 56 / 1,406 |
| Majority | own vs shuffled | 1,875 | 2,048 / 992 | 2,048 / 252 | 2,048 / 1 |
| Twenty origins | across vs shuffled | 1,520 | 0 / 0 | 512 / 4 | 512 / 4 |
| Directed transmission | original vs shuffled | 2,000 | 66 / 1,352 | 0 / 2,047 | 0 / 2,048 |

The two-offset case adds K = 8,192,000. At that size 0/2,048 were high with open access and 1,994/2,048 with own access. The observed difference changed from −.0415 (estimated MCSE .0156) at the base size to −.9736 (.0035). Distinct initial shares and densities also differ across cases. These are within-case intervention contrasts, not an estimate of a pure effect of changing one offset across cases.

![Prepared contrasts and changes in composition](../../figures/png/provision.png)

A and B compare two independent ensembles at the final date. Error bars are ±1.96 estimated Monte Carlo standard errors, often smaller than the markers. Markers in B are slightly separated horizontally for visibility. Bases are in parentheses. C shows intermediate and final censuses in one ensemble on a logarithmic time axis. Every point includes extinct histories. Lines only connect observations. A reported MCSE of zero at a boundary does not imply certainty. For example with zero hits in 512 independent trials, a one-sided 95% binomial upper limit is about .00583.

**Assignment.** In B, filtering followed by permutation preserves the joint distribution of the first update's aggregate transmission, operation and occupancy counts at the same state. It does not preserve the composition of the next population. In the majority case the original rule concentrates occupancy in a single label. Under across-only access, at both larger sizes, all 20 labels remained present in every direct history. Uniform thinning matched to the initial mean is a weaker control. With own-only access at base K, 992 of the shuffled histories were high, all retaining just one label. None of the uniform-thinning histories were high. Thinning continues to waste a fraction of readings after a label has become universal. The shuffled own filter then permits every encounter with the remaining label. This difference was much smaller at large K. In the asymmetric case the direction of the comparison reverses as predicted by the construction.

**A finite failure.** The twenty-origin deterministic solution stays active under across-only assignment. At K = 1,520 all 512 direct histories were still high at date 60, when only 18 retained every label. By date 200 the mean number of labels had fallen to 10.92 and 339/512 were high. At 500 none was high and 460 were extinct. At 1,024 all were extinct. Under unrestricted access at the same size, by contrast, all were high and the mean number of surviving labels was only 2.89. The effect of losing labels depends on the filter. The observed sequencing motivated the [follow-up](../../research/design/H-diversity.md). It does not establish a direction of causation. In every finite arm extinction remains possible after the last observation.

## Archive and reproduction

Run from the repository root, after installing the common numerical dependencies and C++ toolchain.

~~~sh
python -m experiments.provision_proof
python -m experiments.provision_plan
OPENBLAS_NUM_THREADS=1 python -m experiments.provision_sample --workers 4
python -m experiments.provision_score
python -m figures.provision
python -m unittest tests.test_provision
~~~

* [certificate.csv](certificate.csv) contains strict analytic margins with outward rounding. [profiles.csv](profiles.csv) contains deterministic trajectories, first-label share, effective exposure and, where applicable, the delay-adjusted potential.
* [census.csv](census.csv) includes all scheduled times. Columns through retained are counts, probabilities, means or sampling errors. The first-label mass uses units of capacity, the share and concentration columns ending in "alive" condition on positive activity, and concentration is the sum of squared shares. A blank denotes an empty conditioning set. Columns from prior_active through viable are one-step input or operation means divided by capacity. Foreign exposures refer to the **filtering** stage before any shuffle. Exposures, advantage, work and visits are cumulative per capacity. Advantage is the conditional expected increment from visible marks relative to blank inputs, work includes the baseline reading cost, both in operation units before ticket reliability and collisions.
* [contrasts.csv](contrasts.csv) gives all planned differences. [endpoints.npz](endpoints.npz) stores final active counts per label as integer matrices (history, label) keyed by case, arm and K. Raw intermediate samples in runs/provision are regenerated by the sampling command. Each block of 32 histories has a named random stream. See the [independent site enumeration](../../experiments/provision_reference.py) and [checks](../../tests/test_provision.py).
