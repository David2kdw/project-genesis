# H3d · A window of high activity at intermediate capacities

[Question](../../research/design/H-regular.md) · [Design](../../research/design/H-regular-test.md) · [Analysis](../../docs/theory/regular.md) · [Relabeling follow-up](../relabel/README.md)

![Uniform and biased starts](../../figures/png/regular.png)

All 36 labels interpret marks in the same way, each reading 33 other labels. The two connected graphs have identical degree, diameter and edge count. The two exact uniform starts give **identical deterministic activity histories** at all dates. These histories fall to zero. In squares alone there are initial compositions that instead preserve activity, and nine directions of growing contrast between two competing pairs per block. We find a large difference between the finite populations from identical uniform starts. The comparison is for two deliberately selected networks.

## High fraction

A history qualifies at date 1,536 if at least .15 of all positions are active then. All independent draws are included, even if activity hit zero early. The main runs comprise 15 capacities × (1,024 squares + 512 triples) = 23,040 histories, plus 8,192 initial-bias tests. Each was followed to date 2,048 or equivalent absorption, with a separate record of exact first passages below .15 and to zero.

* In **triples**, no history was still active at the primary date at any capacity, including the four tilted arms. The pointwise 95% Wilson interval for 0/512 has upper end .00745. Zero observations give no proof of impossibility.
* In **squares**, starting uniformly, 974/1,024 qualified at the specified intermediate capacity K = 144,000 (.9512, Wilson interval .9362 to .9628). The prespecified low and high comparisons at 2,880 and 36,864,000 gave 0/1,024 apiece (upper end .00374). Thus the primary network difference at 144,000 and each of the two capacity gaps is .9512 with plug-in simulation SE .00674. The highest observed rate in this grid was 981/1,024 at K = 72,000. Selecting that point is exploratory. No optimum was established.
* Changes in the **date** of the tilt matter. At K = 1,152,000 a .05 present tilt gave 506/512 high versus 87/512 for a .05 tilt of the previous layer, 223/512 for a .02 present tilt and 181/1,024 for uniform. At the largest capacity the corresponding counts were 512, 0, 0 and 0. Each change leaves the expected initial per-encounter visibility at 11/12 by regularity. Only the present cohort carries its composition forward directly. This comparison matches the initial expected exposure, without claiming identical full transition laws.

See [all primary results](primary.csv) and [direct comparisons](contrasts.csv). Figure error bars give pointwise Wilson intervals. Plug-in SEs at the extremes are zero, so use counts or intervals for these rows. No multiplicity correction or population estimate of alien histories is intended.

## Why the two sides differ

The deterministic equilibrium threshold for fixed exposure is .921409. A surviving clique of 13 is necessary for a positive **limiting deterministic equilibrium** of the remaining network. Neither instantaneous exposure nor clique size decides the future of an observed finite history.

| K | Date | Alive / 1,024 | Still have clique ≥13 | Exposure ≥.921409 (unrounded cut) | Mean exposure given alive | High |
|---:|---:|---:|---:|---:|---:|---:|
| 2,880 | 120 | 1,024 | 1,008 | 11 | .90408 | 1,003 |
| 2,880 | 400 | 661 | 57 | 1 | .60085 | 109 |
| 144,000 | 400 | 1,024 | 1,024 | 814 | .92348 | 1,024 |
| 144,000 | 620 | 1,024 | 1,024 | 1,022 | .93343 | 1,003 |
| 36,864,000 | 400 | 1,024 | 1,024 | 0 | .91671 | 1,024 |
| 36,864,000 | 620 | 1,024 | 1,024 | 0 | .91692 | 0 |

All rows use the uniform square preparation. At the smallest K and date 120, the average positive pair contribution +.01806 is outweighed by −.01416 from unequal blocks and −.01649 from unequal members within pairs. At date 400, 61 histories still qualify with cliques smaller than 13. At the largest K the uniformly balanced decline is scarcely perturbed until too late. At the intermediate size and date 400 a positive contribution +.00789 dominates −.00061 and −.00048. This temporal association motivates the [separate intervention](../../research/design/H-relabel.md). The algebra of current exposures and the trajectory of the natural process do not by themselves identify the effects of a reassignment.

## Forecast check

The [linear and nonlinear forecasts](forecast.csv) were frozen before inspecting the long histories. Their assumptions and the two-group cut calculation are [documented](../../docs/theory/regular.md). The [two-group certificate](certificate.csv) concerns deterministic paths only. Across all 15 uniform squares cells, the mean absolute errors for the high fraction were .1996 for the linear forecast and .1542 for the nine-bias approximation. On the specified ten cells with K ≥ 144,000 they were .0787 and .0165. The latter still overpredicted at K = 288,000 by .06189 (combined SE .01208). At K = 2,880 the forecasts were 1.000 to three decimals and .9775, both grossly wrong. Both suppress uncontrolled loss of block and member balance. In triples a zero linear forecast and a maximum absolute nonlinear error .00586 mostly reflect a floor effect. See [scores by cell and date](scores.csv) and [averages](quality.csv).

## Evidence and reproduction

The [sampler](../../experiments/regular.cpp) assigns old marks between blocks before resolving internal matches, integrating out labels read identically from other blocks. It then samples viable tickets by label, exact uniform occupancy and a uniform subset of winners. A test enumerates a five-position law with four labels. The [first check](audit.csv) against leading conditional variances and means at K = 144,000 had 3/30 absolute deviations above 1.96 simulation SEs, maximum 2.714. We retained these, [specified a repeat](../../research/design/H-regular-audit.md) and ran [131,072 new draws per implementation and graph](audit_repeat.csv). Maximum absolute deviation was 1.794 across those 30 checks. These correlated comparisons are diagnostics.

~~~sh
export OPENBLAS_NUM_THREADS=1
python -m experiments.regular_audit
python -m experiments.regular_check --workers 4
python -m experiments.regular_forecast --workers 3
python -m experiments.regular_proof
python -m experiments.regular_sample --workers 4
python -m experiments.regular_score
python -m figures.regular
python -m unittest tests.test_regular
~~~

[Configuration](../../configs/regular.json), [preparations](../../experiments/regular_plan.py), [coefficients](../../configs/provision.json), [two-group paths](profiles.csv), [equivalent bias](seed.csv). Sampling writes the two full label layers to ignored runs/regular files consumed by the scoring step. The committed **paths.npz** contains ordered replicate arrays per graph_K_tilt with suffixes _raw (time, previous, current, pairs, visible, viable and active, for each scheduled date), _labels (post-update counts at five dates), _events (strict low and zero dates, −1 if right censored). Metadata arrays name fields and dates. In [census.csv](census.csv) the active, clique and surviving label means include extinct runs. Pairs, matched and viable are per capacity for the update ending at that date. Exposure and its three terms, Q, potential, concentration and contrast diagnostics describe the **next** encounter given both post-update layers, averaged only over the alive count. Exceed counts refer to this same subset. Imbalance is six times the Euclidean norm of the positive coordinates and can exceed one away from the equal-block slice. High and never-low are separate counts.
