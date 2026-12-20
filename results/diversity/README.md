# H3c · Dependence on fading diversity

[Original anomaly](../provision/) · [question](../../research/design/H-diversity.md) · [fixed corrections](../../research/design/H-repair.md) · [numerical specification](../../configs/diversity.json) · [theory](../../docs/theory/diversity.md)

## Two losses, one set of opportunities

In this system each of 20 compatible labels can initially receive marks from any other label but not its own. All labels exist on both initial dates, with one share .25 and 19 equal shares totaling .75, active density .35. Given successive shares p and q, write \(c=p^\top q\), with r labels present in q. Among current users paired to old writers, the mean fraction of eligible records is \(1-c\). Its loss relative to equal division over 20 is exactly
\[
          c - 1/20 = (1/r-1/20) + (c-1/r) = A+D .
\]
A measures change in the number of labels. D measures the residual including **lag** and can be negative. These are conditional expectations, not the fractions visible at every realized step. Recent loss of an active label leaves an old mark, so replacing r by the present count would change the treatment.

The [prespecified interventions](../../research/design/H-repair.md) share the actual first 60 updates of each history. Subsequent randomness is independent by arm. Across maintains the original rule. Richness adds A to visibility by revealing some records of the same label, capped at full access. Uneven adds D. Both adds their sum. A negative adjustment withholds a fraction of cross-label records. Uniform gives each encounter .95 access independent of label. Redistribute keeps the original filter while dividing the **resulting active count** as equally as possible among the survivors after each update. Open gives full access. None can restore a missing label. The changes in organization have no transport cost here.

## Activity over dates 61–1,024

7,168 independent prefix histories, seven continuations each, including zeros after extinction. The primary outcome is the mean fraction occupied over these 964 dates. Estimates in the first seven rows are ensemble averages. The final rows give paired differences with one estimated Monte Carlo standard error.

| Intervention or contrast | K = 1,520 (n = 4,096) | K = 3,040 (n = 2,048) | K = 6,080 (n = 1,024) |
|---|---:|---:|---:|
| Across only | .05412 | .14440 | .32646 |
| Richness, A | .13615 | .29380 | .34013 |
| Uneven, D | .09215 | .25169 | .35038 |
| Both | .35413 | .35983 | .36168 |
| Uniform | .35374 | .36001 | .36180 |
| Redistribute | .32326 | .35771 | .36185 |
| Open | .43877 | .44023 | .44098 |
| Richness − uneven | .04400 ± .00128 | .04211 ± .00179 | −.01025 ± .00033 |
| Both − across | .30001 ± .00046 | .21542 ± .00113 | .03522 ± .00056 |
| Both − richness − uneven + across | .17995 ± .00139 | −.04125 ± .00206 | −.00236 ± .00064 |

![Times of first loss, average density and remaining labels](../../figures/png/diversity.png)

A shows the fraction not yet observed at or below 12 labels or below .15 occupancy under the original rule. B gives marginal means with bars of ±1.96 MCSE. C includes extinction in label counts. All observation times refer to updates from the initial preparation.

**A change in the ordering.** Both corrections together outperformed either separately at all three sizes. Restoring access for the change in label count alone gave a larger mean benefit in the first two sizes but a smaller benefit in the largest. The interaction also changed sign. At the smallest size, at date 1,024 zero uncorrected histories were high, compared with 346 with the A correction, zero with the D correction, and 4,073 with both. Redistributing descendants, a different intervention from correcting access, left 3,823 high. The corrections act on each arm's evolving state and can alter future exposures. There is no additive allocation of responsibility between the two terms in the observed history.

**Constraints and cost.** The A correction hit its feasibility cap on at least one date for 178, 10 and 0 histories respectively, out of the three sample sizes. At K = 1,520 the D-only correction encountered negative D on an average of .653 dates per run and withheld just three realized cross-label readings across all histories. At that K the average cumulative number of same-label grants per capacity was 1.900 with A, .698 with D, 14.653 with both, and 41.950 in the uniform case. Those are different intervention budgets, in part because persistent histories make more contacts. No claim of efficiency at equal cost follows.

**Comparable total, different composition.** At all three sizes the absolute difference of the uniform and both activity means was under .0004 before rounding to table precision. At K = 6,080 their mean label counts at the endpoint were 8.155 and 16.361, difference −8.206 ± .063. Replacing a state-dependent allocation by broad uniform access has a small effect on this aggregate in these settings and a large effect on hidden organization. The equality of conditional mean visibility follows by construction. The finite aggregate histories need not be equal in distribution.

## Ordering and the failure of a deterministic restart

At date 60 all 7,168 histories were high. Without access correction, high counts at dates 200, 500 and 1,024 were respectively 2,785, 3 and 0 of 4,096 at the small size, 2,040, 1,063 and 20 of 2,048 at the middle size, and 1,024, 1,023 and 1,004 of 1,024 at the large size. A first low observation need not be terminal.

| K | First ≤12 labels | Same date | First <.15 occupied | Only ≤12 | Only <.15 | Neither |
|---:|---:|---:|---:|---:|---:|---:|
| 1,520 | 3,747 | 23 | 326 | 0 | 0 | 0 |
| 3,040 | 1,088 | 12 | 927 | 11 | 2 | 8 |
| 6,080 | 0 | 0 | 13 | 1 | 8 | 1,002 |

These columns partition each sample. The first three require both events. The median lag between label and density crossings **among histories experiencing both** was 56, 5 and −89 dates, with only 13 histories in the last comparison. Both event orders occurred even at the smallest capacity. Conditioning on both hides strong right censoring at the largest capacity.

Now start the [deterministic cross-only model](../../docs/theory/diversity.md) with the two real layers at date 60. Fewer than 13 active labels rules out positive density. Two subsequent densities at or below .13 suffice for decline. For persistence use \(z=\min(.256,n_t,n_{t-1})\) and the lower exposure \(h=\min(e_t,G_t)\) of the reciprocal potential and require \(S(z(a+bzh))-z>10^{-9}\). Here \(a/b>3/4\), and a positive margin requires positive h. These are numerical basin checks in double precision. They resolved every case within 692 updates.

The actual-state restart classified 4,036/4,096 small histories as eventually positive, though **all 4,096 finite trajectories were extinct by update 800**. Balancing all surviving shares on both layers in the numerical restart increased the positive count to 4,074. All 2,048 middle and 1,024 large histories passed the positive test even without balancing. The finite continuation rates differed greatly. The restart diagnosis omits future fluctuations and loss of labels. The condition requiring at least 13 mutually accessible labels applies only to the original rule. Under both corrections combined, users can also use some same-label marks and the condition no longer applies.

## Reproduction

~~~sh
python -m experiments.diversity_proof
OPENBLAS_NUM_THREADS=1 python -m experiments.diversity_sample --workers 4
OPENBLAS_NUM_THREADS=1 python -m experiments.diversity_score
python -m figures.diversity
python -m unittest tests.test_diversity tests.test_balance
~~~

* [boundary.csv](boundary.csv) and [certificate.csv](certificate.csv) give the numerical roots and integer margins. [census.csv](census.csv) gives rates, densities, activity averages, label counts and exposures. Cumulative columns restart at 60 for the interventions. Area is the average occupancy over completed dates of that segment. Concentration conditions on a nonempty active population. Own, lost, pairs, moved (mass redistributed), expected and visible are cumulative per capacity, clip and negative count dates, richness and uneven sum expected changes before clipping per capacity. Diff measures the deviation of realized visibility counts from conditional means per capacity.
* [contrasts.csv](contrasts.csv) contains paired effects on mean activity, endpoints and remaining labels. [order.csv](order.csv) includes all event orders and censoring. [restart.csv](restart.csv) groups the **same finite outcomes** by either of the two fluid classifications. Its balanced grouping does not claim that a new finite continuation from balanced users has been evaluated.
* [paths.npz](paths.npz) contains arrays by capacity. Paths have axes history, arm, date, field. The prefix is repeated in each arm, segment totals reset at the fork. Events use history, arm, event, with −1 for no observation. Fork has axes history, current/previous, label. End adds an arm axis after history. Fluid fields contain the status code and first resolving step. Full continuous diagnostics can be regenerated in runs/diversity.
