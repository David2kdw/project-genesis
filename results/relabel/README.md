# H3e · Removing different deviations from equal shares has opposite effects

[Starting puzzle](../regular/README.md) · [Interventions](../../research/design/H-relabel.md) · [Graph equations](../../docs/theory/regular.md)

![Member and block controls in squares](../../figures/png/relabel.png)

Each block contains four labels in two disjoint pairs. Users can read anyone in another block, and their partner within their own block. The square graph favors persistent differences **between pairs within a block**, and disfavors persistent differences **between blocks** or **between members of a pair** in the instantaneous exposure formula. Repeated reallocations after seating test how those terms affect the history. All initial counts are exactly balanced. Old marks and the just-seated total remain unchanged at each intervention. No choice sees future random draws.

## Independent trials

Entries give the number of histories with occupied density ≥.15 at date 1,536 out of 512 independent histories each. There were 12,288 new histories.

| Reassignment every date | 2,880 | 5,760 | 14,400 | 144,000 |
|---|---:|---:|---:|---:|
| None | 0 | 54 | 409 | 475 |
| One seat for a missing partner when possible | 0 | 180 | 422 | 477 |
| Equal members in each pair | 155 | 470 | 500 | 491 |
| Equal occupied blocks, otherwise proportional | 0 | 161 | 456 | 478 |
| Both blocks and members, retaining relative pair sizes in expectation | 506 | 508 | 508 | 489 |
| Equal occupied blocks, pairs and members | 6 | 3 | 2 | 0 |

* At the smallest K the two simultaneous adjustments raise the rate by .9883 (pointwise score interval .9728 to .9946). Also equalizing the competing pairs lowers it by .9766 (.9573 to .9855). Just providing one partner seat gives no observed difference from natural at this K (interval −.00745 to +.00745), but a .2461 increase at K = 5,760 (interval .1962 to .2946). At K = 144,000 the increase from adjusting both blocks and members is uncertain at .0273 (−.0017 to +.0571).
* At K = 2,880, date 120, all 512 histories in **every arm** still had activity. The one-seat and equal-members arms had mean surviving clique sizes 17.914 and 17.934 out of 18. Their next per-encounter exposures were .90717 and .92158. The within-pair term was −.01334 for the one-seat rule and less than .00001 in magnitude under equal members. Similar potential for a large surviving clique does not imply similar delivery.
* At that K the combined adjustment moved a net minimum of 3.54% of seated users, pooled across updates and draws. Full equalization moved 5.77%. The interventions both change the strength of future noise and maintain different sets of labels. The combined adjustment can restore a missing partner but never an absent pair. Full equalization can restore a missing pair in a surviving block. Even so, keeping **all** labels well represented can remove much of the benefit of pairing.
* Compare the [earlier forecast without refitting](proxy.csv). For K = 2,880 its high prediction .97754 missed the new natural samples by +.97754 and the combined adjustment by −.01074 (combined SE .00503 for the second difference). On the four treated cells errors ranged from −.01074 to +.01782. The approximation acts much more like a service with external management than the uncontrolled process. This follow-up was chosen after seeing its failure in H3d. It does not validate a general-purpose approximation for new graphs.

## Interpretation limits

Relabeling may require extensive coordination and unavailable information. There is no incentive, transmission or cost model for providing it. The variable here is an inherited access category, distinct from the actual complete set of source lineages. Reassigning it is a diagnostic intervention, not reproduction of a lost history. At the intervention instant physical occupancy is conserved. Each arm subsequently has its own stochastic dynamics. A difference estimates the effect of applying the whole declared schedule. No unique decomposition into effects of label extinction, unevenness and sampling variance follows from these results.

## Rebuild and read

~~~sh
export OPENBLAS_NUM_THREADS=1
python -m unittest tests.test_regular tests.test_relabel
python -m experiments.relabel --workers 4
python -m experiments.relabel_score
python -m figures.relabel
~~~

[Counts and schedules](../../configs/relabel.json), [seating](../../experiments/regular.cpp), [integer reassignment](../../experiments/relabel.hpp), [analysis](../../experiments/relabel_score.py). The scoring step reads results/regular/forecast.csv. The tests include common streams for first totals, randomized rounding means, forbidden label reintroductions and empty histories.

[All census dates](census.csv) and [contrasts](contrasts.csv) separate high fractions, mean density, and exposure conditioned on the reported alive counts. Exceed counts use the deterministic equilibrium threshold, with no claim that it predicts an individual stochastic trajectory. Aggregated moves are half the sum of absolute net label changes, accumulated over time. The fraction uses pooled seats as denominator, with a ratio SE from independent histories. Per-history fields in **paths.npz** follow the H3d definitions, indexed by arm_K. Here _labels contains *both* post-update layers at all scheduled dates, and _moves records cumulative moves and occupied counts. Confidence bars for rates use pointwise 95% Wilson intervals. Difference bounds combine separate lower and upper Wilson distances in quadrature for independent arms, reporting the asymmetric distances on each side. They are descriptive intervals, with no simultaneous guarantee. Natural and flat near-zero cells need particular care.
