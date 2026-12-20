# H3b · Access after formation

[Formation and disturbance](../../research/design/H-checkpoint.md) · [fixed comparisons](../../research/design/H-transfer.md) · [pilot](pilot_mean.csv) · [new starts](formation.csv) · [primary results](primary.csv) · [all contrasts](contrasts.csv)

## What is being measured?

Can independent acquisitions leave a collection whose continued activity depends on using the records of other origins? A complete origin is identified by a particular acquisition of the second required function or both functions together. Its descendants retain that identity without combining or exchanging roles. A common ancestor lacking one or both functions is possible. We do not identify these labels with species, persons or civilizations.

We first allow [acquisition](../../docs/theory/assembly.md) in a full population of unequipped users. There are eight candidate settings. Per opportunity a new writer takes a uniform setting. A new reader takes either a uniform setting or a designated one with probability .9 and any particular remaining setting with probability .1/7. The preference, when used, is external. Origins can agree without communication. There is no writer penalty and acquisition stops after the first 32 updates. Renew under priority and efficient placement through date 256. The [pilot](pilot.csv) used 1,536 histories, 12 cases and two sizes, inspecting formation alone. The eight varied settings retained for evaluation are not a representative sample. New independent histories follow the [specification](../../configs/transfer.json) and [formation laws](../../configs/transfer_pilot.json).

Transfer all carriers at date 256 and actual marks left at date 255 to a system with fK sites, uniformly reassign current users to positions and use a single blind offer with no local priority thereafter. Old sites keep their original marks. Acquisition stays disabled. This artificial disturbance changes organization as well as density. At each f **all** continuations start from the same history, including failed formation, partials, disagreement and marks from extinct origins. High activity means at least .15 occupancy after 1,024 more updates, measured against fK. The primary effect is the difference in probabilities of high activity, open minus own at f = 6. Own hides encounters between complete users of different origins. It leaves any access involving partial users as before.

For each of the 16,384 independent histories, the endpoint array has three capacities and nine policies. The 442,368 entries used 228,201 continuation draws. At the same checkpoint and capacity, identical filters on every reachable reader–writer pair **and** identical shuffling flags share one result. Other continuations have independent future noise conditional on the state. This pairing estimates a difference of marginal probabilities, not an individual history's unique counterfactual outcome. Across all couplings the positive part of a true difference lower bounds the probability of a high outcome under open and a low one under own. Our observed discordant counts depend on the chosen coupling.

## Results

Each cell has 1,024 paired starts. Both counts and differences below use the full denominator. K in the header is initial capacity. Parenthetical values are estimated paired Monte Carlo standard errors. [Primary data](primary.csv) include both types of discordance, policy coincidences, extinction and density.

| Formation | Open / own high at K = 4,096 | Difference | Open / own high at K = 65,536 | Difference |
|---|---:|---:|---:|---:|
| Rare joint | 142 / 142 | .0000 (.0000) | 131 / 131 | .0000 (.0000) |
| Weak local priority | 1,024 / 506 | .5059 (.0156) | 1,024 / 468 | .5430 (.0156) |
| Joint | 1,022 / 586 | .4258 (.0155) | 1,017 / 601 | .4063 (.0154) |
| Strong local priority | 158 / 61 | .0947 (.0095) | 133 / 66 | .0654 (.0083) |
| Joint, favored reading | 1,024 / 53 | .9482 (.0069) | 1,023 / 67 | .9336 (.0078) |
| Separate acquisition | 787 / 760 | .0264 (.0050) | 807 / 777 | .0293 (.0053) |
| High acquisition | 1,021 / 624 | .3877 (.0152) | 1,023 / 595 | .4180 (.0154) |
| High, favored reading | 1,024 / 93 | .9092 (.0090) | 1,024 / 66 | .9355 (.0077) |

![Formation and access comparisons](../../figures/png/acquired.png)

The joint-only cases have probability 6/K per copy of acquiring the pair, except .05/K for rare joint. The three local priorities at joint rate 6/K are .30, .80 and .98. Other cases use .80. In separate acquisition the coefficients of the two opportunities are .14 each on the inverse square root scale and simultaneous acquisition is excluded. High uses coefficients .60 with simultaneous acquisition permitted. In A the light bars include the dark subset. In B coincident points overlap. C uses K, 4K or 6K available sites **after** the change. K on its own still involves mixing and loss of priority and efficient allocation. The three capacities are paired by initial history.

**Agreement and sustained dependence.** When the two input layers are entirely complete with aligned, common offsets, the [sufficient comparison](../../docs/theory/provision.md) applies if both total densities exceed the fully open lower root and every individual label is below it on both dates. We tested the root with a strict bracket (.13511571079, .13511571080) and integer separation. In the weak-local cases all 2,048 starts were complete and common. In the strong-local cases none was, despite full occupancy and mean complete densities .99927 and .99909. Under joint-only acquisition with standard priority, the frequency of a sufficient start at 6K increased under favored reading from .283 to .914 at the smaller K and from .168 to .865 at the larger. Under high acquisition the corresponding changes were .274 to .869 and .153 to .874. The directional forecasts after the pilot held up here. Preferring a setting was imposed and no claim of spontaneous coordination follows.

Across this equally weighted design, 5,464 starts met the sufficient conditions at 6K and 3,035 at 4K. In **every** such continuation open was high and own was extinct. This is a finite observation in the selected sample. Zero failures in 5,464 independent tests would give a one-sided 95% upper limit of .00055 on the common failure probability under identical sampling. The actual starts are stratified. No such statement is a bound for an untested input. In the full 6K sample, 6,796 paired outcomes were high only under open and 8 only under own. There were 5,027 pairs with identical effective policies. At 4K the two discordant counts were 5,286 and 16. At K no start met the sufficient conditions yet 2,204 outcomes were high only under open and 43 only under own. The witness misses other possible ways a restricted population can fail, including competition for seats between groups.

**Boundary of a group.** At the larger K with high acquisition and favored readings, 1,024/1,024 were high at 6K under open. Restriction to the same origin left 66 high. Restriction to the same acquisition route left 270. Restriction to the same reading offset left all 1,024 high, with 966 cases exactly equivalent to open. With joint-only acquisition the route restriction always coincides with open. Under rare joint acquisition 1,023 of 1,024 pairs had identical open and own policies at each K. An observed zero difference can therefore be nearly built in. Neither labels nor high activity identify a unique unit of organization.

**Unexpected failure.** At 6K none of the across-only continuations was high, including histories with many compatible labels. The [existence criterion](../../docs/theory/diversity.md) does not specify the basin or time to collapse. This result led to [a new study of balance at the two dates](../../research/design/H-balance.md).

## Reproduction and archive

~~~sh
OPENBLAS_NUM_THREADS=1 python -m experiments.transfer_pilot --workers 4
OPENBLAS_NUM_THREADS=1 python -m experiments.transfer_sample --workers 4
OPENBLAS_NUM_THREADS=1 python -m experiments.transfer_score
python -m figures.acquired
python -m unittest tests.test_checkpoint tests.test_transfer tests.test_provision
~~~

* [pre.csv](pre.csv) gives formation averages in counts per history through date 255. One_offset indicates agreement among complete users only. Birth columns and public contacts are cumulative. [formation.csv](formation.csv) summarizes the two actual layers at transfer. Full is the complete/common condition including both layers. One_setting counts only current complete users, requiring at least one. Many means at least two current complete origins.
* The [checkpoint archive](checkpoints/) has one file per cohort. Use the [reader](../../experiments/transfer.py) or index rows between consecutive offsets. A row stores writing offset, reading offset, acquisition route (0 simultaneous, 1 reader first, 2 writer first), age at 255, count at 255, count at 256. Missing fields are −1. Repeated rows for complete carriers represent distinct labels. Track is indexed by history, date, field. Representative is the first policy index used for the common draw in each history.
* [census.csv](census.csv) reports all unconditional schedules. Complete, aligned and largest use units of expanded capacity. Single and many count histories with one or multiple complete origins. Current through viable are one-step quantities divided by capacity. Pairs, cross, foreign and foreign_matching refer to encounters of complete users, the across-origin subset, the transmitted across-origin subset and the compatible part of that subset before reassignment. Matched and incompatible include partial transmissions. Cumulative sums are per capacity, with the [same work convention as H3a](../provision/). [contrasts.csv](contrasts.csv) compares open with each alternative by threshold, density and origins, with paired errors for each. Common includes the witness subset. Rest is all histories outside common. Empty subsets are omitted.
* [endpoints.npz](endpoints.npz) stores counts by cohort, history, capacity multiplier, policy and final field. Numeric indices follow the named arrays f, arms and fields. Raw observations between endpoints are regenerated in runs/transfer. Simulation and archive checks cover both input layers, masks, time ordering, absence of label invention, and [small exact laws](../../experiments/provision_reference.py).
