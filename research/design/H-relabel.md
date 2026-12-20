# H3e · What did the small systems lose?

20 Dec 2026 20:31 UTC. Follow-up after [the H3d scores](../../results/regular/quality.csv). No intervention runs yet. The stochastic approximation with nine biases and perfect block/member balance projected .978 at K = 2,880 versus 0/1024 high. At 120 updates all 1,024 square histories at this K still have active users, 1,008 retain a clique of 13, 1,003 are high, but only 11 have post-update inter-layer exposure at least as large as the equilibrium threshold. The mean exposure of .9041 is below the balanced .9167, despite a positive pair-bias term +.0181. Is loss of members the whole explanation?

Take **new independent** square histories from the same exact uniform start. Alter only the label allocation after seating and before the next update, on **every** date 1 through 1,536. Preserve population and old marks. The altered labels are inherited into the subsequent update as usual. No charge or entropy cost is modeled for these interventions. They are structural controls, far beyond interventions available to individual users.

| Arm | Change |
|---|---|
| natural | None |
| floor | For each pair with at least two seats but an absent partner, give that partner **one** seat. No change otherwise. |
| members | Split each pair evenly between its two members. |
| blocks | Split the population evenly between nonempty blocks. Within each preserve relative pair totals and then relative member counts in expectation. |
| balanced | Apply blocks and then members. |
| flat | Apply blocks and then split both pairs and their members evenly in each initially occupied block, also erasing the growing contrasts. |

Round equal splits uniformly among tied recipients. For preserving proportions on two recipients use stochastic rounding with the exact rational residual. No intervention restores a vanished block. Only flat can restore a vanished pair. Floor and members may restore a label with a surviving partner. Blocks alone cannot do so. Manipulations change the future stochastic process, including its noise, so the response to floor does not identify an isolated effect of losing one label forever.

Use seed 154319802692, blocks of 16 independent histories, n = 512 per arm at K = 2,880, 5,760, 14,400 and 144,000. Report all densities and high rates at dates 120, 200, 400, 620, 1,024 and 1,536. Primary comparisons at date 1,536 are balanced minus natural, flat minus balanced and floor minus natural, including simulation errors. Secondary comparisons are members minus floor, blocks minus natural and balanced minus either. Report fraction reassigned (net minimum count moved per activation, pooled over time), remaining cliques and conditional exposure with denominators. Check independently that relabeling preserves one-step total outcomes on single-run identical streams. Expect balanced to greatly reduce the small-K failure and flat to cancel much of this. I am less certain about floor, which preserves many partners only with tiny shares. Compare balanced with the **original** forecast without refitting. Do not treat agreement as validating the forecast for the natural process.
