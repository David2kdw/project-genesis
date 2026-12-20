# C5b · What persists when visible families change?

20 December 2026 UTC. Follow-up after [C5](C-disk.md). In the first 24 paired histories the high-speed arm had more active sites but fewer active families than baseline. Mean fraction of visible sites attributed to an active family fell from 95.87% to 93.71%. With one vote per *visible family*, it fell from 84.52% to 76.59%. The slow arm also had a lower percentage. These are descriptive findings to be checked on fresh seeds. Visibility can oversample large families. Faster spread could make family termination occur earlier in calendar time, for instance through repeated attempts at occupied locations. Counting only current occupancy could also be misleading, especially at slow speeds.

## Extension

Use [the same one-million-site model](../../configs/disk.json), 16 fresh seeds 15101000–15101015, pair the same exogenous proposals. At drift .0001 c use speeds .005, .02 and .08 c at each of two return laws. Either keep the 2,000 y refractory rule or disable reuse of **any** previously occupied site through the horizon (refractory 260,000 y). The latter changes encounters between families as well as returns within one family. It cannot isolate a single cause of failure.

Extend time from 200,000 to 260,000 y. At years 100,000, 150,000, 200,000 consider all accepted roots so far. Use the same off-center receiver, signaling rule and attribution as C5, cross-check both observation algorithms, and audit every history.

At T, partition each accepted family into

- some current activity,
- no active site but a later successful reactivation of the family,
- no active site and all in-flight proposals fail,
- neither activity nor pending flight.

The last two are permanently gone under a fixed closed genealogy. A family with no active episode cannot schedule a new departure at T or later until the first reactivation. Every flight takes at most 300/.005 = 60,000 y. For a family with no currently active member, any next activation must therefore be visible to the simulator by T+60,000. Check this explicitly. This uses retrospective knowledge unavailable to the observer. Count a family alive or able to reactivate as viable in this narrow sense. It may die soon after T.

Report fractions among all accepted founders, among those attributed at least one visible location, and among visible sites. Decompose the last as the sum of the all-founder fraction, a change caused by conditioning on any visible evidence, and the additional size weighting. This is an accounting identity. No causal interpretation of mediator effects. Include tables by founder age in 20 kyr bins, outcomes of arrivals, distinct locations reached, depth, and attempts to one's own family vs others as diagnostics.

Primary at T=200,000. Active sites, number of active families, fractions active and viable among accepted families, active fraction of attributed families, fractions with an active and a viable root among visible sites. For each of 7 metrics compare fast and slow to baseline within each reuse law, and compare each speed contrast across laws (disabled minus normal). Approximate 95% paired Student intervals adjusted by Bonferroni across the 42 tests. Expect the directions seen in C5 to persist with reuse. Expect some apparent slow-speed losses to be propagation gaps. No sign assumed for the no-reuse interaction. Keep assumptions, summaries and cases with weak or conflicting results visible.

If C5b corroborates the change in active family numbers, consider a separate calculation with an unlimited supply of fresh sites. Compare a genuinely infinite branching law with the spatially limited histories without assuming one can stand for the other.
