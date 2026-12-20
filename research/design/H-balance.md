# H3b extension · The missing high-activity outcome

20 Dec 2026 19:56 UTC. This is a post hoc study motivated by the [completed H3b results](../../results/transfer/primary.csv), [all endpoint contrasts](../../results/transfer/contrasts.csv) and the [reciprocal-network proof](../../docs/theory/diversity.md). No deterministic replays or new draws of these controls inspected yet.

With sixfold dilution **no** across-only continuation met the high-activity endpoint, even when the number of labels exceeded the static existence threshold 13. At equal shares on both dates starting at density 1/6, the threshold for initial growth with r labels is
\[
  1-1/r > (6\log(6/5)-a)6/b \simeq .95731192.
\]
This gives \(r\ge24\). Since .1667 is below the critical density .256 (approximately), at smaller r the scalar recursion decreases to zero. Check both adjacent margins by interval arithmetic.

On examining the H3b starts, exactly 97 histories meet all of the following criteria. Use them all.
* Capacity completely filled at both dates, all users complete with common aligned offsets, at least 24 labels and the same positive labels present on both dates.
* All these states happen to be from high_favored at K = 65,536. With r from 24 to 32, the counts by r are 26, 21, 18, 15, 7, 6, 2, 1 and 1. This is an outcome-motivated sample, selected for favorable **initial** conditions, not an independent replication of the frequency of such starts.

Continue using across only at 6K from the following initial assignments at T = 256. Consider the true count vectors, previous layer balanced only, current layer balanced only, and both balanced. Maintain the two totals, supports, roles and mark positions. Balancing reassigns the provenance tags within the relevant layer as evenly as possible among the existing tags, choosing those with an extra unit without replacement. It does not alter how a mark is interpreted. A tag is copied from its current carrier thereafter. This is an artificial reassignment of tags, changing historical lineages into experimental classes. It answers a mechanism question. It is not a feasible correction of an actual evolutionary past.

Use deterministic continuation at exact equal shares for each balanced layer. Report the high-activity endpoint at 1,024 and, where possible, an eventual comparison. Do not infer eventual behavior just from density at a late date. Run 24 fresh finite continuations per checkpoint and initial assignment, with independently drawn balancing remainders. The endpoint is high activity (at least .15) after 1,024 updates. Also save remaining labels, activity and early trajectories. Report the four rates over the fixed set and the differences of each intervention from the original and of balancing the current layer versus the preceding layer. Compute conditional Monte Carlo errors from within-history replications. Separately quantify variation across sampled checkpoints. Use new noises even in the unmodified arm.

A balanced layer on either date supplies the same initial mean across-only exposure. Only the current layer passes its shares directly into future users. I expect balancing both layers to restore activity, with more improvement from altering the current carriers than altering the provenance on old marks. The case r = 24 may have appreciable failures even after balancing because the margin is small. Check whether the first-step equalities predict the long-term outcomes and how well the deterministic prediction transfers.
