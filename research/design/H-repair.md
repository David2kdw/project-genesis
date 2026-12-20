# H3c · Separating loss of labels from uneven composition

20 Dec 2026 19:51 UTC, after [the question](H-diversity.md), the [new reciprocal proof](../../docs/theory/diversity.md), H3a and H3b and before sampling H3c. [Specification](../../configs/diversity.json). These are researcher interventions, not strategies available to the controllers.

Use the original 20-label across-only counts and both real layers, K = 1,520, 3,040 and 6,080 with 4,096, 2,048 and 1,024 new independent histories. Run the across-only service for the first 60 updates. This date is motivated by the H3a pilot observation of substantial loss of labels without low aggregate activity. Fork at the end of date 60 whether or not the history is still active, with independent future noises for all seven transitions. The first affected update produces the census at date 61. No retries or further formation of new labels in any arm.

## Interventions

Immediately before each subsequent update, let p and q be shares among present and preceding carriers. Let r be the number of positive entries in q and c their inner product \(p^\top q\). Current labels are a subset of previous labels. For an empty current layer no transmission or renewal occurs. Otherwise \(c>0\). The expected fraction of exposed records among user–writer pairings under cross-only filtering is \(1-c\). Its deficit relative to 20 equal labels on both dates is
\[
 c-1/20 = A+D,\quad A=1/r-1/20,\quad D=c-1/r .
\]
The first term is the change at **fixed even shares** of the preceding support. D includes the effect of time differences. It can be negative, so an interpretation as present-date inequality alone would be misleading. Realized changes can also have either sign.

* **across** retains the original rule.
* **richness**, **uneven**, **both** alter visibility by \(A,D,A+D\) respectively. For a positive requested change s permit each own pairing independently with probability \(\min(1,s/c)\), retaining all across pairings. For negative s keep own pairings hidden and transmit across with probability \(1+s/(1-c)\). The latter is always feasible. Count dates on which the requested increase required clipping and dates with negative D. Record the actual extra own transmissions and missing across transmissions per capacity over the observation window. This is a feedback policy. It restores a term in conditional expected visibility at each state, with clipping. It does not directly restore missing labels.
* **uniform** uses fixed .95 for every pairing independently. It has the same mean transmission as both at a given state but differs in assignment of benefits across labels.
* **redistribute** uses the ordinary across filter and, after each subsequent renewal, divides the new user count as evenly as integers allow among its surviving labels, with an unbiased random allocation of the remainder to distinct survivors. The prior writer counts are untouched. This changes the distribution of descendants, costs nothing in the model, and cannot resurrect a lost label.
* **open** shows all compatible records.

## Estimands

The primary outcome is average density over updates 61 through 1,024 inclusive, counting zeros. For each K report average paired differences between richness and uneven, each against across, and both against across. Expect joint correction to improve on across. Loss of labels clearly reduces the best sustainable density below the critical number in the fluid law, but the first crossing need not be the critical limiting factor in finite histories. I have less confidence as to which of richness and uneven alone will matter more. On small systems I expect loss of labels to be particularly limiting. In addition compare redistribution, uniform and open to across and both. Report the interaction of the two single adjustments on mean occupancy. It is not a uniquely identified additive causal decomposition.

Preserve scheduled censuses including composition, work-related exposure changes, first crossings of 13 and 12 remaining labels or fewer, first occupancy below .15, total loss and their censoring at 1,024. Compare the order without dropping trajectories where just one event is observed. In the original arm compare the fractions high at dates 60, 200, 500 and 1,024. Estimate errors of all differences using paired histories, and preserve per-history sufficient counts. At the fork also compare the deterministic crossing classification at actual compositions and equal division, with the latter defined on the current surviving labels on both dates at the same two total densities. Use enough updates or a strict comparison certificate and always mark unresolved cases. Do not classify a finite zero count as a proof of impossibility.
