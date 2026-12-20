# H3d · Same number of connections, different persistence

20 Dec 2026 20:06 UTC. After [the reciprocal network criterion](../../docs/theory/diversity.md), in parallel with the two H3 follow-ups on loss of diversity and initial balance. No stochastic samples from the new graphs yet. First deterministic two-class floating calculations are explicit below.

Use 36 compatible labels with all users aligned, no self access, no local priority and one visit with the H3 coefficients. Compare two 33-regular connected undirected graphs with 594 edges. In each case start with total active density .35 at each of two dates.

* **Triples.** Delete all edges inside each of 12 disjoint triples from the complete graph. The largest clique has size 12. No persistent deterministic solution is possible.
* **Squares.** Split into 9 blocks of 4 and delete a cycle of length 4 in each. Inside each block the remaining edges consist of a plus pair and a minus pair. Across blocks allow all edges. The largest clique has size 18 by choosing one pair per block. Thus persistent equilibria are possible. 

With identical uniform shares on both dates the deterministic trajectories in both graphs are identical, since the weighted exposure stays 33/36 = 11/12 below critical. The numerical trajectory drops below .13 on two consecutive dates around 618. The two graphs have different stability properties. Squares amplify the signed differences of mass between pairs. In the two-class subspace with plus and minus shares (1+s)/2 and (1−s)/2 split equally among the 18 labels of each sign, the effective access within the same sign is 17/18, across signs 16/18. For triples, assign six entire triples to each sign for the construction, giving 15/18 and 1. Let \(D\) be 1/36 and −1/12 respectively. The signed-share delay recursion uses \(e=11/12 + D s_t s_{t-1}\) and
\[
 s_{t+1}=s_t+\frac{b n_{t-1}D(1-s_t^2)s_{t-1}}{a+b n_{t-1}e}.
\]
With uniform previous shares, s = .02 in the current layer still collapses numerically under squares, but s = .05 brings density back above .25 and exposure above .93. Triples fail in both. Initial exposure and the first aggregate deterministic update are identical. Test the location and cause of this break.

**Research questions.** Under squares, can finite fluctuations starting at exact balance create the imbalance needed before the density passes through the low boundary? Small systems also risk losing too many labels. Large systems suppress fluctuations and approach deterministic collapse at the observation horizon. This suggests an intermediate window, with uncertain magnitude and location. Under triples we expect only temporary delays. A deliberately introduced persistent bias in present composition should change this picture in large systems. These are selected pairings in which degree and the uniform deterministic output are insufficient. They do not represent a graph ensemble. All possible labels and edges are specified in advance.

Derive an exact decomposition of pairwise supply under the two graph families. Track the relative importance of beneficial and harmful terms. Seek a numerical forecast based on the initially linear fluctuations or a deterministic threshold. Separate attempts at prediction from post hoc description. A computational protocol will be fixed after analytic and cost checks. Do not conflate positive activity at a finite horizon with a stationary distribution in a finite system.
