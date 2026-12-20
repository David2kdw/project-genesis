# C5b–c · What does it mean for a family to survive?

Begin with a fixed, locally finite tree of activations. Nodes are finite time intervals at distinct sites and edges are transfers. Assign each node i a lifetime \(L_i>0\), a launch age for each child in \([0,L_i)\), and a travel delay. The root starts at zero. Start \(S_i\) is the sum of launch ages and delays along the path from the root. Exclude explosions by assuming only finitely many starts in each bounded interval. There is **no reuse, exclusion or donor selection depending on time** here. This coupling of schedules is a limiting comparison for [the finite spatial model](../space.md).

## 1. Three clocks at the same terminal time

Let \(A(t)=\sum_i 1\{S_i\le t<S_i+L_i\}\), \(E=\sup_i(S_i+L_i)\). For a family of age t, distinguish the number of active sites \(A(t)\), the event of at least one active site, and viability \(t<E\), meaning some current or future activity. The last convention counts a gap only when some later arrival actually succeeds. “Future” refers to the realized history. None of these measures counts conscious subjects.

With a uniform founder age in [0,T], conditional on the tree, their expectations are

\[
 M_T=\frac1T\sum_i\min\{L_i,(T-S_i)_+\},\quad
 R_T=\frac1T\left|[0,T]\cap\bigcup_i[S_i,S_i+L_i)\right|,\quad
 V_T=\frac{\min(T,E)}T.
\]
For exogenous homogeneous Poisson initiations on [0,T], uniformity follows conditional on their count, choosing a proposal without inspecting the results. Multiply by the mean number of initiations to obtain expected counts in a model of independent families. Sampling successful founders on an occupied disk generally violates this assumption.

**Opposed inequalities.** Under any change that weakly shortens every travel delay and preserves the rest of a coupled tree, \(M_T\) cannot decrease, and \(V_T\) cannot increase. Each start and end is weakly earlier. The formulas give the inequalities pathwise after integrating over age. If in **both** trees every child starts no later than the parent's end, the union of intervals covers all ages up to E. Then \(R_T=V_T\) and it too cannot increase. Infinite nonexplosive trees have \(V_T=1\). The effect on V comes from finite families ending inside the age window, possibly after acceleration.

An infinite supply of fresh sites therefore does not ensure that the number of independent living families increases with speed. Strict inequalities in opposite directions can hold together. For example mix two types with positive weights, with launch at age zero and the same speed change halving all delays. In one, a unit-duration root has a single unit-duration child at delay 1. In the other, a chain of three unit durations uses two unit delays. With \(T=2.5\), the two-node tree's R falls from .8 to .6, with M fixed at .8. In the three-node tree M rises from 1 to 1.2, R falls from 1 to .8. A single observation at a fixed founder age need not respect the integrated M comparison.

If gaps are allowed, write \(G_T=V_T-R_T\), the fraction of the age window in temporary silence between episodes. Losses of V and closures of gaps have opposite signs in the change of R. For a unit-duration parent, single unit-duration child, T=2, and start moved from 3 to 1.5, \(R_T\) rises from .5 to .75 and \(V_T\) stays one. With gaps there is no general ordering of R. These arguments apply to all nonexplosive families satisfying the coupling, with no assumptions about species, communications or lifetime distributions. They do require that a change of speed leaves the lineage tree intact, a restrictive assumption on a finite network.

## 2. The fresh-destination calculation

Use time in thousands of years. Every site lives for 16. Launches are Poisson at rate .15 for ages 2 to 12. Every launch has the same additional delay d and succeeds at a new site, whose process is independent. Define \(M(t)=E A(t)\), \(R(t)=P(A(t)>0)\), \(V(t)=P(E>t)\). The mean solves
\[
 M(t)=1\{0\le t<16\}+.15\int_2^{12}M(t-u-d)\,du,\quad M(t)=0\text{ for }t<0.
\]
For \(F=R,V\) define \(F(t)=1\) on \([0,16)\). Set \(R(t)=0,V(t)=1\) for negative t, since an eventual child not yet born cannot be active but does have future activity. For \(t\ge16\),
\[
 F(t)=1-\exp\left[-.15\int_2^{12}F(t-u-d)\,du\right].
\]
This follows by independent thinning of the parent's launches by child success at the relevant age. No prescribed age distribution of successful histories is substituted. For \(d\le4\) even the latest launch arrives before the parent's end, and \(R=V\) at nonnegative ages. For general d, V tends to the survival probability of a Poisson(1.5) branching process, the positive root of \(v=1-e^{-1.5v}\), approximately .582812. V decreases to the probability of an unbounded family. Every generation takes positive bounded time along a lineage.

### Two independent ways of computing the mean

The expected number in generation j is \(1.5^j\), and the normalized intensity measure of their start times is the j-fold convolution of Uniform\([2+d,12+d]\). Let \(x=t-j(2+d)\). For \(j\ge1\), its CDF and integral from zero are
\[
 F^{[r]}_j(t)=\frac{1}{10^j (j+r)!}
 \sum_{k=0}^j(-1)^k {j\choose k}(x-10k)_+^{j+r},
 \qquad r=0,1 .
\]
Subtract the translated caps of an unrestricted simplex by inclusion-exclusion to get the CDF. For generation zero use the unit step and positive part respectively. The point mean is the sum of \(1.5^j(F_j^{[0]}(t)-F_j^{[0]}(t-16))\). Use \(r=1\) and divide by t for the age average. The sum stops at \(\lfloor t/(2+d)\rfloor\). [Exact rational arithmetic](../../genesis/fresh.py) prevents cancellation at large j.

We also bound the integral recursions for all three quantities on a mesh of width \(1/r\) in kyr with the lifetime and all lags on mesh boundaries. Maintain lower and upper step functions on whole half-open cells. The moving integral of a step function with aligned offsets is affine within each cell. Its extrema occur at the endpoints, so two prefix-sum differences per side suffice. Both update functions are monotone. The minimum lag exceeds a cell width so this is a forward induction from known negative ages. Sum cell bounds to enclose the uniform-age averages. The step at age 16 uses the post-end rule.

Use fixed-point integers in units of \(10^{-16}\), rounding divisions outward. For \(0\le x\le1.5\) the alternating terms for \(1-e^{-x}\) decrease from the first. Truncating after 18 and 19 terms bounds the value from below and above. Nested evaluation \(x(1-x/2(1-\cdots))\) reverses order at each subtraction, so alternate the rounding direction. The test suite also checks cases where at most one generation has arrived. [Numerical bounds](../../results/fresh/README.md) include integer numerators and denominators as well as rounded summaries.

## 3. What remains valid in a finite disk

The experiment [C5b](../../results/continuity/README.md) has many sites but also a range limit, actual flight times, target reuse, refusals and continuing initiations. Speed can change choices, even which roots get established. There is no general transfer of the inequalities for a fixed tree. Two statements need less structure.

First, the latest possible launch at parent age 12 plus the longest travel time at speed .08 c is \(12+300/80=15.75\) kyr, below its lifetime of 16. Even with refusal and movement, successful parent–child intervals overlap. A currently empty family cannot restart. At other speeds resolve a gap from the actual ledger. If the family is empty at T, all earlier episodes have stopped. To activate again the first new episode must result from a departure by T, with arrival by \(T+R/v\) for maximum route length R and travel speed v. In a closed genealogy with no spontaneous revival under the same label, a full record to that date suffices. Count only *successful* pending transfers. The [classifier](../../genesis/continuity.py) checks the first later episode against those arrivals.

Second, changing the sampling unit changes the reported survival. Index established roots by i. At an observation time let \(Y_i\) indicate the chosen survival status and \(L_i\) be the number of visible sites attributed to i. Here L counts evidence, not lifetime. Put \(B=\overline{Y}\) over all established families, \(C=\overline{Y\mid L>0}\) with one vote per represented root, and \(S=\sum L_i Y_i/\sum L_i\) with one vote per visible site. When denominators are positive,
\[
 S=B+(C-B)+(S-C),\qquad
 S-C=\frac{\operatorname{Cov}(L,Y\mid L>0)}{E[L\mid L>0]}.
\]
Use population covariance within the represented set. Also \(S-B=\operatorname{Cov}(L,Y)/\overline L\). Conditioning on any visibility and giving prolific families more weight are distinct operations. The decomposition is arithmetic, not a decomposition into causal pathways. Reversing size weighting alone cannot recover roots leaving no detectable evidence.
