# I4g–h · Integer schedules and comparison across temporal classes

[Risk identities](visit-risk.md) · [Budget 128 question](../../research/design/I-profile-optimum.md) · [Large budgets](../../research/design/I-crossover.md) · [Exact return curves](reciprocal-returns.md) · [Tables](../../results/visit_grid/)

Fix \(H_j=1/(j+1)\). A nested first-hit schedule assigns positive integer reach counts \(N_1\ge\cdots\ge N_J\) with total at most B. Count a first hit on visit j among the first \(N_j\) fields with weight \(1/N_j\). This note optimizes the worst **raw** mean squared error of this statistic within that family. Even allowing all integer allocations does not optimize over estimators, including choices of centering, projection or scaling. Comparisons to a second-hit estimator use the same field law class on both sides.

## 1. An exact check after projection for particular designs

At \(B=128\), a [direct calculation](../../experiments/visit_integer.py) enumerates all common depths using the endpoint formula in [I4f](visit-risk.md). Taking the fraction ever positive at 16 fields with eight visits each has worst raw and projected risk exactly \(1/48\), at \(\pi=3/4\) with conditional uniform hit probability. This holds for any class from the uniform law with unknown eligibility through general temporal histories under H. The upper bound uses only H, and the stated reference attains it.

To check competing **specific** schedules at that same reference, each field has an unconditional probability \(\pi/[j(j+1)]\) of a first hit on date j. Contributions are independent across fields. Approximate each weight \(1/N_j\) from below and above by consecutive multiples of \(1/G\), \(G=16384\). Let \(x^-\le x\le x^+\) be the resulting sums after clipping to \([0,1]\). Since \((\pi-x)_+^2\) is nonincreasing and \((x-\pi)_+^2\) is nondecreasing, lower-bound total risk using the first loss at \(x^+\) and the second at \(x^-\). Reverse them for the upper bound. For the second-hit statistic use exact credit sums with G equal to the number of fields. Its tails are also \(\pi/[j(j+1)]\) through its cap.

Compute each sum distribution by multiplying integer probability generating polynomials with a common denominator per field. Pack coefficients as digits with radix a power of 256 strictly greater than the product of the denominators. No carries arise because each intermediate coefficient is nonnegative and bounded by that product. Terms at powers \(\ge G\) cannot contribute to any smaller power later, so discard them at each step and assign all missing mass to the upper clip at the end. All final risk bounds in [the exact archive](../../results/visit_grid/certificates.json) are rationals. This refutes universal finite superiority of either of the two initially proposed schedules. No extremality of the reference for the competitors is required.

## 2. Exact integer optimum at 128

For general temporal histories, the maximum in (1) of I4f uses \(c=z/\pi\) equal to 0 or \(1/(J+1)\), with \(F_i=\pi(1/i-c)\) for \(i\le J\), because the clamp at \(1/2\) never binds for \(i\ge2\). The optimum fraction can be found by maximizing two quadratics on \([0,1]\). For any fixed law let \(q_i=F_i(1-F_i)\), \(q_{J+1}=0\). The loss is
\[
                     z^2+\sum_{i=1}^J(q_i-q_{i+1})/N_i .             \tag{1}
\]
Any convex average of adverse losses lower-bounds the worst one. An average has the same form with constant \(E z^2\) and coefficients \(a_i=E(q_i-q_{i+1})\), possibly negative at the beginning. The average is over separate possible entire experiments. It need not be the risk of a field-level mixture.

For fixed J and coefficients, the smallest variable part of this loss from i onward with remaining budget b and next-count cap t is
\[
 D(i,b,t)=\min_{1\le k\le\min(t,b-J+i)}
           [a_i/k+D(i+1,b-k,k)],\qquad D(J+1,b,t)=0.
\]
This permits idle visits. For an incumbent upper bound enumerate only those partial schedules where the lower bound for completing them can tie or improve the incumbent. At a complete schedule compute the exact maximum. If a lower bound from laws supported through depth d already excludes every length-d schedule and those laws have no remaining eligible misses, it also excludes **every longer** schedule by applying the same bound to its prefix. Further visits give no more first hits in those laws.

The [search](../../experiments/visit_optimum.py) alternates a finite linear program over probability weights on possible worlds with updates adding a best response schedule and a worst response world. It rounds each proposed mixture to rational weights and uses downward rounding on the costs in its fast dynamic program. The [independent checker](../../tools/check_visit_certificate.py) uses the [archived cuts](../../results/visit_grid/optimum.json) and recomputes all comparisons with integers after clearing denominators. The common multiple also includes the least common multiple of all possible counts. Equivalently the costs can be calculated from probabilities \(p_i=F_i-F_{i+1}\) using \(a_i=p_i-p_i^2-2p_i F_{i+1}\) in each world. No linear program need be trusted.

There are 41,959,382,089 nonempty partitions with sum at most 128. Only 11 profiles need explicit full worst-case comparison, all of depth nine. The final cut at 14 excludes all deeper profiles as well. The **unique optimal vector** for general first-hit histories is
\[
             (18,18,18,17,14,13,11,10,9),\qquad
 R=\frac{34242638661841}{1714818572572248}.
\]
Its adverse law has \(c=1/10\), \(\pi=7373168460/9797171789\). This is a feasible upper bound in the narrower classes even after projection. The uniqueness assertion concerns the raw objective on the general class and the ordered counts, ignoring relabeling of exchangeable fields.

## 3. Continuous relaxation and interval bounds

Take any nonnegative q through L with \(q_{L+1}=0\). The sequence may fail to be monotone. Replace it by its greatest convex minorant g through those points, using a stack of adjacent slopes to pool violations. The last point stays zero, and g is nonnegative since the zero sequence is feasible. The drops \(d_i=g_i-g_{i+1}\) are therefore nonnegative and nonincreasing. With \(w_i=1/N_i,\ w_0=0\), we have
\[
  \sum_{i=1}^L(w_i-w_{i-1})q_i
   \ge\sum_{i=1}^L d_i/N_i.
\]
For real \(N_i\ge1\) the right side has a minimum at \(N_i=\max(1,t\sqrt{d_i})\), with t chosen for total budget B whenever any drop is positive. This follows by minimizing \(d_i/N_i+\lambda N_i\) for \(\lambda=t^{-2}\) under the lower limit. If B=L use all ones. If all drops are zero, any feasible allocation works. At this choice equality holds in the displayed inequality because a strict change in the reciprocal weights can occur only at a contact point of g with q. Thus the relaxation solves the averaged problem exactly, though the average may give a loose bound on the worst case.

To evaluate a safe lower bound replace each \(\sqrt{d_i}\) by a downward rounded value \(s_i\) from an integer square root. Start with budget \(b=B\). If \(b s_L\le\sum s_i\), fix the last count at one, charge \(s_L^2\) and reduce b by one. Repeat on the shorter sequence. The remaining contribution is \((\sum_{\rm free}s_i)^2/b\) when there are free coordinates. These operations lower-bound every integer allocation. The actual use of budget by the unexamined tail of a longer schedule can be ignored for the lower bound.

To cover many possible depths \(J\in[L,R]\) simultaneously, use one of two constructions.

* **General temporal lower bound.** At a proposed \(\pi\), choose \(c=0\) or \(1/(R+1)\). Put \(F_i=\pi(1/i-c)\) for \(i\le L\), \(F_i=0\) for \(L<i\le J\), and \(z=\pi c\). The same world works at every depth in the interval. It assigns first-hit masses by successive differences, no hits in \(L+1,\ldots,R\), and any remaining eligible mass at \(R+1\). This respects H because the conditional tail equals \(1/(j+1)\) before L and c thereafter through R. Apply the relaxation and add \(\pi^2 c^2\).
* **Lower bound for any class containing the uniform law.** Now \(F_i=\pi(1/i-1/(J+1))\). For \(i\le L\) use the smaller of \(V(F_i)\) at \(J=L,R\) by concavity of V. The smaller is at L for \(i\ge2\), where \(F_i\le1/2\). In the sum with nonnegative reciprocal-weight increments discard terms at \(i>L\). Append the zero at \(L+1\) to the retained q, apply the relaxation, and add the bias lower bound \(\pi^2/(R+1)^2\). These coordinatewise lower bounds need not be attained together.

Use the smaller bound across a cover of all depths. The [general search](../../experiments/visit_relax.py) and [common-class search](../../experiments/visit_crossover.py) subdivide promising intervals and choose proposed fractions by floating-point optimization. To supply an upper bound, round candidate profiles and compute the worst loss over the full temporal class by (1). A first attempt to keep tied groups together while redistributing residual visits produced the invalid prefix \(18,18,19\). The corrected method refuses increments that would invert the ordering. The budget check on continuous allocations also needed tolerance proportional to B. Both independent verifiers check the integer profile, order, full coverage of depths and admissibility of the proposed adverse fractions again, so any failure of these heuristics affects tightness or raises an error.

The [general checker](../../tools/check_visit_relax.py) uses rational slopes and rounds square roots down with denominator \(10^{16}\). The [wide checker](../../tools/check_visit_crossover.py) uses scale \(10^{28}\) to round variance ordinates and square roots down, and rounds positive linear and subtracted quadratic terms in the upper bound outward. Compare the min and max internally before printing outward decimal limits. The wide checker first used a single proposed return cap, with the uniform optimum as a lower bound and the maximum over stationary breakpoints at that cap as an upper bound. [I4n](reciprocal-returns.md) replaces that step with exact optima for the two extreme classes. [I4o](../../tools/check_visit_mixture.py) extends the comparison to all unknown conditional mixtures. The first-hit lower and upper proofs apply to every class in these comparisons.

## 4. Large budgets as a check on interpretation

The following equivalents apply whenever the class includes the uniform law at every eligible fraction, and is contained in the general temporal class for first hits. They describe limits in B and do not imply agreement at the finite budgets in the table.

For a **common-depth fraction ever positive**, the best worst risk is
\[
                        (4^{1/3}/3) B^{-2/3}(1+o(1)).
\]
The bounds on mean and variance are attained at the uniform law for \(c=1/(m+1)\) and also bounded by the general two-endpoint maximum. With \(m/B^{1/3}\to x\in(0,\infty)\), multiply by \(B^{2/3}\) to get limiting worst cost \(\sup_{0\le p\le1}[p^2/x^2+xp(1-p)]\). The c=0 endpoint cannot raise it. Taking \(p=2/3\) forces a minimum at \(x=4^{1/3}\), and the maximum over p at this x is attained there. Ratios tending to zero or infinity give diverging scaled loss from bias at one or variance at one half.

For the **optimized nested raw average** the equivalent is
\[
                          (\log B)^2/(4B).
\]
The [all-estimator first-hit lower bound](visit-constants.md) applies to the mixture class but need not apply when the conditional uniform law is known exactly. Here is a direct argument for the restricted family. Put \(J=\lfloor\sqrt B\rfloor\), \(L_J=\sum_{j\le J}1/j\) and \(N_j=\lfloor B/(j L_J)\rfloor\). The rounding is uniformly negligible. Dropping negative terms in the variance formula bounds it by \((1+o(1))L_J\sum_{j\le J}j p_j/B\le(1+o(1))L_J^2/B\) by the silence bound. Squared bias is \(O(1/B)\).

Conversely fix \(0<\pi<1\) and use the uniform law. A potentially competitive depth must have \(J\gtrsim\sqrt B/\log B\) by the squared bias. Put \(L=\lfloor\sqrt B/(\log B)^2\rfloor\). For any \(\epsilon>0\) sufficiently small, \(q_i\ge (1-\epsilon)\pi/i\) for \(i_0\le i\le L\) with sufficiently large fixed \(i_0\), since \(L/J\to0\). For the finitely many earlier indices the limiting variances are positive. Thus for a fixed large C the sequence
\[
 g_i=(1-\epsilon)\pi\left[\frac1{i+C}-\frac1{L+1+C}\right],\qquad i\le L+1,
\]
is a valid lower bound throughout the retained prefix for all large B. Its drops have square-root sum \((1+o(1))\sqrt{(1-\epsilon)\pi}\log L\). Cauchy–Schwarz in (1) gives at least the square of that sum divided by B. Let \(\pi\uparrow1,\epsilon\downarrow0\). This proves the equivalent. When the eligible distribution is *known* uniform and arbitrary estimators are available, twice the first-bit average already has risk at most \(1/B\). The restriction to the specified estimator matters critically.

For the **one-start second-hit raw average**, the equivalent under stationary or mixture assumptions is \(2\log B/B\). [The exact formula](reciprocal-returns.md) gives the next term as well. Equating just the leading equivalents for the last two families would give \(\log B=8\). The computed switch in ordering is far later, and it depends on which time-series models are allowed. The [optimized asymptotic risks over other methods](visit-constants.md) are a separate question.
