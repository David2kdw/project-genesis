# I4d · A second detection under stationarity

[Question](../../research/design/I-stationary.md) · [Earlier recurrence results](../../literature/notes/intervals.md) · [Binomial-mixture case](return-visits.md) · [No temporal restriction](visit-budget.md)

Here successive visits follow the same local schedule at every field. At an eligible field the infinite binary sequence has a stationary distribution under a one-visit shift. We impose no assumptions of ergodicity, independence within the sequence or a common period. Ineligible fields are silent, and fields are independent and identically distributed. The ex ante fraction eligible is \(\pi\). Write
\[
 h_j=P(X_1=\cdots=X_j=0\mid\text{eligible}),\qquad
 h_0=1,\qquad h_j\le H_j,\quad 1\le j\le B
\]
for B allowed visits in total. As in [I4b](visit-budget.md), H is nonnegative, nonincreasing and starts at one. One may require each eligible history eventually to report with probability one. Both the bounds below and the examples proving them still apply. Rates are for the experiment as specified, without any claim that real sources repeat or start at statistically typical phases.

## The identity

Use the credit Z from the [second-hit rule](return-visits.md). Visit a new field once. A miss gives credit zero. After a hit, count visits to the next hit, ending the count at M if necessary. For \(1\le j\le M\), stationarity gives
\[
 \begin{split}
 P(Z\ge j\mid\text{eligible})
   &=P(X_1=1,X_2=\cdots=X_j=0\mid\text{eligible})\\
   &=h_{j-1}-h_j=P(T=j\mid\text{eligible}),
 \end{split}                                                        \tag{1}
\]
where T is the first hit and a string of zero required misses is unrestricted. The second equality subtracts the probability of j misses from that of misses on visits 2 through j. This is a discrete hitting-time and return-time relation, related to Kac's recurrence formula. See [HLV §3](../../literature/notes/intervals.md) for the relation in an ergodic setting. It gives convexity of h because the left tail probabilities decrease. We only need equality of the two shifted silence probabilities for each of the lengths in use. If \(\lim h_j>0\), even unbounded credit would average \(1-\lim h_j\) among eligible fields. There is no information on permanently silent membership in that identity.

## Worst-case rates

Take the greatest convex minorant C of the supplied points **0 through B, with no appended zero**. Write \(d_j=C_{j-1}-C_j\). The endpoint \(C_B=H_B\) has not been forced down at the last visit. Put
\[
 \begin{split}
 M&=\min\{j\ge1:BC_j\le j\},\qquad A=\sum_{i=0}^{M-1} C_i,\\
 D_c&=C_B+\sum_{j=1}^B\min\{d_j,\sqrt{d_j/B}\}.
 \end{split}
\]
**Theorem.** With the three design classes in [I4c](return-visits.md),
\[
 R_a\asymp A/B,\quad R_s\asymp R_f\asymp D_c^2,\qquad
 D_c^2\le C'\log(2B) A/B                                           \tag{2}
\]
with universal constants. The unrestricted temporal experiment of [I4b](visit-budget.md) with full adaptation has risk of order \(D_c^2\) too. In fact the two differently terminated hull formulas give **identical** D and identical first-hit allocations, even though C itself can change.

To see this, append the drop \(C_B\) to the nonincreasing slopes d, and pool violating drops from the right. The result gives the greatest convex minorant after appending a zero. Every convex minorant of the extended H is bounded by C on the original dates, so one can start from C. Only a final segment changes. Its new drop is at most \(1/(B+1)\) since it is the smallest of B+1 drops summing to one. Each original drop merged into that segment was below the final average, by the backward pooling rule. All those original drops are consequently strictly below \(1/B\). They contributed their mass linearly in D and still do, together with the last mass. Neither the cutoff nor any retained weight changes.

**Upper estimates.** We have \(h_j\le C_j\) by (1). Hence \(M^2\le2BA\), \(0\le\pi-EZ\le C_M\), and \(E Z^2\le2A\), exactly as in I4c. The fixed n with budget cutoff and constant fallback there proves the bound for \(R_a\). This plan can use M *additional* visits, including a potential \((M+1)\)st visit in one field. The comparison plan before budget truncation uses the infinite sequence, while the actual field visits never exceed B in total. The last additional visit at the cap need not be made since the credit will be M regardless.

For the other upper estimates, take the allocation in I4b with drops d, omitting the artificial endpoint. At the final index J with \(B d_J\ge1\), one has \(C_J=H_J\) whether J is B or a strict corner. The omitted mass is \(C_J\), so the identical argument applies even to histories without stationarity. That allocation and its statistic need only first hits and they can be fixed before observation. To compare the risks, bound the weighted sum through M by \(\sqrt{(1+\log M)A/B}\) via Cauchy–Schwarz, and the remainder by \(C_M\).

## Periodic worlds suffice for lower bounds

A sequence with a single hit per k visits and uniform phase has silence curve \((1-j/k)_+\). Let \(d_{B+1}=0\) here as a drop, leaving the curve value at B unchanged. Assign period k probability \(k(d_k-d_{k+1})\) for \(1\le k\le B\), and assign remaining probability \(C_B\) to a finite period L>B. Call this distribution F. The weights are nonnegative, with sum one by telescoping. The resulting curve \(h_j(F)=C_j-j C_B/L\) for \(0\le j\le B\) follows by taking first differences. It is feasible and converges uniformly on these dates to C as L increases. In particular all lower bounds can be built from fields with strictly recurrent signals and random phases. They do not require independent flashes or an unobservable fraction *within* the eligible class.

For full adaptation take L large enough that \(\sum_{i<M}h_i(F)\ge A/2\). Under F let \(U=1/k\). Given frequency U the first hit is uniform on \(1,\ldots,k\); once the period and the first hit are known, subsequent bits are known. Set
\[
 Q=\sum_{i=0}^{M-1}(1-iU)_+,\quad
 b=\eta Q/\sqrt{BA}.
\]
Again \(Q\le M,\ UQ\le1,\ E_F U b^2\le\eta^2/B\). Use the two unconditional frequency mixtures in the lower proof of I4c §1 with this F, the new Q and \(\eta=1/128\). Frequency zero denotes ineligibility. The same slack supplied by frequency one guarantees feasibility. In the experiment revealing U at a first hit replace the probability \(u(1-u)^{j-1}\) there by \(u{\bf1}_{ju\le1}\), and \(1-(1-u)^{j-1}\) by \(\min(1,(j-1)u)\). All inequalities there continue to hold, since the hit mass at j is at most \(1/j\) for each U and bounded by U. This proves the full adaptive lower bound using target separation at least \(\eta\sqrt{A/B}/2\).

For the other two lower bounds we need to keep short records uninformative. Use the same dyadic groups \(I_l,\rho_l,a_l\), weights \(w(u)\) with \(\eta=1/512\), and functional \(T(F)\) as in I4c §2–3, now for frequencies. With \(d_j(F)=h_{j-1}(F)-h_j(F)\), the expression
\[
 h_B(F)+\sum_{j=1}^B\min\{d_j(F),\sqrt{d_j(F)/B}\}
\]
is at most a universal multiple of \(T(F)\). In group l the first-hit masses sum to at most \(a_l\), each is at most \(a_l\rho_l\) and only \(2/\rho_l\) dates can contribute. The unobserved tail in the group is zero unless \(B\rho_l<2\), when \(a_l\) itself is at most \(\sqrt 2\) times the corresponding minimum. Use subadditivity as in I4c. As \(L\to\infty\) the displayed expression tends to \(D_c\).

For \(k\ge2\) take \(r=\lfloor k/2\rfloor\), and replace the period by r in the faster component. Put \(\lambda(k)=r/k\). For \(k=1\) use \(r=1,\lambda(1)=0\). Denote the pushforward under this period shortening by a subscript +. The baseline \(\mu\) on frequencies is as in I4c (2). Set
\[
 \mu'=\mu+wF-(\lambda w F)_+- E_F[(1-\lambda)w]\delta_0 .
\]
As \(0\le\lambda\le1/2\), these are feasible, targeting fractions at least one half with separation at least \(\eta T(F)/2\). The shorter period never increases the silence tail. Take a fresh uniform phase at each field under each mixture.

For any fixed m visits to a field, consider the full binary string probabilities under period k and period r, denoted by \(P_k(x),P_r(x)\). For any nonzero string x, if \(m\le r\) and \(k\ge2\), \(P_k(x)-\lambda P_r(x)=0\). The only possible positive strings have a single hit of probability \(1/k\) at each position, matched by \(\lambda/r\). For all periods, the summed ratios \((P_k-\lambda P_r)^2/(P_k+P_r)\) over nonzero strings are at most 2. By Cauchy–Schwarz and the zero-string estimate of I4c, chi-squared is at most \(32E_F[w^2{\bf1}_{k<2m}]\). Since the contributing groups obey \(\rho_l>1/(2m)\), this is at most \(128\eta^2 m/B\). Summing relative entropy over a preassigned design proves the \(R_f\) lower bound. The case \(k=1\) contributes to the displayed bound even when \(m=1\).

For designs stopping at the first hit, at the jth visit after only misses the difference of **unconditional** first-hit masses has integrand
\[
 w(1/k)\, k^{-1}\left[{\bf1}_{j\le k}-
                      {\bf1}_{k\ge2,\ j\le r}\right].
\]
It vanishes outside \(j\le k<2j\). The squared difference divided by the baseline first-hit mass is at most \(8E_F[w^2 k^{-1}{\bf1}_{j\le k<2j}]\le16\eta^2/B\), since this range meets at most two dyadic groups. The rest of the I4c §3 conditional divergence bound applies with a smaller constant. This proves the \(R_s\) lower bound. Finally to get the lower bound for the unrestricted temporal model, keep these very same first hits and remove every subsequent hit. They satisfy the original H constraints, and no procedure can extract information from the deterministic zeros after the first hit. This completes (2).

## Interpretation and failure mode

For a fixed envelope, the number of preassigned short and long records needed to estimate a fraction is governed by the same order with or without the promise of stationarity. Exploiting stationarity can require *which* records receive more observations to depend on whether a report has already occurred. One hit per field followed by permanent silence is expressly allowed in I4b. A periodic sequence stopped forever at its first pulse has exactly the same first-hit distribution as the recurring one but can consume M additional visits after each success. Its expected credit is \(M P(T=1)\) instead of \(P(T\le M)\). This holds without changing the target \(\pi\) or any first-hit probability. A model for the timing of **first** detections alone cannot validate the second-hit plan.

All times are local visit indices. Even a stationary *physical* process sampled on an irregular or selectively triggered grid need not be stationary on these visit indices. Conversely the stationary assumption can be satisfied by a random-phase model without equilibrium of any underlying civilization.
