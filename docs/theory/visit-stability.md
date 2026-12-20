# I4e · How much departure from stationary silence matters?

[Original question](../../research/design/I-stability.md) · [Stationary rates and notation](stationary-visits.md) · [General visits](visit-budget.md)

A field may switch on or off, and visits may not have the same statistical properties over time. Full stationarity of the binary process suffices for the return-time method but is stronger than necessary. This note gives a robustness result for a particular relaxation. It also distinguishes knowing a tolerance on this relaxation from trying to adapt to an unknown one.

## 1. Displacing a silent window

Keep the independent fields, equal cost per visit, exogenous local visit indexing, known H and no false positives. Retain the general temporal class, with only one further constraint on an eligible sequence. Write
\[
 h_j=P(X_1=\dots=X_j=0\mid\text{eligible}),\quad
 b_j=P(X_2=\dots=X_{j+1}=0\mid\text{eligible}),
 \qquad h_0=b_0=1 .
\]
For \(1\le j\le B\) impose \(h_j\le H_j\). Define the departure
\[
                      \Delta=\sum_{j=0}^{B-1}|b_j-h_j|.
\]
Use zero for \(\pi=0\). This is a sum over starting windows displaced **one** visit and over the lengths needed. It is not total variation of the whole histories, a proportion of changing fields or a bound on the total number of changes. Under a mixture containing a fraction \(\epsilon\) of nonstationary eligible fields, \(\Delta\le (B-1)\epsilon\) but this can be extremely crude. The unconditioned differences in a fixed-depth survey estimate \(\pi(b_j-h_j)\). Inferring a small upper bound for \(\Delta\) itself can require both a lower bound for \(\pi\) and large samples with full records. Failure to detect nonstationarity is insufficient.

Write \(A,M,D_c,C\) as in [I4d](stationary-visits.md), from H on 0 through B. Let \(R(\delta)\) denote the minimax squared risk over this class with \(\Delta\le\delta\) under full adaptation, with the bound known. Then
\[
          R(\delta)\asymp \min\{D_c^2,\ A/B+\delta^2\}.              \tag{1}
\]
Constants are numerical. In particular the transition need not require a change in the whole law of a large fraction of fields.

### Upper bound

The tail of credit for a hit followed by up to M additional visits is now
\[
 P(Z\ge i\mid\text{eligible})=z_i=b_{i-1}-h_i,\qquad 1\le i\le M.
\]
Indeed \(b_{i-1}\) also counts all-zero first i bits. Extend \(z_i\) by the same definition through B. It is nonnegative and nonincreasing as it measures nesting of events. Put \(w_j=1-\sum_{i=1}^j z_i\). Then \(|w_j-h_j|\le\Delta\) through B, and \(w-\Delta\) is a convex sequence bounded above by H. Hence \(w_j\le C_j+\Delta\), including when w is negative. Conditional on eligibility,
\[
 EZ=1-w_M,\quad |w_M|\le C_M+\Delta,\qquad
 EZ^2=\sum_{i=1}^M(2i-1)z_i\le 2A+4M\Delta
\]
by summation by parts and \(w_M\ge-\Delta\). The last visit used to compute a capped credit of M can be skipped. All identities involve at most B bits.

If \(\delta>1/2\), an arbitrary constant in the unit interval has risk \(O(\delta^2)\). Otherwise use the second-hit plan with \(n=\lfloor B/4\rfloor\) and the budget cutoff. For \(B\ge8\), even the hypothetical total mean cost is at most \((2+\delta)n\le5B/8\). Thus the risk before and the overflow probability at the cutoff together give \(O(A/B+\delta^2)\) since \(M^2\le2BA\) and \(M\delta/B\le(M^2/B^2+\delta^2)/2\). Smaller budgets are trivial. The [first-hit plan](stationary-visits.md) always gives \(O(D_c^2)\). Use whichever guarantee is smaller.

### Lower bound

The stationary subclass supplies \(A/B\). Reuse the two periodic mixtures from the **stop-at-first** proof of I4d, preserving their distributions of the first-hit date but altering the conditional records after a first hit in the second world. Let \(\pi_0=1/2,\pi_1=\pi_0+t\), with unconditional first-hit masses \(p_j,p'_j\). They satisfy \(p_1\ge1/4\), \(p'_j\ge p_j\) at every date and \(\sum_{j\ge1}(p'_j-p_j)=t\). This follows from the nonnegative difference of hit masses for each shortened period pair. By taking L large and reducing the perturbation amplitude if necessary, one can arrange \(t\asymp\min(D_c,\delta)\) with \(6t\le\delta\) for positive \(\delta\).

In the second world conditional on each possible first-hit date j draw the entire subsequent record from the **first** world conditional on that same j. All dates with positive second-world hit probability have positive first-world probability. Feasibility for H is unchanged. The baseline has \(\Delta=0\). In the alternative, \(\pi_1 z_i=(p'_1/p_1)p_i\), by conditioning on success on the first visit and using (1) of I4d for the baseline. Since \(\pi_1(h_{i-1}-h_i)=p'_i\), its departure satisfies
\[
 \pi_1\Delta\le\sum_{i=1}^B |(p'_1/p_1)p_i-p'_i|
          \le (\pi_0/p_1+1)t\le3t .
\]
After the first hit no further encounter changes the likelihood ratio. The stop-at-first conditional entropy bound therefore holds for fully adaptive observation. This proves a lower bound of order \(\min(D_c^2,\delta^2)\), yielding (1) together with the stationary lower bound.

## 2. Without a declared tolerance

Put \(a=A/B,\ d=D_c^2,\ r=2+d/a\). There exists a **single** adaptive procedure, using B and H alone, whose pointwise mean squared error is
\[
                        O\big(\min\{a+\Delta^2,\ d\log r\}\big).     \tag{2}
\]
Here \(\log r\) is at most \(O(1+\log\log(2B))\). We give an argument including the price of guarding against a wrong assumption.

For large B, spend \(\lfloor B/2\rfloor\) visits on the second-hit plan, using its own threshold M computed with this smaller budget but with the same full C. Its threshold is no larger than M and the partial sum is bounded by A. The same calculation as above gives an estimate Y with squared risk at most a constant times \(a+\Delta^2\) (for large \(\Delta\), simply use boundedness of the projected estimate). Use the other half for k independent first-hit blocks of size \(b=\lfloor B/(2k)\rfloor\), with k the least odd integer above \(4+\log_2 r\). B below a universal threshold can use a constant. Since \(d\le1,\ a\ge1/B\), eventually \(b\ge B/(4k)\).

For each block use the full C and drops, keeping the initial segment with \(bd_j\ge1\). This ends by b and at contact if nonempty. The [upper-bound proof](visit-budget.md) applies with that cutoff since the contacts of C are unchanged. Its scale is at most \(\sqrt{B/b}D_c\), term by term, including the last mass. Thus each estimate has expected squared error at most \(c_0 k d\), for an absolute \(c_0\), even without the extra constraint. Take their median W. By independence, a subset union bound and Markov's inequality, for \(t>0\)
\[
 P(|W-\pi|>t)\le\min\{1,(2\sqrt{c_0 k d}/t)^k\}.
\]
Let \(q=4\sqrt{c_0 k d}\). Integration gives \(E|W-\pi|^2=O(kd)\) and
\[
 E[(|W-\pi|-q)_+^2]\le\int_q^\infty 2t P(|W-\pi|>t)\,dt
 \le \frac{2 q^2\,2^{-k}}{k-2}=O(a).
\]
Project Y onto the interval \([W-q,W+q]\cap[0,1]\). Its distance to \(\pi\) is bounded both by \(|W-\pi|+q\) and by \(|Y-\pi|+(|W-\pi|-q)_+\) using nonexpansiveness of projection. This proves (2). This existence argument uses conservative constants. It does not recommend this specific splitting fraction or radius for a finite survey.

### A matching penalty in the critical power-law example

Take \(H_j=1/(j+1)\). If an estimator has risk \(O(a)\) on every stationary world in this class, its worst-case risk over all sequences obeying the first-hit bound is at least of order \(d\log r\) as B grows. Thus a universal-constant guarantee relative to (1) simultaneously for all unknown tolerances is impossible in general.

Take the baseline unconditional mixing distribution \(\mu=\tfrac12\delta_0+\tfrac14\delta_1+\tfrac14\,\mathrm{Uniform}(0,1)\) on U with conditionally iid bits. Then
\[
 p_j=\tfrac14{\bf1}_{j=1}+\tfrac14 d_j,\qquad
 d_j=\frac1{j(j+1)} .
\]
Here \(d\asymp(\log B)^2/B,\ a\asymp\log(B)/B,\ r\asymp\log B\). Put \(s=\eta\sqrt{\log r}\) with \(\eta=1/64\). Increase first hits by
\[
        p'_j-p_j=s\sqrt{d_j/B}\ {\bf1}_{2\le j\le \lfloor B^{1/3}\rfloor}
\]
from the ineligible mass. For large B the increases are each at most \(d_j/4\). Thus all H constraints hold as in the lower bound in [I4b](visit-budget.md), with target separation \(t\asymp s\sqrt d\). Again use identical conditional post-hit records. Here \(p'_1=p_1\), so \(\Delta=t/\pi_1\).

For any observation strategy, the per-visit conditional **chi-squared** bound of I4b is at most \(128s^2/B\). Indeed the increases divided by s are bounded by \(\sqrt{d_j/B}\), their partial sums through \(j-1\) by \(\sqrt{(j-1)/B}\), and \(R'\ge3/8\) eventually. After a hit the divergence is zero. Let L be the likelihood ratio on all observations, including any independent seed and filling unused slots with deterministic symbols. By iterating conditional second moments of successive likelihood factors,
\[
                          E_0 L^2\le e^{128s^2}=r^{1/32}.
\]
Cauchy–Schwarz bounds \(|E_1(\widehat\pi-\pi_0)|\) by \(O(\sqrt{a r^{1/32}})=o(t)\) for the stated estimator. Hence its second-world squared risk is at least \((t-o(t))^2\), proving the claim. The stationary and nearby alternatives are compared as statistical experiments, without assuming stationarity can be decided from finite records.

This argument uses a constrained-risk comparison by a likelihood ratio. See [Brown–Low and Duchi–Ruan](../../literature/notes/intervals.md) for this method. The alternatives, recurrence constraint and hard-budget accounting here are specific to the repeated-visit problem. The separate mixture-contamination question in the [design note](../../research/design/I-stability.md) remains open.
