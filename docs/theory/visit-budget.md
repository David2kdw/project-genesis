# I4b · A finite-budget bound for any upper tail of silence

[Question before numerical work](../../research/design/I-horizons.md) · [Precedents](../../literature/notes/intervals.md)

There are potentially many independent, statistically identical fields. A **visit** to a field asks for its next bit along a fixed local observation schedule. The sequence of bits for that field has been drawn before any observations. A procedure may allocate up to B visits sequentially, based on all previous observations and independent randomness. Repeated visits cost the same as a first visit. There is no information from elapsed time alone. We place no bound on the physical time taken by a long schedule. Unknown covariates for selecting informative fields, spatial correlations, field-dependent costs and interventional probes change the experiment.

An unknown fraction \(\pi\) of the fields is eligible. An ineligible field never returns a one. For an eligible field, let T be its first one, possibly infinite. Assume only
\[
 P(T>j\mid\text{eligible})\le H_j,\qquad
 1=H_0\ge H_1\ge\cdots\ge H_B\ge0.                                \tag{1}
\]
This is an *unconditional-on-previous-bits* upper tail within the eligible population. No independence or constant hazard is required **within** a field. There are no restrictions on subsequent reports after its first one. In particular nothing identifies a specific object. The target is a prior fraction under a specified sampling design. No value of H used here is a measured property of alien worlds.

## 1. A computable worst-case scale

Append \(H_{B+1}=0\) for this calculation only. Take the greatest convex function below these B+2 points on the grid, writing \(C_j\) for its values. It is piecewise linear, with endpoints \(C_0=1,C_{B+1}=0\). It is nonincreasing since it is nonnegative, convex and ends at zero. Define
\[
 d_j=C_{j-1}-C_j,\qquad
 D(B,H)=\sum_{j=1}^{B+1}\min\{d_j,\sqrt{d_j/B}\}.
\]
The d values sum to one and do not increase. Wherever \(d_j>d_{j+1}\), \(C_j=H_j\). Raising a strict corner slightly would otherwise preserve convexity and all the upper constraints. One construction pools successive original drops while a block average is smaller than the next block average, assigning the pooled mean to each member of the block. Equivalently use the lower convex hull of the points. Joining two consecutive segments across a violation lowers the intermediate vertex. Any convex minorant stays below the joined chord by convexity. Repeating gives the greatest minorant.

The use of the lower hull followed by square roots of negative slopes has an important antecedent. [Kahalé, Theorems 3.1 and 4.1 (NK19)](../../literature/notes/intervals.md) uses this construction for cost times variance in randomized unbiased estimation. Here the input is a bound on unobserved first reports. We also need to decide where to stop under a fixed total budget and how this compares with adaptive designs.

**Theorem.** Let R be the infimum over all permitted procedures of the supremum of mean squared error for estimating \(\pi\) over laws satisfying (1). Then for every integer \(B\ge1\),
\[
       \frac{3}{16384}D(B,H)^2\ \le\ R\ \le\
       \min\{1/4,\ 2D(B,H)^2\}.                                    \tag{2}
\]
The constants are conservative. The upper rate can be attained by a deterministic assignment of unequal visit counts made **before** seeing any data. The lower bound applies even with full adaptation. The result gives a necessary and sufficient criterion \(D\to0\) for uniform consistency as budgets and possible envelopes change. It supplies a worst-case scale, not the exact minimax risk.

### Upper bound and allocation

Let J be the last index with \(B d_J\ge1\), or zero if there is none. Then \(J\le B\), \(C_J=H_J\), and
\[
 S=\sum_{j=1}^J\sqrt{d_j},\qquad
 D=S/\sqrt B+H_J .
\]
For \(J=0\) just estimate \(1/2\), since then \(D=1\). Otherwise choose
\[
                     N_j=\left\lfloor B\sqrt{d_j}/S\right\rfloor
                   \quad (1\le j\le J).
\]
Since \(S\le\sqrt B\) and the included drops are at least \(1/B\), every \(N_j\ge1\). They decrease weakly and sum to at most B. Assign the first \(N_j\) fields to reach visit j. Let \(X_j\) be the number among them with a **first** hit at j. Use
\[
                 \widehat\pi=\left[\sum_{j=1}^J X_j/N_j\right]_{[0,1]}.
\]
Here brackets mean projection to the closed unit interval. Visits after a first hit may be skipped without replacing that field in the denominators.

For \(p_j=P(T=j)\) in the whole population, including the ineligible fields with \(T=\infty\), the raw estimate has mean \(\sum_{j\le J}p_j\), short of \(\pi\) by at most \(H_J\). Each pair of distinct first-hit indicators in a field has nonpositive covariance. Its raw variance is therefore at most \(\sum_{j\le J}p_j/N_j\). To bound this, extend the weights \(w_j=1/N_j\) constantly past J. They can increase only after a contact of C with H. For all eligible laws,
\[
 E[w_T\mid\text{eligible}]
 \le w_1+\sum_{j<J}(w_{j+1}-w_j)H_j
 =\sum_{j\le J}d_j/N_j+H_J/N_J.
\]
Here infinitely late hits receive the constant last weight in the bound. Since a floor of an argument at least 1 is at least half that argument, the last line is at most \(2S^2/B+2H_JS/\sqrt B\). Adding squared bias, and using that projection cannot increase loss, gives the right side of (2). The cap \(1/4\) uses the separate constant estimate if it has the better guarantee.

### Lower bound with fully adaptive sampling

Put \(v_j=\min(d_j,\sqrt{d_j/B})\), \(\eta=1/32\). In the first world give the **unconditional** first-report probabilities
\(p_j=\frac14{\bf1}_{j=1}+\frac14d_j\) for \(j\le B+1\). In the second give \(p'_j=p_j+\eta v_j\). All remaining mass in either world is ineligible. The report at T is the only hit. Their eligible fractions are \(1/2\) and \(1/2+\eta D\). For \(j\ge1\) their remaining eligible masses after j are at most \((1/4+\eta)C_j\), so both satisfy (1). Even an eligible hit at \(B+1\) is a legitimate history. No extension of (1) past B is needed.

After \(j-1\) negatives in one field the next bit has success probability \(q=p_j/R_j\) or \(q'=p'_j/R'_j\), where \(R_j=1-\sum_{i<j}p_i\) and analogously for \(R'_j\). Conditioning on the algorithm's selections adds no information given the recorded bits and independent seed. If a hit has already occurred, all subsequent bits in this construction are zero. Otherwise with \(V=\sum_{i<j}v_i\) we have
\[
 q'-q=\eta(v_j+qV)/R'_j,\qquad R'_j\ge3/8,\quad 1-q\ge1/2.
\]
If \(p_j=0\) the laws coincide on this bit. Else \(v_j^2/q\le4/B\), and \(qV^2\le1/(2B)\) since for \(j>1\), \(q\le2p_j=d_j/2\le1/(2j)\) and \(V^2\le(j-1)/B\) by Cauchy–Schwarz. Thus the relative entropy for this bit in the second world compared with the first is at most
\[
 (q'-q)^2/[q(1-q)]\le128\eta^2/B,
\]
using \(\log x\le x-1\). Summing the conditional entropies gives at most \(1/8\) over the entire procedure. For clarity, condition on the random seed and factorize each path probability into its conditional factors, padding with identical symbols after stopping. The expectation of the sum of the log ratios is the sum of the expected conditional entropies. Total variation is at most \(1/4\) by Pinsker's inequality. This inequality here also follows by grouping on the set where the probability difference is positive and using the second derivative bound \(1/[x(1-x)]\ge4\) for binary relative entropy.

At any common outcome the average of the two squared losses is at least \((\eta D)^2/4\), the loss at their midpoint. Integrate against the smaller of the two path densities, of mass at least \(3/4\), to finish the proof.

## 2. Equal visits and what adaptation buys

For a fixed \(m\le B\) and \(n=\lfloor B/m\rfloor\) independent fields all visited exactly m times, the worst-case optimal mean squared error in this larger tail class is of order
\[
                       1/n+H_m^2.                                  \tag{3}
\]
The ever-positive fraction has variance at most \(1/(4n)\) and bias bounded by \(H_m\). For a matching lower bound one world has \(\pi=1-H_m\) and all eligible hits at visit one. The other has \(\pi=1\) with the same early fraction and the remaining hits at \(m+1\). These agree perfectly through m, even for a design restricted to *at most* m visits per field. For the separate \(1/n\) bound consider immediate hits throughout the eligible class. Only n Bernoulli memberships are then observed. Comparing proportions \(1/2\) and \(1/2+1/(6\sqrt n)\) gives divergence at most \(1/9\) and an order \(1/n\) squared loss lower bound by the preceding argument. Together these give (3). The counterexample with specially timed late hits need not belong to the smaller iid binomial-mixture family.

It is the option to allocate **different depths** that matters for this bound. The constructed upper procedure knows which fields it will keep following. Outcomes need not affect that allocation. This does not exclude constant-factor improvements from adaptation, or benefits in other models.

## 3. Examples

**Geometric tail.** For \(H_j=(1-e)^j,\ 0<e\le1/2\), the variable-depth risk is of order \(\min(1,1/(Be))\), even if the lower problem is restricted to independent visits conditional on an unknown site probability in \(\{0\}\cup[e,1]\). For a simple allocation put \(r=\sqrt{1-e}\), \(N_j=\lfloor B(1-r)r^{j-1}\rfloor\) and end just before zero. If \(B(1-r)<1\) use a constant. Otherwise the bias magnitude is at most \(r^{2J}<[B(1-r)]^{-2}\). The variance bound is at most
\[
 \frac{2}{B(1-r)}E[r^{1-T}\mid\text{eligible}]\le
 \frac{2(1+r)}{B(1-r)}\le \frac{8}{Be}.
\]
Stochastic domination by a geometric first hit gives the middle inequality. This proves the upper order since \(1-r\ge e/2\).

For the lower bound use only two possible U values, 0 and e. A more informative experiment supplies an independent Bernoulli(e) reveal bit on every visit. When it is one, the field's membership label is also revealed. The ordinary bit is the product of reveal bit and label, so the original experiment can be simulated. Each visit gives a fresh membership at most with probability e. Compare \(\pi=1/2\) with \(\pi=1/2+\delta\) where \(\delta=\min(1,1/\sqrt{Be})/6\). The entire divergence is at most \(4Be\delta^2\le1/9\), by the conditional-factor argument. This gives the lower bound. In the broader silence class (3) optimally balanced over m instead costs order \(\log(Be)/(Be)\) when \(Be\to\infty\), by \(e\le-\log(1-e)\le2e\). The smaller binomial-mixture model needs its own [equal-depth lower bound](equal-visits.md).

**Randomized alternative.** Choose an independent horizon M with survival \(r^{j-1}\) at j, \(0<r<1\) as above. Credit \(r^{1-T}\) for a first hit at \(T\le M\), zero otherwise. Before a budget cutoff the credit has mean \(\pi\), second moment at most \(\pi(1+r)\), and expected cost at most \(1/(1-r)\). This is a special case of a [randomized sum estimator](../../literature/notes/intervals.md). Assign \(n=\lfloor B(1-r)/2\rfloor\) horizons before observing. Use a constant estimate if n vanishes or their total exceeds B. Otherwise average the credits and project. The overflow probability for positive n equals \(P(\mathrm{Bin}(B,1-r)<n)\), bounded by \(\exp[-B(1-r)/8]\) by a Bernoulli lower-tail bound. Compare to the unconditional hypothetical average on all trials, adding at most one quarter times this probability to its squared risk. Conditioning the average on no overflow would not in general preserve unbiasedness.

**Power-law tail.** For \(H_j=(j+1)^{-\alpha},\ \alpha>0\) fixed, the squared error under varying depths has order
\[
 \begin{cases}
 B^{-2\alpha/(1+\alpha)}, &0<\alpha<1,\\
 (\log B)^2/B, &\alpha=1,\\
 1/B, &\alpha>1 .
 \end{cases}
\]
Indeed the infinite drops \(j^{-\alpha}-(j+1)^{-\alpha}\) are decreasing and comparable to \(j^{-\alpha-1}\). The proofs of (2) apply directly to these infinite drops with no pooling. The upper design stops by B, and the lower construction may distribute first hits arbitrarily late. Split the sum at \(j\) of order \(B^{1/(1+\alpha)}\), sum \(j^{-(1+\alpha)/2}/\sqrt B\) below and the tail above. In contrast, (3) gives optimized order \(B^{-2\alpha/(2\alpha+1)}\) from \(m\) of order \(B^{1/(2\alpha+1)}\). Constants may depend on \(\alpha\). A population of iid-within-field detections with \(U\) concentrated near zero can have a power-law first-hit tail. The adaptive lower construction for this paragraph uses more general temporal dependence.

**Irreducible silence.** If \(H_B\) stays above a positive constant, the two worlds in §2 with m equal to B cannot be distinguished even adaptively. A completely unrestricted silent component precludes consistent inference regardless of how aggressively one revisits the fields.
