# I4c · When to revisit a field that has already reported

[Question and design history](../../research/design/I-return.md) · [General silence experiment](visit-budget.md) · [Equal lengths](equal-visits.md) · [Sources](../../literature/notes/intervals.md)

This note studies the cost of learning the fraction of eligible fields. It is easy to overlook the distinction between *detecting* something and *estimating how frequently it exists*. A second hit at a field already known to be eligible carries no new information about **that membership**. Waiting for it can nevertheless improve the best possible accuracy for the population.

## Experiment and main results

Use B visits in total. Each fresh field independently draws \(U\in[0,1]\) from an unknown common law, then returns independent Bernoulli(U) bits when visited. A field with \(U=0\) is ineligible. We wish to estimate \(\pi=P(U>0)\) under squared loss. Conditional on a field being eligible its U has some law F on \((0,1]\) in
\[
 \mathcal F=\{F:\ h_j(F)=E_F(1-U)^j\le H_j,\quad 1\le j\le B\},
 \qquad h_0=H_0=1,\qquad 1\ge H_1\ge\ldots\ge H_B\ge0 .
\]
At \(\pi=0\) this constraint is vacuous. The point mass at 1 is always feasible. The bounds H need not themselves come from a probability law. There is no extra information, between-field dependence, finite catalogue, change of receiver with follow-up or cost of waiting between visits.

Consider three design classes.

1. **Full adaptation.** Choose each visit as a function of all preceding observations and independent randomness.
2. **Stop at first.** Adaptive, but a field returning a one cannot be visited again.
3. **Fixed.** Preassign all depths independently of the observations. Any reports, including repeated ones, may be used. One can skip visits without reallocating them or gaining information.

The budget B is a hard cap. Let \(R_a,R_s,R_f\) denote the respective minimax mean squared risks. We give their orders with constants independent of the budget and the entire specified envelope. There is no assumption that these envelopes represent observed extraterrestrial populations.

Define
\[
 \bar h_j=\sup_{\mathcal F} h_j(F),\quad
 M=\min\{1\le j\le B:B\bar h_j\le j\},\qquad
 A=\sup_{\mathcal F}\sum_{i=0}^{M-1} h_i(F).
\]
The sum defining A uses **one** F, not pointwise maximization of each term. Define
\[
 d_j(F)=E_F[U(1-U)^{j-1}],\qquad
 D_*=\sup_{\mathcal F}\left\{h_B(F)+\sum_{j=1}^B
                 \min\{d_j(F),\sqrt{d_j(F)/B}\}\right\}.
\]
All quantities depend on B. For fixed F the drops are decreasing. The appended late mass here is handled separately.

**Theorem.** With universal comparison constants,
\[
 R_a\asymp A/B,\qquad R_s\asymp R_f\asymp D_*^2,\qquad
 D_*^2\ \le\ C\log(2B)\,A/B .                                      \tag{1}
\]
The logarithmic ratio is attained in order. For \(H_j=1/(1+j)\), a uniform reference F realizes the envelope. Full adaptation gives order \((\log B)/B\) while either restriction costs order \((\log B)^2/B\) as \(B\to\infty\). This remains a worst-case result over all F subject to the bounds. If the uniform law itself were known to be the eligible distribution then even the first bit would identify the fraction via its expectation.

## 1. Full adaptation

### Upper bound by waiting for a second hit

For \(B\ge8\), plan \(n=\lfloor B/4\rfloor\) independent fields. Visit each once. After a miss, give zero credit and move on. After a hit, count additional visits up to the next hit **including** it or until M additional visits have been made, whichever comes first. The credit Z is this number of additional visits. Average credits, projecting to \([0,1]\). If the plan would run beyond B, stop at B and report \(1/2\).

In the hypothetical uncapped experiment, for \(u>0\),
\[
 P(Z\ge i\mid U=u)=u(1-u)^{i-1},\quad 1\le i\le M,\qquad
 E[Z\mid U=u]=1-(1-u)^M .
\]
These also hold at zero. Conditional on eligibility, \(E Z^2=\sum_{i=1}^M(2i-1)d_i(F)\le2\sum_{i=0}^{M-1}h_i(F)\le2A\) by summation by parts. Thus the raw average has variance at most \(2A/n\) and bias magnitude at most \(M/B\). For \(M>1\),
\[
 A\ge M\bar h_{M-1}>M(M-1)/B,
\]
so \(M^2\le2BA\) in every case. Each hypothetical field costs exactly \(1+Z\) visits and has expected cost at most two. The total exceeds B with probability at most \(8nA/B^2\) by Chebyshev's inequality. Compare squared error with the projected, uncapped experiment and add at most one quarter times this probability. This proves the upper bound. For \(B<8\) use a constant since \(A\ge1\).

The construction deliberately spends more visits on some already detected fields. The conditional mean credit after a first success approaches \(1/u\). Frequent reporters are more likely to be selected but typically require fewer further visits. This is an inverse probability calculation using geometric waiting times. It relies on the conditional law on *both sides* of the first hit.

### Lower bound even if success reveals U

Select \(F\in\mathcal F\) with \(E_F Q(U)\ge A/2\), where \(Q(u)=\sum_{i=0}^{M-1}(1-u)^i\). Let \(b(u)=\eta Q(u)/\sqrt{BA}\) for a small numerical constant, say \(\eta=1/128\). Then \(b\le\sqrt2\eta\) and
\[
 E_F[U b(U)^2]\le \eta^2/B
\]
since \(u Q(u)\le1\). Compare the two unconditional distributions
\[
 \mu=\tfrac12\delta_0+\tfrac14\delta_1+\tfrac14 F,\qquad
 \mu'=\mu+bF-(E_F b)\delta_0.
\]
Both are feasible since for every \(j\ge1\) their unconditional eligible tails are at most \((1/4+\sqrt2\eta)H_j\) and their eligible fractions are at least one half. Their target separation is at least \(\eta\sqrt{A/B}/2\).

Give the exact U to the experimenter at the first success. Further visits to that field then have identical conditional laws under both worlds. In any other field, after \(j-1\) misses the next successful bit and its mark have measure \(\nu/R\) in the first world, with
\[
 \nu(du)=u(1-u)^{j-1}\mu(du),\quad R=E_\mu(1-U)^{j-1}\ge1/2 .
\]
Use \(0^0=1\). The second world has measure \((\nu+\Delta)/R'\), with \(\Delta(du)=u(1-u)^{j-1}b(u)F(du)\) and \(R'=R-V\ge3/8\), where \(V=E_F[b(U)(1-(1-U)^{j-1})]\). The success mass q of \(\nu/R\) satisfies \(q\le2/j,\ 1-q\ge1/2\). By Cauchy–Schwarz,
\[
 \int (d\Delta/d\nu)^2d\nu\le4\eta^2/B,\qquad
 V^2\le(\eta^2/B)E_F[(1-(1-U)^{j-1})^2/U]\le(j-1)\eta^2/B .
\]
Indeed \(\nu\) dominates the F contribution with coefficient \(1/4\), and \(1-(1-u)^{j-1}\le\min\{1,(j-1)u\}\). The success-measure difference is \((\Delta+V\nu/R)/R'\). The integral of its squared density relative to \(\nu/R\) is at most \(2(4\eta^2/B+q V^2)/(R')^2\). Adding the no-hit outcome multiplies this bound by at most \(1/(1-q)\le2\), again by Cauchy–Schwarz. This bounds conditional chi-squared divergence by \(192\eta^2/B\).

Relative entropy is bounded by chi-squared divergence. Conditioning on previous observations, the choice rule and an independent seed adds no information about unseen bits. Apply the entropy chain rule and the [common-mass argument](visit-budget.md) to obtain the lower bound. This proof allows observations in any order across fields.

## 2. A common upper bound under either restriction

There is a deterministic unequal-depth design, using only first successes, with risk \(O(D_*^2)\). Let
\[
 f(x)=
 \begin{cases} x&x\le1/B,\\ 2\sqrt{x/B}-1/B& x>1/B.\end{cases}
\]
This is increasing, continuously differentiable, concave, and comparable within a factor two to \(\min(x,\sqrt{x/B})\). Maximize the functional
\[
 E=h+\sum_{j=1}^B f(d_j)
\]
over the closure of feasible vectors \((h_B(F),d_1(F),\ldots,d_B(F))\). This set is convex and compact. Write \(h^*,d^*\) for a maximizer and E for the maximum. Taking the directional derivative along segments from this maximizer yields
\[
 h_B(F)+\sum_{j=1}^B w_jd_j(F)\le h^*+\sum_jw_j d_j^*\le E,\qquad
             w_j=f'(d_j^*)=\min(1,1/\sqrt{B d_j^*}),
\]
where \(w_j=1\) at zero. Use a constant if \(E\ge1\). Otherwise take the initial segment of indices with \(w_j<1\), assigning \(N_j=\lfloor 1/(E w_j)\rfloor\) fields to reach j on this segment. The d values decrease weakly. Thus the assignment can be nested and uses at most
\[
 \sum_{w_j<1}1/(E w_j)= (B/E)\sum_{w_j<1}\sqrt{d_j^*/B}\le B
\]
visits. Use the projected sum of first-hit proportions among assigned fields as in [I4b](visit-budget.md). The bias magnitude before projection is at most E from omitted dates and the unobserved tail. Variance is at most \(\sum_{w_j<1}d_j(F)/N_j\le 2E^2\). The same procedure works in both classes.

### Relating first reports to probability scales

Partition \((0,1]\) into \(I_l=(\rho_l/2,\rho_l]\), \(\rho_l=2^{-l}\), \(l\ge0\). For a fixed F write \(a_l=F(I_l)\). Set
\[
 T(F)=\sum_{l\ge0}\min\{a_l,\sqrt{a_l/(B\rho_l)}\}.
\]
For each F the expression inside the supremum defining \(D_*\) is at most a universal multiple of \(T(F)\). Indeed on \(I_l\), \(u(1-u)^{j-1}\le\rho_l\exp[-(j-1)\rho_l/2]\). The nonnegative concave minimum function vanishing at zero is subadditive. Sum first over j in each group. The sum of the group drops is at most \(a_l\), while the sum of their square roots divided by \(\sqrt B\) is at most \(C\sqrt{a_l/(B\rho_l)}\) by the geometric series. The tail \(a_l\exp[-B\rho_l/2]\) is bounded by the same minimum up to constants. This direction suffices.

## 3. Why neither restriction can improve the order

Fix any feasible F. Write \(v(u)=\min(1,2u)\). Denote pushforward by v with a subscript +. Use the two unconditional worlds
\[
 \begin{split}
 \mu &=\tfrac12\delta_0+\tfrac14\delta_1+\tfrac18(F+F_+),\\
 \mu'&=\mu+wF-\tfrac12(wF)_+-\tfrac12(E_F w)\delta_0,\qquad
 w(u)=\eta\min\{1,(B\rho_l a_l)^{-1/2}\}\quad(u\in I_l).
 \end{split}                                                       \tag{2}
\]
Use \(\eta=1/512\) here, with any value between 0 and \(\eta\) on empty bins. Both laws are nonnegative. For \(j\ge1\), since \(v(u)\ge u\), the eligible tails in the entire population are at most \((1/4+\eta)H_j\). The eligible fractions exceed or equal one half, so both satisfy the stipulated bounds. The separation is \(\eta T(F)/2\). The subtraction in (2) keeps the contribution to the **first moment** unchanged from every \(u\le1/2\). Without this cancellation many groups of small U could become distinguishable in a short sample.

### Any preassigned lengths, all successes recorded

Suppose one field gets m visits. The count k is sufficient because ordered strings with that count have equal probabilities. Write \(b_k(u)=\binom mk u^k(1-u)^{m-k}\). For \(k\ge1\), the difference of count probabilities is \(E_F[w(b_k(u)-b_k(v)/2)]\), and the baseline probability is at least \(E_F[b_k(u)+b_k(v)]/8\). Terms with zero denominator vanish. By Cauchy–Schwarz the chi-squared contribution from all positive k is at most
\[
 8E_F\left[w^2\sum_{k\ge1}
       \frac{(b_k(u)-b_k(v)/2)^2}{b_k(u)+b_k(v)}\right].
\]
For \(k\ge2\) the inner sum over those k is bounded by the sum of probabilities of at least two successes, at most \(\min(2,\binom m2(u^2+v^2))\). For \(k=1\) the summand is at most \(|b_1(u)-b_1(v)/2|\). This is at most \(m(m-1)u^2\) for \(u\le1/2\), using the derivative of the power, and bounded by 2 for all u. Thus the bracketed sum in bin l is at most \(5\min(1,(m\rho_l)^2)\). The zero count adds at most the positive-count contribution since it has baseline mass at least one half. Therefore total chi-squared is bounded by
\[
 \frac{80\eta^2m}{B}\sum_l\min(m\rho_l,(m\rho_l)^{-1})
 \ \le\ \frac{320\eta^2m}{B}.
\]
For any preassigned schedule the relative entropies add conditionally on the independent seed and the total cost is at most B. This proves the required lower bound for \(R_f\).

### Any adaptive procedure stopping after a first success

Write \(g_j(u)=u(1-u)^{j-1}\), \(p_j=E_\mu g_j\), \(\Delta_j=E_F[w(g_j(u)-g_j(v)/2)]\). For nonzero \(p_j\) the same weighted Cauchy–Schwarz argument gives
\[
 \frac{\Delta_j^2}{p_j}
 \le8 E_F[w^2 |g_j(u)-g_j(v)/2|]
 \le144\eta^2/B .
\]
For the last inequality, in bin l the absolute difference divided by \(\rho_l\) is at most \(\min(j\rho_l,2e^{-(j-1)\rho_l/2})\). For the small rates use cancellation and the power derivative as before. For \(u>1/2\) the bin has \(\rho_l=1\) and the bound by \(j\rho_l\) is automatic. At \(j=1\) sum \(\rho_l\). Otherwise the dyadic sum over \(j\rho_l\le1\) is at most 2, and that over larger arguments at most 16 using \(2e^{-j\rho_l/4}\le8/(j\rho_l)\).

After \(j-1\) misses, with baseline remaining mass R and alternative \(R'=R-V\), \(V=\sum_{i<j}\Delta_i\), Cauchy–Schwarz gives \(V^2\le144(j-1)\eta^2/B\). The baseline conditional success probability \(q=p_j/R\) satisfies \(q\le2/j,\ 1-q\ge1/2\). Its change is \((\Delta_j+qV)/R'\), \(R'\ge3/8\). Therefore the conditional chi-squared divergence is at most \(12300\eta^2/B\), including zero when \(p_j=0\). No post-success probabilities enter the calculation. The conditional entropy sum is at most \(12300\eta^2<1/8\), proving the lower bound for \(R_s\). For both restrictions let F approach the supremum defining \(D_*\) and use the probability-scale comparison.

## 4. Boundary cases and maximum gain

A short direct bound suffices for the final inequality in (1). For each F, beyond M all terms including \(h_B(F)\) sum to at most \(h_M(F)\le M/B\). Through M use
\[
 \sum_{j=1}^M\sqrt{d_j(F)/B}
 \le\sqrt{\frac{\sum_{j\le M} j d_j(F)}B\sum_{j\le M}\frac1j}
 \le\sqrt{(1+\log M)A/B}.
\]
Together with \(M^2\le2BA\), this proves the maximum gain bound.

If one feasible law attains H for every j, it maximizes the sums defining A and \(D_*\). For the latter, order the drops from first to last, treating the last unobserved mass separately. The supporting slope of the concave minimum at each drop increases weakly along this sequence (take the same slope throughout any ties), and put slope 1 on the unobserved tail. Summation by parts then bounds the change to another feasible F by zero since every later tail is weakly smaller. This includes \(H_j=(1-e)^j\) from a point mass, and \(H_j=(1+j)^{-\alpha}\), \(\alpha>0\), from \(U=1-e^{-Y}\) with Y gamma of shape \(\alpha\) and rate one, by the defining gamma integral.

For power-law silence, \(M\asymp B^{1/(1+\alpha)}\) and \(A=\sum_{i=1}^M i^{-\alpha}\). Thus full adaptation costs order \(B^{-2\alpha/(1+\alpha)}\) in squared risk for \(\alpha<1\), \((\log B)/B\) for \(\alpha=1\), and \(1/B\) for \(\alpha>1\). Under either restriction the same rates hold except at 1, where \(d_j=1/[j(j+1)]\) gives the extra logarithm. Constants for these comparisons may depend on the fixed exponent. The geometric case has no such gain, in agreement with [I4b](visit-budget.md). No evidence for either tail shape in another biosphere is implied.

The upper argument in §1 used a geometric waiting law given U. Its unconditional *credit* identity has a considerably broader [stationary form](stationary-visits.md). The one-sided alternatives and the use of second hits are critical to these bounds. False positives, selection by known covariates, depletion by observation, interference between fields or an unknown nonstationary temporal trend can all change the problem.
