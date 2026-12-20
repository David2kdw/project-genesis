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
