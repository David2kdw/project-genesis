# How often can the preferred timing change?

[Model and notation](ages.md) · [Study design](../../research/design/D-tolerance.md) · [Certified signs](../../results/ages/switches.csv)

Mean squared error is useful for analysis but a process might persist only when its response lands in a permitted interval. Even holding the reading rules fixed, a change in tolerance can change the preference between two acquisition schemes more than once.

## A sharp finite bound

Use the Brownian model with identity site covariance and independent normal instrument noise of variance \(s>0\). Each edge has the same marginal age law on \(k\) distinct nonnegative finite times. Under S, all records have the same age and use the ordinary unit flow \(f_0\). Under an alternative, allow **any** coupling of the ages and any finite set of linear weights chosen using timing metadata independent of the physical increments and measurement noise. Each such flow must satisfy (1) in the [model](ages.md). Hold these rules fixed as the success tolerance \(w\) varies. Define
\[
 D(w)=P_{\rm alt}(|\text{error}|\le w)-P_S(|\text{error}|\le w).
\]

**Theorem.** Either \(D\) is identically zero, or it has at most \(2k-2\) zeros on \(0<w<\infty\), counting multiplicity. For every \(k\ge 2\) this many strict switches can occur even with iid ages on the same five-site ring, both with fixed ordinary weights and with optimal weights conditional on exact ages. The construction allows arbitrarily rare ages and arbitrarily large separations of time scales.

**Proof of the upper bound.** Conditional on a weight and age mask the error is Gaussian, centered and with some positive variance \(v\). Let \(c_v\) be the difference of the two probability masses at that variance. Combine equal variances and discard zero coefficients. If none survive, the success laws coincide. Otherwise
\[
 D'(w)=\sqrt{2/\pi}\sum_v c_v v^{-1/2}\exp(-w^2/(2v)).
\]
Order terms by increasing \(v\). Negative coefficients can occur only at the \(k\) shared variances \(sR+2t_i\). By (4), every alternative variance is at least \(sR+2t_{\min}\). All edges are present through the youngest age, and the squared flow norm is at least \(R\). Thus the coefficients have at most \(2k-1\) sign changes. If the first sign is positive there are at most \(k-1\) possible negative positions left.

For completeness, a sum of exponentials with strictly increasing real exponents and nonzero coefficients has no more real zeros, counted with multiplicity, than the sign changes in its coefficients. Divide by the lowest exponential. The derivative loses the first term and preserves the signs of the others. By Rolle's theorem it has at least the number of zeros of the original sum minus one. When the first two signs agree, the divided function initially moves away from zero as the variable increases from \(-\infty\), so there is an extra derivative zero before its first root. Induction proves the claim. This is the generalized Descartes argument, applied here with variable \(w^2\). Restricting to positive \(w\) preserves multiplicity.

Finally \(D(0)=D(\infty)=0\). For \(r>0\) positive zeros counting multiplicity, the derivative has at least \(r+1\) positive zeros, including one before the first and one after the last. The latter follows from the limit zero and analyticity. Thus \(r\le 2k-2\). An infinite sequence of zeros would also violate the finite derivative bound. The argument includes a tangency as at least two zeros. ∎

If \(s=0\), a mass at zero variance can contribute a constant on the positive half-line. When its difference is nonzero, one negative location (the shared variance zero) is removed from the derivative and there are at most \(2k-2\) derivative sign changes. The possible loss of the initial Rolle zero then still permits the same bound. If there is no difference in atoms at zero, apply the original endpoint argument. Optimal flows need not be unique with singular noise. The theorem with strictly positive \(s\) suffices for the examples.

## Why the bound can be attained

Take two internally disjoint routes from 0 to 1, of three and two edges. Set \(s=1/8\). A flow sends \(x\) over the longer route and \(1-x\) over the shorter. Its static optimum is \(x=2/5\), with \(R=6/5\). Start with ages zero and one equally likely, shared or iid. A binary mask of old edges produces two vectors \(a,b\) of endpoint differences summed over old edges on each route, oriented along that route. The conditional variance is
\[
 s[3x^2+2(1-x)^2]+\|xa+(1-x)b\|^2.
\]
For fixed weights use \(2/5\). For tagged weights minimize this parabola. [All 32 rational values](../../results/ages/pentagon.csv) give a negative \(D\) at a small width and a positive one at an intermediate width for each rule, with a negative tail. See [intervals](../../results/ages/README.md) for certificates bracketing both zeros. In particular the mask 10111 (first three bits for the long route) leaves both endpoints old and a gap along the longer route. Its variance is \(s[3x^2+2(1-x)^2]+2+2x^2\), strictly above the largest shared variance \(sR+2\) even after minimizing. A centered normal of strictly larger variance has a tail eventually larger by an arbitrarily large factor.

Suppose \(k\) ages including zero have been chosen so both rules have \(2k-2\) switches. For each, select a finite alternating sequence of strict signs starting and ending negative. Add a new age \(L\) with probability \(q\), multiplying all old probabilities by \(1-q\). With probability at least \(1-5q\) the iid alternative draws no new age, and in that event its law is unchanged. For the shared design that probability is \(1-q\). Choose \(q>0\) sufficiently small to preserve **all** old signs, uniformly in \(L\). The readers conditional on times and the ordinary fixed reader do not depend on the marginal probabilities.

Consider \(w=2\sqrt L\) and first take \(L\) large. Write \(H(v)=P(|N(0,v)|>2)\), \(H(0)=0\). The shared miss probability tends to \(qH(2)\). Under iid ages, no new age gives a vanishing contribution. With exactly one such record, the variance divided by \(L\) approaches \(2 f_{0e}^2\) for ordinary weights. For tagged weights it tends to zero since the other route avoids that record at bounded cost. The probability of two or more new ages is at most \(10q^2\). Hence for both readers the limiting lower bound on \(D(2\sqrt L)\) is
\[
 q\,[H(2)-5H(2(3/5)^2)]-10q^2 .
\]
The bracket is positive. For the standard normal upper tail \(Q(t)\), integration by parts bounds it above by \(\phi(t)/t\) and below by \(\phi(t)t/(1+t^2)\). At \(t=\sqrt 2\) this gives \(5Q(5t/3)/Q(t)<4.5e^{-16/9}<1\). Reduce \(q\) further as needed and take \(L\) large enough for strict positivity beyond the old sign sequence.

The specific mask 10111 using only the oldest and zero ages still has positive probability. Its variance is \(s[3x^2+2(1-x)^2]+L(2+2x^2)\), greater than \(sR+2L\) for every \(x\), since \(x=0\) and \(x=2/5\) cannot hold together. The far tail is again negative. This adds two switches, attaining the upper bound for both readers with the same marginal age law. Induction completes the construction. ∎


## Scope and numerical checks

The argument bounds switches of a **difference of Gaussian scale mixtures**. The graph enters via the common minimum and the attainability construction. Different optimal weights at each tolerance, continuous tag distributions inducing infinitely many variance values, selection on unobserved field changes, biased records and nonnormal errors can defeat the finite-sum argument. The theorem is an existence and limitation result. The universal quantifier applies to this observation model, never to the tasks or values of other systems.

The [certificate program](../../experiments/gaussian_bounds.py) bounds
\[
 J(q)=\int_0^{\sqrt q}e^{-t^2/2}dt
 =\sqrt q\sum_{j=0}^n\frac{(-q/2)^j}{j!(2j+1)} + E_n .
\]
For \(q\le400\), the absolute remainder is bounded by the magnitude of the first omitted term including \(\sqrt q\), by the Taylor remainder of the integrand. Recurrences for the unsigned coefficients, sums and square root round outwards on a mesh \(10^{-230}\), with \(n=1150\). The tail from 20 to infinity is at most \(e^{-200}/20<10^{-86}\) using \(e>2.7\). For \(q>400\), use the same bounds as for \(J(\infty)\). Ratios \(J(w^2/v)/J(\infty)\) and finite mixtures are again rounded outwards. All signs in the table are checked on the integer bounds, including a change of order near a miss probability of \(2.26\times10^{-36}\). Double precision root search only helps choose candidate brackets.

In the exploratory floating-point scan, roots defined by a sign changing to a rounded zero could appear where both survival probabilities underflow. The final negative tail in the proof is decided by the maximum variance. A search for a numerically vanishing tail is unreliable. Even the exact existence of a switch says nothing about its empirical resolvability.
