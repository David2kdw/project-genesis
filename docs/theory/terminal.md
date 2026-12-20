# An age-dependent transfer through the last occupied position

[Question and timing](../../research/design/H-terminal.md) · [Prism transfer](prism.md) · [Near-critical reference](moving-gap.md)

This proposed extension concerns the symmetric start of the **same six-label count process** as H4d, with a single growing contrast, fixed microscopic settings and \(\Delta_K\downarrow0\) from the subcritical side. It describes probabilities at observation dates, including ages that are too early for the approximation by the long-lived share alone. An additive error in probability even uniformly over ages does not control the lifetime mean.

## Prediction

Let \(A\) count **viable tickets** made by one user assigned to a blank mark, before competition for seats. Write \(a=E A\in(0,1)\) and \(d=\Pr(A=2)\). The probability of a nonempty generation i for the ordinary branching process with this offspring law, started from one, satisfies
\[
 p_0=1,\qquad p_{i+1}=a p_i-d p_i^2,\qquad
 c_b=\lim_{i\to\infty}a^{-i}p_i=\prod_{i\ge0}(1-d p_i/a)>0.         \tag{1}
\]
The recursion is the generating-function identity using \(A\in\{0,1,2\}\). Each \(p_i\le a^i\), \(d/a\le1/2\), so the product converges. The relative loss from truncating the product after i factors is at most \(d a^{i-1}/(1-a)\).

For a standard normal Z let \(v_K=\min\{1,\sigma_s|Z|/\sqrt K\}\). Denote by \(n_j(v)\) the **unrounded deterministic density** on the [prism slice (1)](prism.md) at the actual B, starting with both densities \(\theta\), current bias v and previous bias zero. Then for some \(c_0>0\) the following absolute approximation holds for integer j:
\[
 \sup_{0\le j\le e^{c_0 K}}
 \left|\Pr(T>j)-E_Z\{1-\exp[-c_b K n_j(v_K)]\}\right|\to0.          \tag{2}
\]
T is time to zero. In (2) the only quadrature is over a standard half normal. The factor \(c_b\) represents clustering in the last surviving families. Taking it to be 1 ignores the difference between final individuals and surviving families. The random bias and the family survival correction apply at different times.

## A low-density lemma

Use current and preceding label densities \(x,y\), their totals \(n,m\), and the deterministic map F in [H4b](critical-graphs.md). In a small rectangle of totals at most b, uniformly in the parameters under consideration,
\[
 F(x,y)=a x+R(x,y),\quad
 \|D R(x,y)\|\le C(n+m),\quad
 \mathbf 1^\top F(x,y)=a n[1+O(n+m)] .                            \tag{3}
\]
Here b denotes a small density bound, separate from the reading coefficient. These estimates follow from smoothness at zero and the explicit factor of current density in each component. Use the sum norm. Choose b small enough that \(a+C b\le r_0<\sqrt a<1\) with \(r_0>a\) bounding the deterministic and stochastic conditional mean ratios of the total. This last assertion follows before placement by averaging viable tickets. Decrease b also to keep the relative error term in (3) below 1/2. Consider a deterministic pair there with current total at least a fixed positive lower bound, and the stochastic pair within \(o_p(1)\) of it, both totals at most b with probability tending to one. The deterministic pair may depend on past observations but cannot depend on future draws. We prove (2) from this point with the corresponding deterministic path, uniformly over **all** remaining dates.

For the deterministic totals,
\[
              0<c\le n_i/a^i\le C,
     \qquad n_{i+l}/(n_i a^l)=1+O(a^{i-1}) \quad (i\ge1) .            \tag{4}
\]
Indeed \(n_i\le b r_0^i\), so the relative errors in (3) are absolutely summable. The first bound follows by taking logs of their product. Using the improved bound in that product gives the second.

Let \(X_i\) be the stochastic total count from the start of the rectangle. Stop when a total exceeds \(bK\). While unstopped, a one-step exit has exponentially small probability by concentration with a fixed margin. The expectation of \(X_i\) with the still-in-rectangle indicator, including zero counts, is at most \(bK r_0^i\). For stochastic label densities write the next vector as F at the actual pair plus an error \(\xi_{i+1}\). Conditionally its expected norm is at most
\[
                    C(\sqrt{X_i}/K+1/K).
\]
The mean error is the uniform \(O(1/K)\) in the [one-step bound](critical-graphs.md). For the centered term one can reveal only the \(X_i\) assigned sites, the ticket draws and placement of at most \(2X_i\) tickets. The permutation exposure has bounded differences by transposition. Given the tickets, the seated total has variance \(O(X_i)\) by bounded differences for first occupancy and conditional concentration of retry occupancy, whose conditional mean is Lipschitz in the first count. Conditional on total seating, the winners are a uniform subset with component variances \(O(X_i)\). For the response to the tickets, the expected seated vector is Lipschitz in the input counts. This follows either by the uniform subset formula or coupling a single extra ticket with first and retry offers, changing a bounded number of winners. This yields the conditional \(O(X_i)\) count variance used here.

Set \(L=|\log a|\), \(i_K=\lfloor 2\log K/(3L)\rfloor\). Up to this time the probability of an exit is negligible. The expected sum of the scaled errors, with indicators of no prior exit, is at most
\[
 C\sum_{i<i_K} a^{-i-1}(r_0^{i/2}/\sqrt K+1/K)=o(1)
\]
since \(\sqrt{r_0}/a<a^{-3/4}\). The unscaled sum of actual densities up to this time is tight by the stopped expectation. Let \(D_i\) be the norm of the difference of the current vectors divided by \(a^i\) and use the preceding vector for \(D_{-1}\). By (3),
\[
 D_{i+1}\le D_i+C M_i\max(D_i,D_{i-1})+a^{-i-1}\|\xi_{i+1}\|,
\]
where \(M_i\) is the sum of the actual and reference totals in both layers. The fixed inverse powers of a are in C. Since \(\sum M_i=O_p(1)\), iteration on the running maximum gives \(\max_{i\le i_K}D_i=o_p(1)\). In particular, by (4), there is activity through \(i_K\) with probability tending to one and \(X_{i_K}=K n_{i_K}(1+o_p(1))\). Both layer counts there are bounded by \(C K^{1/3}\) with high probability.

From this point couple to independent families using blank assignments and no losses at placement. The first disagreement requires a marked assignment or a collision of viable first offers. With current and previous family totals U,V the conditional probability is at most \(C(UV+U^2)/K\), including sibling collisions. This follows by a union bound and the fact that no loser retries if the first offers are distinct. For M initial families the sum of their squared total counts in expectation over all generations is at most \(C(M^2+M)\), by the subcritical mean and variance recursion. Use \(2UV\le U^2+V^2\) and include the preceding count at the switch. The probability of ever disagreeing is \(O(K^{-1/3})\) on the stated bounded-count event.

At remaining age l, survival of this forest has probability \(1-(1-p_l)^{X_{i_K}}\). For bounded l both this and the expression in (2) tend to one. For \(l\to\infty\), \(-\log(1-p_l)\sim c_b a^l\). By (4) the exponent in the extinction probability is asymptotic in relative error to \(c_b K n_{i_K+l}\). A relative error tending to zero in a positive exponent gives a uniform absolute error tending to zero after exponentiation with negative sign. This holds also as the exponent tends to zero or infinity. Bounded convergence and the arbitrary sequence of remaining ages give the low-density lemma. Only absolute accuracy has been asserted.

## Joining the early and late regimes

Take subsequences of \(W_K\) as in [H4c](moving-gap.md). Use the same balanced departure N and response \(l_N\). In the bounded case, take the signed variable \(A_K\) from the first half of the reference passage in [H4d](prism.md). Reflect the triangles if necessary. The transfer proof, excluding arbitrarily small probability near the separating bias and at large amplitudes, compares the full two-layer state with the deterministic slice starting at \(\min(1,|A_K|/\sqrt K)\). At \(N-L_0\), for sufficiently large fixed \(L_0\), the error is \(o_p(1)\), and both histories have remained near positive density up to then. The terms controlled only outside small exceptional sets in that argument incur at most their probabilities here.

The compactness argument of H4d gives a fixed number of subsequent updates, depending on the exclusion tolerance, sufficient for the deterministic paths on the lower side to reach the interior of the rectangle in (3) with both totals bounded below by positive constants. Choose the target smaller than b and allow further fixed updates, using invariance of the rectangle. Upper paths reach a common region of positive persistence with strict margins. Finite-step concentration transfers these comparisons to the stochastic states. The comparison class is determined by the past before these continuations. Failure probabilities after the comparison date can be bounded on the whole retained compact set. No conditioning on a future survival event is needed. For upper paths choose \(c_0\) strictly below the exponential persistence constant of the fixed protected region. Both survival and the integrand tend to one through the allowed horizon. For lower paths apply the low-density lemma. For earlier ages use positivity through the comparison date. Send the exceptional probabilities to zero.

Finally \(A_K\Rightarrow N(0,\sigma_s^2)\), with convergence uniform for distribution functions by continuity of the limiting law. The integrand at any age is increasing in the absolute initial bias on the slice, and lies in \([0,1]\). The discrepancy in its expectations is bounded by the supremum distance between the two absolute-amplitude CDFs, even for K-dependent ages. This gives the stated Gaussian average.

If \(W_K\to-\infty\), the same argument uses the balanced trajectory to N. Its stochastic error is \(o_p(1)\) by the scaled gain estimate, and every bounded Gaussian amplitude gives the same approximation there since \(l_N/\sqrt K\to0\). All retained paths then reach the low rectangle. If \(W_K\to+\infty\), the high probability persistence argument already applies. The deterministic slice at initial bias \(C_0/l_N\) in the upper comparison of H4d stays bounded away from zero until entering the high region and thereafter. The probability that \(v_K\) is smaller than this bias tends to zero. Monotonicity gives the same conclusion for the integral. This proves (2).

## The leading observation age can be too early

For \(W_K\) bounded, write \(H=1/(2J)+1/|\log a|\). The balanced passage time in [H4c (1)](moving-gap.md) satisfies
\[
 F_K=\frac{\log K}{2J}+
            \frac{\nu}{J\kappa}\log\log K+O(1),
\]
because \(J F_K-\nu\log(1/h)/\kappa=\tfrac12\log K+O(1)\) implies \(1/h\) is of order \(\log K\). On the short branch the remaining times are therefore concentrated to tight errors about
\[
                  H\log K+\frac{\nu}{J\kappa}\log\log K .            \tag{5}
\]
More precisely, one can condition on loss by \(2H\log K\) since its probability stays bounded away from zero and the retained lower class reaches the small rectangle at \(F_K+O(1)\). Apply the low-density lemma and (4), or the tight time estimate in H4c. An upper-class loss before that date has vanishing probability. Consequently **survival at \(\lceil H\log K\rceil\) tends to one**, even when survival at twice that date tends to an interior probability. A coefficient of the second term strictly below or above \(\nu/(J\kappa)\) selects survival 1 or \(P_K+o(1)\), respectively. This concerns unrounded asymptotic tuning with bounded competition. It does not assert monotonicity along a finite grid, and large additive constants or integer timing can matter. Equation (2) uses actual deterministic propagation to avoid estimating those constants.
