# I4f · Exact finite risk benchmarks under a visit budget

[Plan](../../research/design/I-exact-risk.md) · [First hits](visit-budget.md) · [Return hits](stationary-visits.md)

These are worst risks for two specified **raw** averages before projection to the unit interval. They are upper bounds for the implemented projected estimates, sometimes loose. They are not minimax risks over all possible statistical methods. With an estimator one can actually use, the bounds give finite comparisons without tuning unknown constants from asymptotic orders. The two families apply to different temporal models.

## 1. Any nested first-hit design under H

Let \(N_1\ge\cdots\ge N_J\ge1\) be the counts of fields followed for **at least** j visits. The cost if every visit is made is \(\sum N_j\le B\). Define
\[
 F_j=P(j\le T\le J),\quad p_j=P(T=j)=F_j-F_{j+1},\quad F_{J+1}=0,
 \quad w_j=1/N_j,\quad w_0=0,\quad z=\pi-F_1.
\]
Here an ineligible field has first hit \(T=\infty\), and \(z\) is the *unconditional* fraction eligible but still silent at J. Compute \(\widehat\pi=\sum X_j/N_j\), with \(X_j\) the number of first hits on date j among the first \(N_j\) fields. For \(j<k\), the covariance of \(X_j/N_j\) and \(X_k/N_k\) equals \(-p_j p_k/N_j\), since the shared \(N_k\) fields cannot give both first hits. Thus, with \(V(x)=x(1-x)\),
\[
 \begin{split}
 R &= z^2+\sum_{j=1}^J w_j[p_j-p_j^2-2p_j F_{j+1}]\\
   &= z^2+\sum_{j=1}^J(w_j-w_{j-1})V(F_j).                           \tag{1}
 \end{split}
\]
This includes the common-depth ever-positive estimator as \(N_1=\cdots=N_J\).

At fixed \(\pi,z\), the restrictions are \(0\le z\le\pi H_J\), \(F_1=\pi-z\), decreasing nonnegative F, and \(F_j\le\pi H_{j-1}-z\) for \(2\le j\le J\). They are sufficient. Assign the above \(p_j\) early hits, z first hits at \(J+1\) and the remaining mass to ineligible fields. No later positive events are required. With nonnegative weight increments (1) is maximized simultaneously by
\[
                  F_j=\min(1/2,\pi H_{j-1}-z),\qquad j\ge2.
\]
As a function of z the resulting risk is piecewise quadratic with continuous first derivative. Its second derivative wherever defined is at least \(2(1-w_J)\ge0\). It is convex, so only \(z=c\pi\), \(c=0,H_J\), need be considered. At either choice the result is piecewise quadratic in \(\pi\in[0,1]\), with breaks at \(1/[2(H_{j-1}-c)]\) for \(j\ge2\) when inside this interval. Check all endpoints and all interior concave maxima. The breakpoints are ordered, so a scan accumulating quadratic coefficients takes linear time. The returned values include a worst-case law. The construction is exact in real arithmetic.

For a single common depth m and \(n=\lfloor B/m\rfloor\) fields, the same result reduces to maximizing
\[
             \pi^2 c^2+\pi(1-c)[1-\pi(1-c)]/n
\]
at \(c=0,H_m\). The estimate itself is already in the unit interval, so this risk is attained even after projection. It suffices to consider these largest possible n because decreasing variance cannot increase worst-case loss.

## 2. Realizing the second-hit estimate exactly within budget

Following a first hit, Z counts additional visits through the next one up to M. A miss on the initial visit instead gives zero immediately. For \(M>1\) let \(n=\lfloor B/2\rfloor\) (requiring \(B\ge2\)), and for \(M=1\) set \(n=B\). Let S be the sum of n such independent credits in a hypothetical uncapped experiment.

**The projected estimate \(\min(1,S/n)\) can be obtained without any budget overflow.** For \(M=1\) the first bit already gives the credit. Otherwise stop as soon as accumulated credit reaches n and report one. Charge each additional observation to one credit as it occurs, including the second detection. At most n initial visits and n additional visits will ever be made. All credits are nonnegative so the output agrees pathwise with the projected hypothetical result. This replaces the earlier constant fallback used to prove order bounds. It requires no stationarity. One can skip the final visit at the cap M when the credit is already known.

For a stationary eligible law with silence probabilities h, \(E Z=\pi(1-h_M)\) and \(E Z^2=\pi Q\), with
\[
          Q=2\sum_{j=0}^{M-1}h_j-1-(2M-1)h_M.
\]
Both follow from the [return identity](stationary-visits.md). The raw risk is
\[
          R=\pi^2 h_M^2+\frac{\pi Q-\pi^2(1-h_M)^2}{n}.             \tag{2}
\]
For any cap M this is bounded by \(C_M^2+(2\sum_{j<M}C_j-1)/n\) with C the greatest convex minorant of the upper bounds through B, without appending zero. This gives a simple rule for choosing M. A sharper supremum can also be found in linear time per cap.

## 3. A sharp stationary benchmark

Write \(c=h_M\in[0,C_M]\), \(d_i=C_{i-1}-C_i\). At fixed c maximize (2) by taking the greatest convex minorant of \((C_0,\ldots,C_{M-1},c)\). It keeps a prefix through i and then connects to c by a straight segment, where i is the largest \(1\le i<M\) satisfying
\[
                          c_i=C_i-(M-i)d_i\le c
\]
or zero if none qualify. Indeed the slope on the final segment is at least the last retained incoming slope when there is one, and at most the first omitted outgoing slope. The latter statement follows from \(c\le c_{i+1}\), extending the definition by \(c_M=C_M\). Convexity puts the chord below the remaining upper constraints in this construction. Any admissible curve through the endpoint lies below it. The extension \(\max(0,C_j-C_M+c)\) after M preserves convexity because the final drop into c is at least \(d_M\). This gives an admissible stationary curve or a uniform limit thereof by the finite-period construction in I4d. In the latter case the result below is a supremum.

The \(c_i\) increase weakly. Between their successive values,
\[
 \sum_{j<M}h_j=\sum_{j<i}C_j+\frac{M-i+1}{2} C_i+\frac{M-i-1}{2}c
\]
is affine in c. For fixed \(\pi\), (2) is then convex in c with quadratic coefficient \(\pi^2(1-1/n)\). Hence only zero, \(C_M\) and interior breaks need be checked. At each, maximize the quadratic in \(\pi\) as above, retaining the curve and fraction. This is for the stationary class. Each extremal curve can be approximated by a randomly phased mixture of periodic signals. It need not be attained by a binomial mixture with conditionally independent repeats.

## 4. Numerical use

The algorithms take the upper bounds as specified inputs. They do not estimate H by treating a finite set of misses as definitive. Projecting a first-hit sum that exceeds one or ending the return experiment early after enough credit has accumulated changes the risk relative to (1) or (2), not the assumed population. Simulations should compute the projected loss separately. When checking schedules for small B, integer partitions represent all possible nested depth profiles with a given total cost, with no optimization over the estimator itself.
