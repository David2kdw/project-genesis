# A finite schedule of thermal contacts

[E3 design](../../research/design/E-finite.md) · [E1](reserve.md) · [Prior work](../../literature/notes/engines.md)

In E1 the return to degeneracy required an ideal slow operation. This version uses \(J\ge1\) distinct opportunities to interact with fresh thermal degrees of freedom. They are supplied in the required equilibrium laws, independently at each opportunity. One ideal realization is to present an identically configured equilibrium system at each stage and swap states without work. Maintaining that external service, the timing, and the choice of Hamiltonians are outside the model. Waiting a finite time in a generic bath need not give an exact reset. No claim about elapsed seconds follows.

All settings are committed before seeing the innovation \(Y\sim P\), with \(P\) strictly positive. Use \(M=J+1\) and interior probability vectors \(x_1,\ldots,x_J\) at the quench stages. The terminal setting is \(x_M=u\), uniform. The total work before paying the cycle load is
\[
 W=\ln(d x_{1,Y})+\sum_{j=1}^{M-1}\ln\frac{x_{j+1,Z_j}}{x_{j,Z_j}},
 \qquad Z_j\sim x_j
\]
where the draws are independent. The first term is the work on the information-bearing input, the rest accounts for changing the levels after the swaps. Each term in the sum has nonpositive mean and possibly large fluctuations. There is no within-cycle feedback.

## A directed path problem

Use \(z\ge0,\ \beta=1+z,\ \alpha=1/\beta\), and \(x_0\propto P^\alpha u^{1-\alpha}\). The Rényi divergence is \(D_\beta(a\|b)=\ln\sum a_i^\beta b_i^{1-\beta}/(\beta-1)\) with KL at 1. The certainty equivalent, including its continuous extension to expected work at \(z=0\), is
\[
 \Phi_z=-\frac{\ln E e^{-zW}}{z}
  = D_\alpha(P\|u)-\sum_{j=1}^M D_\beta(x_{j-1}\|x_j). \tag{1}
\]
Multiply the independent negative exponential moments. For the initial term factor out \((\sum P_i^\alpha u_i^{1-\alpha})^\beta\), leaving \(\sum x_{0,i}^\beta x_{1,i}^{-z}\). Each subsequent moment is the exponentiated divergence indicated in (1). At zero the mean loss of each step is the corresponding KL divergence. The expected work problem and the lifetime problem therefore have *different endpoints as well as different costs*.

**Claim.** For any interior endpoints and \(\beta\ge1\), the sum of \(M\) directed divergences in (1) has exactly one critical path. It globally minimizes that sum. Every pairwise log ratio on it is monotone between its endpoint values, strictly so when those values differ. Extra steps strictly improve the optimum for distinct endpoints. These are results for a freely chosen *probability simplex*. An externally constrained family of Hamiltonians can have different behavior.

### Interior stationarity

Use logits \(l_j\) with last coordinate fixed at zero, \(x_j=\mathrm{softmax}(l_j)\), \(A(l)=\ln\sum_i e^{l_i}\). Write \(V(x)=\mathrm{diag}(x)-xx^\top\), using its principal block on free coordinates when computing Hessians. It is positive definite on the free coordinates. The objective is smooth and proper on this Euclidean space. Along any unbounded sequence a subsequence approaches a boundary component of at least one probability vector. At the first such index the preceding limit has full support. Thus the incoming divergence blows up, using \(D_\beta\ge D_1\). A minimizing path exists in the interior.

When \(z>0\) an edge contributes
\[
 \frac{A(\beta l_{j-1}-z l_j)-\beta A(l_{j-1})+z A(l_j)}{z}.
\]
Let \(r_j=\mathrm{softmax}(\beta l_{j-1}-z l_j)\). The gradient at an internal node is \(x_j-r_j+\beta(r_{j+1}-x_j)/z\). Its vanishing is equivalent to
\[
 \beta r_{j+1}=x_j+z r_j. \tag{2}
\]
At \(z=0\) the gradient is \(x_j-x_{j-1}+V(x_j)(l_j-l_{j+1})\). Each expression sums to zero over coordinates, so the last equation is redundant.

### Uniqueness without assuming global convexity

In the Hessian the off-diagonal block on edge \(j\) is \(-\beta V(r_j)\). At any critical point the diagonal at \(j\), less \(\beta[V(r_j)+V(r_{j+1})]\), is
\[
 \frac{\beta V(r_{j+1})-V(x_j)-z V(r_j)}{z}
 =\frac{(x_j-r_j)(x_j-r_j)^\top}{\beta}. \tag{3}
\]
The second equality follows by expanding (2) as a mixture covariance. At \(z=0\) put \(r_j=x_{j-1}\). The limit of the first expression at fixed logits is
\(V(x_j)+dV_{x_j}[V(x_j)(l_j-l_{j+1})]-V(x_{j-1})\).
At stationarity the derivative direction is \(x_{j-1}-x_j\), yielding exactly the right side of (3). Consequently the Hessian quadratic form at **every** critical point is a positive sum of squared differences with matrices \(\beta V(r_j)\), plus nonnegative diagonal terms. Both endpoints are fixed. The Hessian is positive definite.

For completeness, this local calculation plus properness implies uniqueness. Run ordinary negative gradient flow from any interior logit sequence. It stays in a compact sublevel set, exists for all positive times, and its limit set consists of stationary points. Indeed the squared gradient has finite integral and is uniformly continuous on this trajectory, so tends to zero. Critical points in that sublevel are isolated by the Hessian test and form a closed, hence finite, subset. The limit set is connected by nested closures of continuous trajectory tails and thus a singleton. Each strict nondegenerate minimum attracts a neighborhood, and continuous dependence makes its whole basin open. Disjoint nonempty open basins cannot partition the connected logit space. There is only one critical point.

### Monotonicity and the number of steps

At a weak local maximum of \(x_{j,i}/x_{j,k}\), the corresponding ratio in \(r_j\) is at most that in \(x_j\), whereas the ratio in \(r_{j+1}\) is at least that in \(x_j\). By (2) both must equal the central ratio and the neighboring \(x\) ratios must coincide with it. The minimum argument is identical with signs reversed. At \(z=0\), divide the gradient equation coordinatewise by \(x_j\) and subtract coordinates \(i,k\). One obtains
\[
 \frac{x_{j-1,i}}{x_{j,i}}-\frac{x_{j-1,k}}{x_{j,k}}
  = \ln\frac{x_{j,i}}{x_{j,k}}-\ln\frac{x_{j+1,i}}{x_{j+1,k}} .
\]
The same signs force equality. This proves monotonicity and excludes a flat step on any nonconstant ratio. Inserting a duplicate node never increases the objective. It violates strict monotonicity for at least one ratio if the endpoints are different, hence the improvement from optimizing the additional step is strict.

### A leading finite-step correction

Let \(C_M(\beta,x_0,u)\) denote the minimum path cost in (1) and
\[
 L=2\arccos\sum_i\sqrt{x_{0,i}u_i}.
\]
For fixed positive endpoints and \(\beta\ge1\),
\[
 C_M=\frac{\beta L^2}{2M}+O(M^{-2}). \tag{4}
\]
The Fisher metric is \(\sum_i dx_i^2/x_i\), the ordinary spherical metric after mapping \(x\mapsto2\sqrt{x}\). Its distance is \(L\). All optimal nodes remain in a compact interior set by the ratio bounds. So do nodes of an equally spaced shortest great-circle arc, since it stays in the positive orthant. Uniformly there, for nearby nodes of Fisher distance \(l\), Taylor expansion gives \(D_\beta=\beta l^2/2+O(l^3)\). Summing this along the equally spaced arc proves the upper bound. In the minimizing path the largest step tends to zero because the sum tends to zero, each divergence is nonnegative and the nodes stay in a compact set. For a fixed sufficiently large \(C\), the lower bound \(\beta l^2/2-C l^3\) is convex and increasing on this shrinking range. Jensen and the triangle inequality give at least \(M[\beta (L/M)^2/2-C(L/M)^3]\). This proves (4). The reasoning is uniform on compact families of interior endpoints and bounded \(\beta\ge1\). Thermodynamic length as a leading approximation to dissipation in step equilibrations has a long history. Equality at every finite step count is not needed for (4).
