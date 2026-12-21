# H4j · Forecasting passage and its starting-date sensitivity

[Test design](../../research/design/H-scheduled-test.md) · [Derivation](scheduled-mean.md) · [Independent error certificate](scheduled-check.md) · [Code](../../genesis/scheduled.py) · [Tables](../../results/scheduled/)

## A family of stationary equations

Write \(\lambda(s)=\lambda_\infty+bv\), \(v=e^{-rs}\), \(r>0\), with \(\lambda_\infty=-q\) and \(q\ge b\ge 0\). Here all the changing schedules use \(q=b\). The zero schedule is handled directly as a constant. Equation (3) of [the proof](scheduled-mean.md) yields an absolutely convergent series
\[
 m(s,x)=\sum_{j\ge0}v^j u_j(x),\qquad
 u_j=E\left[\tau_x\frac{H_j(Z)}{j!}\right]z^j,\quad
 z=\frac{b}{\sqrt{2r}},\quad Z=\sqrt{2r}\int_0^\infty e^{-rt}\,dW_t.
\]
Here \(\tau_x\) is the lifetime under the **terminal** constant drift parameter \(-q\). The polynomials are defined by \(\exp(tZ-t^2/2)=\sum H_j(Z)t^j/j!\). Multiplying two generating functions and taking Gaussian expectation gives \(\exp(tu)\) for parameters t and u, hence squared norm \(j!\). Products and derivatives on bounded parameter sets are dominated in expectation by Gaussian exponential moments.

For clarity, at a fixed penalty q the entrance mean and center mean are respectively
\[
  2\sqrt{2\pi}\int_0^\infty e^{-w^6/6-2qw^2}
 \begin{cases}
 1 & \text{entrance},\\
 \Phi(w^3) & \text{center}
 \end{cases}dw .                                                     \tag{1}
\]
Indeed integrate (5) of the proof over the starting coordinate \(y\le x\), with \(m_s=0\). Complete the square \(y^2+yh+h^2/3=(y+h/2)^2+h^2/12\) and set \(h=w^2\). The zero-cost entrance mean M is about 6.26944 and is less than 8. To see the inequality, bound the integrand without its prefactor by one through \(w=3/2\), then use the tangent of \(w^6/6\) in the exponent. The second moment of the lifetime is at most \(2M^2\), by integrating twice the remaining mean over the times before exit. Comparison with this zero-cost process also bounds lifetimes under the changing nonpositive parameters.

By Cauchy–Schwarz, \(|u_j|\le 8\sqrt2\, z^j/\sqrt{j!}\) uniformly over x. Time derivatives of order k multiply by \((-jr)^k\). With J the first term omitted, use the first omitted bound times \(1/(1-\eta)\), where \(\eta=z(1+1/J)^k/\sqrt{J+1}\), provided \(\eta<1\). All orders converge even on bounded sets of complex v. At real v near zero the argument for (5) of the proof applies with \(bv\) as variable amplitude. The corresponding integral and its derivatives in v converge locally uniformly since the exponent has cubic decay in h. This justifies differentiating \(m_x\) in v, and then \(m_{xx}\) via the differential equation. Equating Taylor coefficients gives
\[
 \begin{aligned}
 -{\cal L}_\infty u_0 &= 1,\\
 (jr-{\cal L}_\infty)u_j &= b\,\partial_x u_{j-1},\qquad j\ge1,\\
 {\cal L}_\infty &= \tfrac12\partial_{xx}-(q+x^2)\partial_x .
 \end{aligned}                                                       \tag{2}
\]
Each coefficient is bounded at the upper entrance and vanishes at the lower end. This specifies a unique solution at each order. For the homogeneous difference apply the stopped diffusion identity with discount \(jr\), first on compact intervals then at the lower exit. The upper boundary contributes zero in the limit by boundedness and nonescape to \(+\infty\) from finite x in finite time.

## Numerical evaluation and cross-checks

The [solver](../../genesis/scheduled.py) works in \(a=\arctan x\) with the [angular drift and diffusion](parts-numerics.md) at cost q. In the right side of (2), \(\partial_x=\cos^2(a)\partial_a\). Include the high endpoint, where the drift in angle is −1 and diffusion vanishes. Eliminate the low value at \(-\pi/2\). A five-node stencil matches powers through degree four. It is centered where absolute drift times grid spacing is at most the half-variance coefficient, and otherwise moves one node into the drift direction, with clipping at both boundaries. The first derivative has fourth order formal accuracy, the second third order on asymmetric stencils and fourth order in the interior on symmetric ones. This does not establish a global order. Each banded solve differs from its predecessor by a diagonal shift and a new right side. There is no positivity constraint on coefficient signs.

[Samples of the numerical series](../../results/scheduled/series.npz) have rows \(j=0,\ldots,320\) and columns center and upper entrance on 4,096 angular intervals. [Refinement](../../results/scheduled/resolvents.csv) includes six smaller grids. Up to 322 individual entries per pair of columns are negative. Tail estimates for the **continuous** expansion are below \(1.5\,10^{-39}\) for the mean and \(1.7\,10^{-37}\) for its time derivative. Very small bounds underflowed on the first trial. The reported floating estimates have a floor of \(10^{-260}\) for nonzero amplitudes. Some computed high coefficients are themselves zero in machine precision. Neither these estimates nor agreement across meshes certify the discrete solution.

On the finest grid, zeroth terms differ from quadrature of (1) by less than \(5\,10^{-11}\). Against [a different method](../../results/scheduled/timecheck.csv), backward time stepping from date 20 using exponentially fitted tridiagonal generators, the largest differences with 1,536 intervals and 192 steps per unit are below .00017 for the two starting values and .00023 for the derivatives. This method uses a second-order forward difference in the starting date at zero and constant terminal continuation. Over the five changing schedules, center forecasts differ from [H4i](../../results/residual/means.csv) by at most .0000080. We keep the H4i forecasts for those results. The [polynomial check](scheduled-check.md) supplies substantially tighter error bounds on the H4j predictions **after** freezing them. It works without assuming convergence of either discrete scheme.
