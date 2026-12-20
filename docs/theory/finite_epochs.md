# Finite archives and checks on the limiting risks

[Two-epoch model](epochs.md) · [D2f plan](../../research/design/D-small.md) · [D2g replication](../../research/design/D-joint.md) · [Results](../../results/epochs/README.md)

## A location reduction

Write \(F=\theta-D\) for the target, \(Y_i=F+\omega_iD+\sqrt{s}Z_i\) with \(\omega_i\) the old-record indicator, \(R\) for all reports and \(r_i=Y_i-\bar Y\). Put \(V=\bar Y-F,\ W=\bar Y-\theta\) and \(A=(r,R)\). The law of \((V,W,A)\) does not depend on \(\theta\). For any known date law independent of the levels and measurement errors, the minimax estimate and risk are
\[
 \widehat F=\bar Y-\mathbb E[V\mid A],\qquad
 \mathcal R_m=\mathbb E\,\operatorname{Var}(V\mid A).
\]

Indeed every location-equivariant estimate is \(\bar Y-f(A)\). Least squares gives the displayed solution with constant risk. To lower-bound the worst risk of **any** estimate, average over a uniform \(\theta\) on \([-H,H]\) and set \(z=\theta+W\) inside the integral, writing its loss as \((V-f_z(A))^2\). For \(0<B<H\), restrict to \(|z|\le H-B,\ |W|\le B\). This rectangle lies in the original integration domain. The lower bound is
\[
 (1-B/H)\mathbb E\inf_c\mathbb E[1_{\{|W|\le B\}}(V-c)^2\mid A].
\]
Send \(H\to\infty\) first, then \(B\to\infty\). The inner minima increase to the full conditional variance by convergence of the mass and first two truncated moments, giving the claim. The indicator uses the displacement from the parameter to which the uniform prior is applied.

### Mask sum

Suppose the old indicators are conditionally independent given \(R\), with probabilities \(p_i\). For a mask \(\omega\) put
\[
 k=\sum_i\omega_i,\quad q=k(1-k/m)+s/2,\quad g=\omega^\top r.
\]
Completing the square in the centered normal density times the \(N(0,2)\) law gives
\[
 D\mid A,\omega\sim N(g/q,s/q),\qquad
 P(\omega\mid A)\ \propto\
 q^{-1/2}\exp(g^2/(2sq))\prod_i p_i^{\omega_i}(1-p_i)^{1-\omega_i}.
\]
Zero-probability masks are omitted. The noise average is independent of its contrasts. Thus \(\widehat F=\bar Y-\mathbb E[kD/m\mid A]\) and the conditional variance equals \(s/m+\operatorname{Var}(kD/m\mid A)\). This is [the small-archive reference](../../genesis/epochs.py). For dependent masks substitute their joint probabilities. In particular a two-point prior on *which* epoch is more common gives a mixture of two product laws. Averaging the two **prior** weights for each mask before normalization preserves the dependence.

### Pooled simulation

Given both independent N and E reports of the same underlying time, an exact date overrides N, otherwise N alone supplies its posterior probability. Denote the resulting minimax estimate by \(P\), and the two single-protocol estimates by \(N,E\). The identity
\[
 \mathcal R_E-\mathcal R_N
 =\mathbb E[(E-P)^2-(N-P)^2]
\]
follows by conditioning the realized difference on the common centered data and both reports. This is the same constant-risk calculation even at a fixed old level. One may also condition on the full mask or difference the single-protocol conditional variances. Conditioning the realized difference on the pooled observations removes more noise than conditioning on a larger sigma field containing true dates. Differencing two posterior variances does not in general have either of these conditional representations and can be more efficient. All versions use the same simulated histories. Extreme rare losses can dominate a Monte Carlo standard error.

## Two-level integration

The [lattice implementation](../../experiments/epoch_grid.cpp) avoids \(2^m\) terms. In this section \(f=(F-\bar Y)/\sqrt s,\ o=(\theta-\bar Y)/\sqrt s,\ w_i=r_i/\sqrt s\). Integrating out the common free offset amounts to integrating the following kernel in \(f,o\).
\[
 e^{-s(o-f)^2/4}\prod_i
 [(1-p_i)e^{-(w_i-f)^2/2}+p_i e^{-(w_i-o)^2/2}].
\]
Its moments of \(f\) give the estimate and conditional variance above after undoing the rescaling. This is equivalently the mask sum integrated in a different order. Subtract the all-fresh and all-old allocations analytically before discretization. Each has mass equal to its prior mask probability times
\(2\pi\sqrt{2/(ms)}\exp(-\sum_i w_i^2/2)\), mean zero for \(f\), and variance \(1/m\) (fresh) or \(1/m+2/s\) (old). A lattice forced to include such unused levels would need to be very wide when \(s\) is small.

All other components have precision
\[
 Q=\operatorname{diag}(m-k,k)+\tfrac{s}{2}
 \begin{pmatrix}1&-1\\-1&1\end{pmatrix},
 \qquad I\preceq Q\preceq (m+s)I .
\]
The two normal equations express each coordinate of the mode as a convex average of one group mean and the other coordinate. Thus both coordinates lie between \(\min w_i,\max w_i\).

### A conservative discretization check

For lattice spacing \(h\le1/\sqrt{m+s}\) in both directions, extend the observed range by at least 8 on each side and include both enclosing grid points. With **exact real arithmetic**, errors in mass and first two moments of \(f\) about each component's own mean, divided by its exact mass, are bounded by
\[
 d_0=2.3\,10^{-8},\quad d_1=1.5\,10^{-7},\quad d_2=9.1\,10^{-7}.
\]
These bounds apply to any lattice phase.

To verify, write \(\Sigma=Q^{-1}\). At nonzero Poisson summation frequency \(\xi=2\pi j/h\), \(u^2=\xi^\top\Sigma\xi\ge4\pi^2\|j\|^2\). Differentiating the Gaussian Fourier transform and using \(\Sigma_{11}\le1\) bounds the absolute coefficients respectively by \(1,u,1+u^2\) times \(e^{-u^2/2}\). These bounds decrease for \(u\ge2\pi\). Sum over square shells of \(8l\) points with \(\|j\|_\infty=l\), using \(u\ge2\pi l\) in each. The first shell contributes at most \(2.15\,10^{-8},1.35\,10^{-7},8.67\,10^{-7}\). The rest contribute less than \(10^{-28}\) each in aggregate.

Outside the rectangle the squared Mahalanobis distance \(v^2\) is at least 64. Compare to the normal density with covariance \(8\Sigma\) and the same mean. The ratio including any of these absolute centered moment factors is bounded by \(8v^2 e^{-7v^2/16}\le512 e^{-28}\). The inflated density has infinite lattice sum times \(h^2\) at most \(1+10^{-15}\) by the preceding frequency bound. This accounts for the truncation within the stated slack.

For \(M=\max |w_i|\), the normalized mixture mean error is at most
\(e_1=(2M d_0+d_1)/(1-d_0)\). Its variance error is at most
\[
 [(4M^2+v_0)d_0+4M d_1+d_2]/(1-d_0)+e_1^2,
 \qquad v_0=\operatorname{Var}(f\mid A)\le M^2+1+2/s .
\]
Expand the centered squares about the true mixture mean and use the component mean offsets bounded by \(2M\). Multiply errors by \(\sqrt s\) and \(s\) on returning to data units. The bounds exclude floating-point operations. In particular the subtraction of the two homogeneous terms is rounded and clipped to nonnegative. We independently compare to direct sums, shift the phase, reduce the spacing, extend the margins and reject insufficient numerical mass. These diagnostics do not certify an arbitrary machine computation.


## A separate integer check on two switches in the limit

The [integer program](../../experiments/epoch_bound.py) instead bounds the **infinite-archive** risk with \(s=1/8,\ b\in\{1,4,16\}\). This check does not use the lattice above or Monte Carlo. The resulting [integer endpoints](../../results/epochs/certified.csv) are in units of \(10^{-20}\).

In the representation (1) of [the sign risk](epochs.md), write \(\Lambda(v)=(1+v^2)/2\). Both \(\Psi(z)\) and the conditional E sign risk are half-line integrals of \(\operatorname{sech}(\pi v/2)\) times either
\(e^{-z\Lambda(v)}\) or \(e^{-b(1-e^{-x\Lambda(v)})}\). The nonnegative real \(x,z\) are fixed within one such integral. On \(|\operatorname{Im}v|\le1/2\), \(\operatorname{Re}\Lambda\ge0\), so both multipliers have modulus at most one. The absolute value of the first factor is at most \(\sqrt2\operatorname{sech}(\pi\operatorname{Re}v/2)\). Shift the Fourier contour by \(1/2\) toward decay. Poisson summation on the full line and evenness give an absolute half-line trapezoid error at spacing \(h=1/8\) of at most \(2\sqrt2/(e^{\pi/h}-1)\). The omitted terms with \(v>16\) sum to at most \((4/\pi)e^{-8\pi}\) by the decreasing real-axis bound. The combined allowance is \(10^{-9}\), including the origin with half weight. N nests two such evaluations with monotone propagation of endpoints.

The outer integral in \(y=\sqrt U\) has factor \(2y^2/\sqrt\pi\) times a decreasing nonnegative function, the conditional sign risk times \(e^{-y^2}\). Use endpoint enclosures of that function on each of 3,002 intervals over \([0,8]\), integrating \(y^2\) exactly. The part with \(y>8\) is less than \(6\,10^{-20}\) by integration by parts and \(\int_8^\infty e^{-y^2}dy\le e^{-64}/16\).

Fixed-point operations are rounded outward. Machin's identity with alternating series brackets \(\pi\), and the positive atanh series at \(1/3\) with a geometric remainder brackets \(\ln2\). For \(e^{-u}\) below the cutoff \(u=60\), bracket the argument on a \(10^{-10}\) grid and decompose its integer address into four base-1000 digits. The factors for one increment at each place use Taylor terms through orders 23 and 24, then integer products rounded down or up. Beyond 60 the interval \([0,10^{-20}]\) suffices. Integer square roots bound the final normalization. The resulting independent enclosures separate both risks at all three budgets. The certificate requires the stated mathematical inequalities and correct integer execution. It makes no statement about the number of switches beyond the two implied by continuity.
