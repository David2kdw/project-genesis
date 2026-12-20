# How much does each origin actually contribute?

[Design](../../research/design/G-shares.md) · [Assembly](assembly.md) · [First public use](public-use.md) · [Implementation](../../genesis/origins.py)

Consider the growing matched-placement setting, \(\rho>1\). Take any fixed reading-offset law \(\theta\), independent of uniform writer offsets. Let the finite Poisson intensity \(\nu(dx,dr)\) on positive sizes x and routes r be the sum, over arrival rounds j and entry types i, of the matched arrival intensities times the distribution of \(X=\rho^{-j}H_i\) restricted to \(X>0\). In that product use *unconditional* probabilities for the positive part, so the total mass is \(\Lambda\) from G1. The realized positive weights \(X_k\) sum to D. Write \(p_k=X_k/D\) on \(D>0\). Assign **zero** to every statistic below on an empty list, including the statistic for distinct origins. These are unconditional contributions. To obtain limiting means given establishment, divide by \(1-e^{-\Lambda}\) when positive.

## Two draws and two pairs

Put \(t=e^z\) and use the functions
\[
 \Phi(t)=E e^{-tD}=\exp[-\int (1-e^{-tx})\,d\nu],
 \qquad M_j(t)=\int(tx)^j e^{-tx}\,d\nu .
\]
Use \(M_{j,r}\) to restrict to route r. In the following all integrals run from minus to plus infinity over z.
\[
\begin{aligned}
 E\sum_{k:r_k=r}p_k&=\int\Phi M_{1,r}\,dz,\\
 Q_{=}=E\sum_k p_k^2&=\int\Phi M_2\,dz,\\
 Q_{\ne}=E\sum_{k\ne l}p_kp_l&=\int\Phi M_1^2\,dz,\\
 Q_{22}=E\sum_{k\ne l}p_k^2p_l^2&=\tfrac16\int\Phi M_2^2\,dz .
\end{aligned}\tag{1}
\]
Every off-diagonal sum is **ordered**. For a list of size n expand the numerator as a sum over one or two distinguished indices, introduce \(D^{-s}=\int_0^\infty t^{s-1}e^{-tD}\,dt/(s-1)!\), and average over the Poisson n. The falling factorial number of choices removes the same factors from n!, leaving an independent list with its original law for the residual exponent. This proves (1) by nonnegative integration. Both \(Q_=+Q_{\ne}\) and the sum over routes must equal \(1-e^{-\Lambda}\). The first two pair probabilities use draws **with replacement**, from complete carriers in the same realization. They are sensitive to uneven contributions.

## Relation to first use

At the first census with \(J\ge\lceil z_* \sqrt K\rceil\) for fixed \(z_*>0\), use the actual (possibly overshooting) complete count and put
\[
 S=\frac{B_*}{\rho^2-1}\frac{J^2}{K}.
\]
Let C count public reads through that census, W sum their work differences, and N count the nonzero differences. Zero all contributions on failure to hit the threshold. [The window limit](public-use.md) gives the following means in the limiting law, after the normalization **within each history**,
\[
 E(C/S)=Q_{\ne},\qquad
 E(W/S)= R(p-q)\frac{d\sum_s\theta_s^2-1}{d-1}\,Q_{\ne},
 \qquad E\{(W^2-N)/S^2\}
 =\frac{2R^2(p-q)^2}{d-1}Q_{22}\quad(\theta\text{ uniform}).
 \tag{2}
\]
For the last identity the diagonal squared marks contribute N. The two directions of an edge give the same conditional score, hence weight \(2p_i p_j\) for an unordered pair. Its square is \(4p_i^2p_j^2\), twice the weight of that unordered pair in the ordered sum. A statistic using only the fraction of compatible reads would miss this contribution. Although the law of the overshoot need not converge on the full sequence, the normalized means here are the same on every lattice-phase subsequence. Passing to finite expectations requires additional control of the tails. See [the stopped occupation bound](contact-moments.md).

There is also a bounded check. Write \(n_i\) for observed sizes of the complete origins at the hit. On hits the mean of
\[
  {\bf1}_{C=0}-
  \exp\!\left\{-\frac{B_*}{\rho^2-1}\frac{J^2-\sum_i n_i^2}{K}\right\}
\]
tends to zero, by joint weak convergence and conditional Poisson sampling in the limit. Take the count indicator using the continuity threshold \(C<1/2\). This is a calibration with **measured margins**. The formula does not condition on realized finite sizes to derive an exact finite-sample Poisson law.

## How to evaluate (1)

Advance the two branching transforms in steps of \(\log\rho\) along the log argument. For
\(\psi_i(t)=E e^{-tH_i}\) carry \(u=1-\psi_i,\ v=-t\psi_i',\ w=t^2\psi_i''\). If subscript b denotes the mixture \((1-\lambda)0+\lambda1\), then the update at \(\rho t\) is
\[
\begin{aligned}
 u_i^+&=r_i u_b+t_i u_0(1-u_b),\\
 v_i^+&=r_i v_b+t_i [v_0(1-u_b)-u_0v_b],\\
 w_i^+&=r_i w_b+t_i [w_0(1-u_b)-u_0w_b+2v_0v_b].
\end{aligned}
\]
Condition on the first generation to get the first relation, then differentiate twice. Here \(t_i\) denotes the two-ticket probability. Start at a small t using \(u_i=v_i=t h_i,w_i=0\), the first-order limits since the second moments are finite. To subdivide each step run separate recurrences for the log phases. Apply the geometric lags from G1 to each column. Specifically \(L_a f(t)=\sum_{i\ge1}a^i f(t\rho^{-i})\). The simultaneous term uses \(L_\gamma\), reader-first \(L_A L_\gamma\), writer-first \(L_g L_\gamma\) with the appropriate mixture of entry types. Multiply by their acquisition coefficients and \(1/d\). A lag is a first-order recurrence with zero initial tail in the real-grid implementation.

The identity \(-\partial_z\Phi=\Phi M_1\) means the integral missed outside \([t_-,t_+]\) for the sum of route weights is
\(u_*=1-\Phi(t_-)+\Phi(t_+)-e^{-\Lambda}\).
The omitted parts of the distinct and repeated probabilities are at most \(\Lambda u_*/e\) and \(27\Lambda u_*/(6e^3)\), since \(M_1\le\Lambda/e\) and \(M_2^2\le M_1 M_3\le27\Lambda M_1/e^3\). These inequalities use **exact** endpoint transforms. The numerical endpoints, clipped at zero for the tail indicators, the partition and route errors and two quadrature grids are convergence diagnostics only. They do not bound total approximation error. [Checks](../../tests/test_origins.py) include an explicit finite convolution, numerical differentiation, sums to the established mass, disappearance of missing routes and invariance to the offset distribution.
