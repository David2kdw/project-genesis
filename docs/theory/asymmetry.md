# Can frequency tell time?

[D2h design](../../research/design/D-asymmetry.md) · [Symmetric archive](epochs.md) · [Numerics](../../results/epochs/README.md) · [Related problems](../../literature/notes/relations.md)

A distribution with unequal peaks may tell a reader which peak is *more common*. The extra assumption that connects this observation to a chronological order is central. We separate three cases in the scalar archive model [defined here](epochs.md). No dates are provided unless indicated.

Let \(P(T_i=+1)=(1+a)/2\) denote the probability of an old trace. Write \(H=\sqrt U,\ r=1-a^2,\ t=H/\sqrt{s}\), and
\[
 \mu=M+aLH,\quad X=(Y-\mu)/\sqrt s=Z+Lt(T-a).
\]
The target is \(\mu-(1+a)LH\). The unknown offset, Gaussian change and noise, quadratic loss, independent dates and minimax convention are unchanged. All limits below take \(s>0\) fixed. Let \(R_m(a)\) denote the minimax risk when \(a\) is known. The results concern *risk integrated over the change*, not a worst case over all pairs of levels.

## Fixed imbalance of known direction

**Claim.** For fixed \(0<|a|<1\), put \(\eta=2a^2 r^2/3\). With the same \(\Psi,\Lambda\) as in (1) of [the symmetric case](epochs.md),
\[
 \lim_{m\to\infty}\sqrt m\,R_m(a)=
 \frac{(1+a)^2s^{3/2}}{3\sqrt\eta}\mathbb E\Lambda^{-1/2}. \tag{1}
\]
In contrast, the plain mean has limiting risk \((1+a)^2/2\). Symmetrization and translation equivariance give the mean as the best affine no-date estimate. All observations have the same marginal law.

**Lower bound.** Give a reader \(\mu,H\). With a prior uniform on an expanding interval for the old level, the two signs are equally probable given these quantities outside a vanishing boundary strip in prior probability. Indeed the two possible old levels are \(\mu\pm(1-a)H\). At each finite \(m\) the limit of this oracle Bayes risk is a lower bound on minimax risk. The resulting oracle experiment has fair sign and centered observations \(X_i\).

Let \(f_+,f_-\) be the one-record densities at each sign, \(\ell=(f_+-f_-)/(f_++f_-)\). Expanding the shifts of the standard normal density \(\phi\) gives
\[
 f_L/\phi=1+rt^2(x^2-1)/2-Lar t^3(x^3-3x)/3+O_x(t^4).
\]
This uses \(\mathbb E(T-a)^3=-2ar\). For \(0<t\le1\), Taylor remainders divided by \(t^4\) are bounded by a polynomial in \(|x|\) times \(C e^{2|x|}\) via the exponential form of a shifted density ratio. Jensen's inequality bounds either ratio below by \(e^{-rt^2/2}\). Thus one may take moments of the expansion for \(\ell\) under either density. By reflection and oddness,
\[
 \mathbb E_+\ell=\mathbb E_+\ell^2\sim\eta t^6,\qquad
 \mathbb E_+|\ell|^3=O(t^9).
\]
For the identity, integrate against \(\tfrac12(f_++f_-)(1+\ell)\). The standard normal mean square of \(x^3-3x\) equals 6.

Fix \(z=m\eta t^6>0\) as \(m\to\infty\). The half log likelihood ratio \(\sum_i\operatorname{atanh}\ell_i\) tends under \(L=+1\) to \(N(z,z)\). The third-moment bound gives Lyapunov convergence for the sum of \(\ell_i\), probability tending to one for \(\max|\ell_i|<1/2\), and vanishing cubic remainder there. Bounded convergence in distribution gives limiting sign loss \(\Psi(z)\). The density of \(H\) is \(2e^{-H^2}/\sqrt\pi\) on \(H>0\). Integrating \((1+a)^2H^2\) times sign loss and applying Fatou after the change of variables above gives the lower constant
\[
 \frac{(1+a)^2s^{3/2}}{3\sqrt{\pi\eta}}
 \int_0^\infty z^{-1/2}\Psi(z)\,dz ,
\]
equal to (1) by the Laplace representation of \(\Psi\).

**Attainment.** Use \(V_i=(Y_i-\bar Y)/\sqrt s\), \(m_j=m^{-1}\sum V_i^j\) and
\[
 \widehat t^2=[(m_2-1)/r]_+,\quad
 \widehat S=-ar m\widehat t^3 m_3/3,\quad
 \widehat x=\bar Y-(1+a)\sqrt{s}\,\widehat t\tanh\widehat S .
\]
For each fixed \(z>0\), \(\widehat t/t\to1\) in probability, since the error in \(m_2\) is \(O_P(m^{-1/2})\) and \(t^2\) has order \(m^{-1/3}\). Write
\(m_3=\overline{X^3}-3\bar X\overline{X^2}+2\bar X^3\).
At this scale, \(\sqrt m(m_3+2Lar t^3)\) tends to \(N(0,6)\) by the CLT for \(X^3-3X\) and bounded higher moments. Thus the half-score has the same \(N(z,z)\) limit for positive orientation as the oracle. Its mean squared sign error tends to \(\Psi(z)\). This follows by symmetry and the posterior-mean identity for a binary Gaussian experiment.

For control of the integral, constants below may depend on \(a,s\). Uniformly in \(t\), the errors of the second and third empirical central moments about their population values have mean squares at most \(C(1+t^2)^j/m\) for \(j=2,3\). For example, divide \(X\) by \(\sqrt{1+t^2}\), use bounded moments through order 12, and expand the central moments in sample averages. Every centered average has second moment \(O(1/m)\) and fourth moment \(O(1/m^2)\). The sixth moment of the sample mean is \(O(m^{-3})\). Then
\[
 \mathbb E(\widehat t-t)^2\le C\min\{(1+t^2)/\sqrt m,\ (1+t^2)^2/(m t^2)\}.
\]
Integrating with the split at \(m^{-1/4}\) gives \(O(m^{-3/4})\). The sample mean contributes \(O(m^{-1})\). By Cauchy–Schwarz the two errors and their cross terms have negligible effect on (1) once the orientation term is \(O(m^{-1/2})\).

Outside the events \(|m_2-(1+rt^2)|>rt^2/2\) and \(|m_3+2Lar t^3|>|ar|t^3\), the sign is correct and \(|\widehat S|\ge c_a m t^6\). Chebyshev's inequality and the exponential tail of \(1-\tanh u\) for \(u>0\) bound squared sign error in expectation by \(C\min\{1,(1+t^2)^3/(mt^6)\}\). The region \(t>1\) contributes \(O(1/m)\) after weighting by \(H^2\). On \(t\le1\) the scaled integral is dominated by \(C z^{-1/2}\min(1,1/z)\). Dominated convergence completes the upper bound. ∎

The hard cases have \(H\) of order \(m^{-1/6}\). Their probability and per-case loss have orders \(m^{-1/6}\) and \(m^{-1/3}\) respectively. Similar local scales occur in mixture estimation. The task-specific constant and loss here require accounting for the unidentified orientation and the change prior. The result is not uniform near \(a=0,\pm1\) or \(s=0\).

## Direction missing or wrong

If only \(|a|<1\) is known and risk takes the supremum over both signs of \(a\), the limiting minimax risk is \(1/2\). For a lower bound use an equally weighted prior on the signs of \(a\) and a broad uniform old level. Give the reader \(M,H\) and even the product \(aL\). Away from the boundary, replacing \((a,L)\) by \((-a,-L)\) preserves the full observation law. Each ordering still has probability one half. The oracle loss is \(H^2\), of expectation \(1/2\). For attainment when \(|a|>0\), compute the preceding score with \(a=|a|\) and estimate the midpoint as \(\bar Y-|a|\sqrt{s}\widehat t\tanh\widehat S\). Under either order this converges in mean square to \(M\), giving the asserted limit. When \(a=0\), simply take the sample mean.

A reader who commits to the reversed direction with the correct magnitude uses \(\bar Y+(1-a)\sqrt{s}\widehat t\tanh\widehat S\) in the true-\(a\) notation. This converges in mean square to the old level. Its risk tends to \(\mathbb E D^2=2\). The finite equal-prior Bayes risk reported in the [tables](../../results/epochs/README.md) averages over directions. It supplies a finite lower bound on the worst-direction criterion. Equality at finite size has not been assumed.


## Approaching balance

Now let \(a=a_m=\delta/\sqrt m\) for a known signed \(\delta\) and sufficiently large \(m\). Define
\[
 J_*(x)=\frac{1-(1+x)\Psi(x)}{1-x\Psi(x)},\qquad x=t^2 .
\]
Then
\[
 \lim_m R_m(a_m)=\mathbb E[U\Psi(\delta^2J_*(U/s))]. \tag{2}
\]
A reader given the *true midpoint* would have information \(1-\Psi(x)\) in place of \(J_*(x)\), generally too generous at small separation.

To see the cost of learning the origin, work at fixed \(t>0\) in noise units. Under the balanced two-component density for \(X\) centered at the midpoint, set \(g=\tanh(tX)\), the score for a perturbation of the imbalance, and \(u=X-tg\), the location score. Conditioning on \(X\) gives \(\mathbb E X g=t,\ \mathbb E g^2=1-\Psi(x)\), whence
\[
 \mathbb E gu=t\Psi(x),\quad
 \mathbb E u^2=1-x\Psi(x),\quad
 \ell=\mathbb E gu/\mathbb E u^2 .
\]
The last denominator is uniformly positive, since \(\Psi(x)\le e^{-x/2}\) gives \(x\Psi(x)\le 2/e\). Projecting \(g\) off \(u\) gives \(v=g-\ell u\) with mean square \(J_*(x)\). This is positive at \(t>0\), since \(g\) is not a linear function of \(X\). The separation score is even and thus orthogonal to \(v\).

For a lower bound reveal \(M'=M+aL\ell\sqrt s\) and \(H\). The boundary argument with an expanding uniform prior again makes the sign fair. In units centered at \(M'\), the two density families have mixture weights \((1\pm aL)/2\) at \(+t,-t\) before a common shift \(-aL\ell\). The first derivative with respect to \(aL\) at zero, divided by the baseline density, is \(v\). For each fixed \(t\), the ratio of the signed difference to the sum of these densities is \(a v+O_X(a^3)\). To justify taking moments, the shift derivatives divided by the baseline are bounded by polynomials times \(C_t e^{C_t|X|}\) for \(|a|\le1/2\), and the denominator ratio is bounded below by \(c_t e^{-C_t|X|}\). The reflection identity and cubic remainder argument used for (1) now give a conditional half log likelihood limit \(N(\delta^2 J_*,\delta^2 J_*)\) under the positive sign. The target is \(M'-L(H+a\ell\sqrt s)\), whose squared offset tends to \(H^2\). This yields the claimed lower bound by Fatou, including the balanced case directly.

For an upper bound use the sample mean and \(\widehat t\) defined above at the true \(a_m\). Both \((\bar Y-M')/\sqrt s\) and \(\widehat t-t\) are \(O_P(m^{-1/2})\) for fixed \(t>0\). In the sum \(a\sum v\), their substitution for the nuisance location and separation changes the result by \(o_P(1)\). Indeed, the baseline expectation of each first derivative vanishes by differentiating the zero expectation of \(v\) along the nuisance parameter, then using its orthogonality to both scores. The empirical derivative averages converge to these zero values even along the perturbed family by bounded second moments and convergence of the densities. Second derivatives have integrable polynomial envelopes in a fixed neighborhood of \(t>0\). Taylor expansion gives the assertion. With the centered data summing to zero the estimated score reduces to
\[
 \widehat S=
 \frac{a\sum_i \tanh(\widehat t V_i)}
      {1-\widehat t^2\Psi(\widehat t^2)} .
\]
Substitute it in the preceding estimate of the current level. Its limiting conditional error is the sign-risk integrand in (2). Uniform integrability follows, for example, by bounding fourth moments of \(\bar Y-\theta,\ D,\ \widehat t\) from the observation moments, since \(r\to1\). This proves (2).

For \(|\delta|\to\infty\) **after** this limit,
\[
 |\delta|\lim_m R_m(\delta/\sqrt m)\longrightarrow
 s^{3/2}\mathbb E\Lambda^{-1/2}/\sqrt6 .
\]
Indeed the first terms of the Laplace expansion give
\(\Psi(x)=1-x+x^2-5x^3/3+O(x^4)\), so \(J_*(x)\sim 2x^3/3\). At \(x\ge1\), \(J_*\) is bounded away from zero by continuity, positivity and its limit 1. Split there, substitute \(z=2\delta^2t^6/3\) below the split, and dominate by \(C z^{-1/2}\exp(-c z)\). This agrees with the limit of \(|a|\) times the coefficient of (1) at \(a\to0\). Uniform equivalence for arbitrary intermediate sequences does not follow just from this match.

### Adding noisy or missing dates

In the local regime (2), the same independent protocols as in the [symmetric experiment](epochs.md) add the following to \(\delta^2 J_*(x)\) inside \(\Psi\).

- Under N add \(2\ln(2)b(1-\Psi(x))\).
- Under E add \(Kx\), averaging over \(K\sim{\rm Poisson}(b)\).

In fact for N the per-report information in bits is \(h_2((1+ad)/2)-h_2((1+d)/2)\), with \(h_2\) binary entropy. With total \(b\), \(md^2\to2\ln(2)b\). Under the balanced baseline, independent fair \(R_i\) multiply the extra score \(g_i\), orthogonal to both the location and imbalance score. At fixed \(t\) the leading density contrast is \(a v_i+dR_i g_i\). This follows by expanding the two weights \((1\pm aL)(1\pm dR_iL)/4\) and the same shifted component densities. The product term \(adR_i\) is of even order and the same reflection argument applies jointly. Its leading variance gives the stated sum. The nuisance substitution above is valid also for the extra score as its derivative has zero expectation under the baseline. Under E reveal with probability \(b/[m h_2((1+a)/2)]\). Conditional on a fixed number of revealed dates, the remaining observations give the local score as before, while a revealed \(T\) has an independent limiting normal term \(tT(Y-M')/\sqrt{s}\) in the half log odds, with mean \(x\) under \(L=+1\) and variance \(x\). Substitution at a tight number of observations costs \(o_P(1)\). Poisson convergence and bounded sign loss yield the stated form. These additions are analytical extensions, outside the numerical experiments of D2h.
