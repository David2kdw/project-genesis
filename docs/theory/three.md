# A certified finite reversal in undated archives

[Exploratory design](../../research/design/D-three.md) · [Code](../../experiments/three.py) · [Integer arithmetic](../../experiments/outward.py) · [Exact endpoints](../../results/rare/certificate.csv) · [Direct check](../../results/rare/three_check.csv)

Keep \(s=1/8,\ p=m^{-3/4}\) in the [unmarked two-epoch archive](extremes.md). The three optimal location-minimax squared errors obey
\[
 \mathcal R_4>0.349,\qquad
 \mathcal R_{4096}<0.320,\qquad
 \mathcal R_{2^{40}}>0.336.
\]
The expected numbers of fresh entries are \(\sqrt2,8,1024\) respectively. The archives are sampled under different priors on **record age**. They are not nested. Appending observations to an unchanged experiment while retaining the originals could never worsen an optimal decision because the reader can ignore the extra observations. The example makes no claim of exactly one minimum or of universal deterioration.

## Small and large lower bounds

At size 4 give the reader the old level and the dates. Even this reader incurs loss 2 when no fresh item is observed. Thus \(2(1-1/\sqrt8)^4\) is a lower bound.

At size \(m=2^{40}\), \(p=2^{-30}\), give the old level and the absolute change \(d\). Use the affinity inequality in [the sign experiment](extremes.md). Write \(\phi_0,\phi_d,\phi_{-d}\) for normal densities in data units, of variance \(s\) and respective means \(0,d,-d\). For \(f_\pm=(1-p)\phi_0+p\phi_{\pm d}\),
\[
 1-A=\frac12\int\frac{(f_+-f_-)^2}{(\sqrt{f_+}+\sqrt{f_-})^2}
 \le\frac{p^2}{8(1-p)}\int\frac{(\phi_d-\phi_{-d})^2}{\phi_0}
 =\frac{p^2(e^{d^2/s}-e^{-d^2/s})}{4(1-p)} .
\]
The denominator bound uses the shared old component. Drop the subtracted exponential and integrate
\[
 \frac1{\sqrt\pi}\int_0^{1.5} d^2e^{-d^2/4}
 \left[1-\frac{p^2 e^{8d^2}}{4(1-p)}\right]_+^{2m}\,dd .
\]
On each interval of length .001 integrate \(d^2\) exactly and use the right endpoint of both decreasing factors for a lower bound.

## An explicit upper bound at 4096

Estimate the old level by the average \(C\) of the first 64 measurements. For the other \(n=4032\) measurements, take \(X=\max(Y_i-C)\) and \(Z=\max(C-Y_i)\). Use the equivariant estimate
\[
 C+f(X)-f(Z),\qquad f(x)=\sum_i w_i1_{\{x>t_i\}} .
\]
The thresholds are \(t_i=1.6,1.7,\ldots,5.5\). Start at level zero. At the first five thresholds step to \(.63,1.04,1.27,1.41,1.52\), thereafter step to \(t_i-.39\) except at the last, which gives 5.10. Let \(w_i\) be the jump in level and \(A_i\) the sum of the levels before and after that jump. The thresholds and responses were tuned in preliminary calculations. The bound is evaluated for that fixed rule.

Let \(V=\theta+\Delta-C\), with \(\Delta\sim N(0,2)\) the signed change. Given \(r\) fresh pilot values, \(V\) is centered normal with variance
\(v=((64-r)^2+4)/2048\).
By reflection symmetry, expansion of the square and \(f(X)f(Z)\ge0\), conditional loss is at most
\[
 v+2\sum_i w_i\,\mathbb E[(A_i-2V)1_{\{X>t_i\}}\mid r]. \tag{1}
\]
The sign of \(A_i-2V\) matters. Split the event into at least one fresh exceedance, plus the disjoint case of an old exceedance with none fresh. Only in the latter may we enlarge the event after replacing the integrand by its positive part.

**Fresh term.** Let \(B\) be minus the largest noise term among the fresh positions after the pilot, taking \(+\infty\) if there are none. It is independent of \(V\) given \(r\), with
\[
 H(b)=P(B\le b)=1-[1-p\Phi(\sqrt8\,b)]^n .
\]
The event is \(V>t_i+B\), and the exact contribution is the expectation over \(B\) of
\[
 G_i(t_i+B),\qquad
 G_i(y)=A_i\bar\Phi(y/\sqrt v)-2\sqrt v\,\phi(y/\sqrt v).
\]
Here \(\Phi,\phi\) are standard normal CDF and density. As \(G_i\) decreases up to \(A_i/2\) and increases after, an interval upper bound is the larger endpoint value. For \(B<-3\) use \(G_i\le A_i\), and for \(B>2\) use zero since \(t_i+2\ge A_i/2\). Split \([-3,2]\) into .001 intervals. Multiply a positive bound by an upper endpoint for each interval mass, a negative bound by a lower one.

**Old term.** For a particular old observation put \(W=Y_i-C\). Conditional on \(r\), \(W\) and \(V\) are centered jointly normal, \(\sigma^2=\operatorname{Var}W=(r^2+260)/2048\) and \(c=\operatorname{Cov}(V,W)=(4-r(64-r))/2048\). Write \(V=cW/\sigma^2+\xi\), with independent centered normal remainder of variance at most \(v\). Thus for \(W>t_i>0\),
\[
 (A_i-2V)_+\le A_i+2(-c)_+W/\sigma^2+2(-\xi)_+ .
\]
Taking expectations and a union bound gives the upper contribution
\[
 n(1-p)\left[
 (A_i+\sqrt{2v/\pi})\bar\Phi(t_i/\sigma)
 +\frac{2(-c)_+}{\sigma}\phi(t_i/\sigma)\right].
\]
No independence among the observations after centering is needed for this union bound.

Use these terms in (1) for \(r=0,\ldots,5\). At larger \(r\), since \(|f(X)-f(Z)|\le5.10\), bound the conditional MSE by \(2v+2(5.10)^2<57\). Average with exact binomial probabilities at \(p=1/512\).

## Numerical justification

Every integral bound in the certificate uses integers with scale \(10^{40}\), directed division, and integer square roots. The powers use outward binary exponentiation. Machin's identity brackets \(\pi\) by alternating series. For \(0\le x\le64\), bracket \(e^{-x/64}\) by alternating Taylor polynomials through degrees 35 and 36 and square six times. Positive arguments of the exponential in the lower bound use the reciprocal of a strictly positive lower endpoint.

For a normal tail at \(0\le x<9\), use
\[
 \Phi(x)-\tfrac12=x\phi(x)\sum_{j\ge0}\frac{x^{2j}}{(2j+1)!!}.
\]
Differentiation gives the identity with zero value at zero. Once the term ratio is below \(1/2\), the remaining sum is at most the last term already included. The program stops after this condition and sufficient precision or raises an exception. For \(x\ge9\), both density and upper tail are bounded by \(10^{-17}\) by monotonicity and the Gaussian upper-tail inequality. All negative arguments use symmetry. These operations yield the integer inequalities in [certificate.csv](../../results/rare/certificate.csv), conditional on the mathematical argument and the implementation, without treating any random sample as a proof.

A [separate check](../../experiments/three_check.py) integrates the fresh term over \(V\) directly in floating point, evaluates the large lower integral at 75-digit precision, and simulates the step estimator on complete arrays. It is expected to give a smaller realized loss because the bound drops a cross term and enlarges old exceedance events.
