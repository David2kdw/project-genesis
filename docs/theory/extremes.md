# When an extreme trace can supply its own date

[Precision design](../../research/design/D-extremes.md) · [Finite example](three.md) · [Fixed noise](rare.md) · [Calculations](../../results/rare/README.md) · [Sources and scope](../../literature/notes/relations.md)

The limit with fixed noise in the rare-current problem can be a very poor approximation. Here the variance is allowed to change along the sequence of archives. The location of the transition is the **classical sparse Gaussian detection boundary** reviewed in §1.1 of Cai & Wu, [arXiv:1211.2265v1](https://arxiv.org/abs/1211.2265v1). We derive its consequences for a different decision. The reader must estimate the signed current level relative to an unknown origin, with loss integrated over a distribution of changes.

## Model and result

Write \(\Delta=-D\) so that current level equals \(\theta+\Delta\). With no timestamps the reader observes \(m\) independent draws, conditional on \(\Delta\), from
\[
 (1-p)N(\theta,s_m)+pN(\theta+\Delta,s_m),\qquad
 p=m^{-\beta},\quad 1/2<\beta<1,\qquad \Delta\sim N(0,2).
\]
Both component variances, the probability law and sampling convention are known. Take the same location-minimax quadratic risk as for [sparse reports](rare.md). Define
\[
 r_*(\beta)=
 \begin{cases}
 \beta-\tfrac12,&1/2<\beta\le3/4,\\
 (1-\sqrt{1-\beta})^2,&3/4<\beta<1 .
 \end{cases}
\]
If \(s_m\log m\to\tau\in(0,\infty)\), then
\[
 \lim_m\mathcal R_m
 =\mathbb E[\Delta^2 1_{\{|\Delta|<\sqrt{2\tau r_*}\}}]
 =2P(3/2,\tau r_*/2), \tag{1}
\]
where \(P\) is the regularized lower incomplete gamma function. The endpoints are 0 when \(\tau=0\) and 2 when \(\tau=\infty\) and \(s_m=o(m)\). All logarithms here are natural. There is no limit interchange in (1) requiring the variance to be fixed and small at the same time.

### Lower bound, including the sparse tail

Give the reader \(\theta\) and \(|\Delta|=d\). The two signs have equal prior mass. In units of measurement noise, write \(b_m=\sqrt{2\log m}\), \(a_m=d/(\sqrt{s_m}b_m)\to a=d/\sqrt{2\tau}\). For \(a<\sqrt{r_*}\), the positive-change and negative-change samples both tend in total variation to the all-old sample. Thus even this oracle incurs limiting conditional loss \(d^2\). For example the improvement as a fraction of \(d^2\) is the mean squared posterior sign, bounded by the mean absolute posterior sign, the total variation distance of the two sign laws.

For a positive sign the per-sample likelihood ratio to an old standard normal is \(1-p+pL(X)\) with \(L(x)=\exp(a_m b_m x-a_m^2 b_m^2/2)\). The untruncated product second moment is
\([1+p^2(m^{2a_m^2}-1)]^m\).
It tends to one if \(a^2<\beta-1/2\). This alone establishes the first branch, including \(\tau=\infty\).

For \(\beta>3/4\) replace \(L(X)\) by \(L(X)1_{\{X\le b_m\}}\). Under the old law the removed product mass is at most \(mp\,\bar\Phi((1-a_m)b_m)\to0\), where \(\bar\Phi\) denotes the standard normal upper tail. The truncated product second moment is bounded by
\[
 \left[1+p^2m^{2a_m^2}\Phi((1-2a_m)b_m)\right]^m.
\]
The exponent of \(m\) in the excess times \(m\) is at most \(1-2\beta+2a^2-(2a-1)_+^2+o(1)\). For \(a\le1/2\) this is strictly negative in the second branch. For \(a>1/2\) the limiting exponent is \(2[1-\beta-(1-a)^2]<0\). Thus the truncated ratio has vanishing mean squared difference from one. Adding back the discarded mass gives the asserted variation bound. Reflection covers the negative sign. Fatou over \(d\) gives the lower bound. A single equality at the detection threshold has zero probability under the chosen continuous change distribution.

### Attainment at and above \(\beta=3/4\)

Use a disjoint pilot mean \(C\) from \(\lceil\sqrt m\rceil\) observations. For each fixed \(\Delta\), \(C-\theta\to0\) in mean square for bounded noise. Let \(A_m=\sqrt{s_m}b_m\) and write \(X\) for the observation most distant from \(C\), less \(C\), among the remaining records. Use
\[
 \widehat F=C+
 1_{\{|X|>A_m\}}\operatorname{sign}(X)(|X|-\sqrt{1-\beta} A_m).
 \tag{2}
\]
The old and fresh counts divided by \(m\) and \(m^{1-\beta}\) respectively tend to one in probability. In units of \(A_m\) their centered positive extremes tend to 1 and \(\sqrt{1-\beta}\), respectively, by elementary normal tail bounds. The negative extremes follow by reflection. For example, the probability of exceeding \((1+\epsilon)\sqrt{2\log n}\) among \(n\) standard normals vanishes by the union bound, while the probability of missing \((1-\epsilon)\sqrt{2\log n}\) vanishes by the exponential bound on the no-exceedance probability and the Gaussian lower tail bound.

For \(a+\sqrt{1-\beta}>1\) the fresh extreme on the side of the shift wins, and (2) converges to the current level. Below this threshold, fresh observations do not reach the gate with probability tending to one. The old observations also miss the exact gate with probability tending to one. For the latter detail, in noise units the pilot error is \(o_P(1/b_m)\) for \(0<\tau<\infty\). Use \(2m\bar\Phi(b_m-1/b_m)=O(1/b_m)\). The limit of (2) there is the old level. The gate threshold equals \(\sqrt{r_*}\) on this branch. For \(\tau=0\), the maximum absolute observation noise vanishes in mean square by a Gaussian tail bound, the pilot remains consistent and any fixed nonzero change wins.

The fourth moment of the maximum absolute measurement noise is \(O((s_m\log m)^2)\) by integrating a union bound. Along with the bounded fourth moments of the change and pilot error this gives uniform integrability for squared loss. The risk is constant in \(\theta\). At \(\tau=\infty\) the overall mean alone attains limiting risk 2 provided \(s_m=o(m)\).

### Smaller sparsity exponents

For \(1/2<\beta<3/4\), an extreme alone can miss detectable changes. With \(0<\tau<\infty\), use half of the sample to estimate the origin and the rest for counts and the extreme. The standardized pilot error is \(O_P(m^{-1/2})\) at fixed \(\Delta\), since \(p b_m=o(m^{-1/2})\). Consider initially a **finite** grid of \(0<u<1\), and the signed difference \(S(u)\) between the numbers above \(C+u A_m\) and below \(C-u A_m\). Set
\[
 h(u)=(1-u^2)/2,\qquad f(u,a)=1-\beta-(u-a)_+^2 .
\]
The centered noise of the old counts has order at most \(O_P(m^{h(u)})\). Center estimation adds a bias of order \(O_P(m^{1/2-u^2})\) by the Gaussian density at the threshold. At positive change the fresh count in the upper tail has expectation \(m^{f(u,a)+o(1)}\) and standard deviation at most its square root, by normal tail bounds conditional on the pilot. The lower-tail contribution has strictly smaller exponent if \(a>0\). Exchanging signs gives the reverse case.

Retain \(u\) only when \(|S(u)|>m^{h(u)}\log^2m\). For \(f<h\) the threshold is missed with probability tending to one. For \(f>h\) it is exceeded with the correct sign and \(\log|S(u)|/\log m\to f\) in probability. Use this observation to propose the normalized magnitude
\[
 c(u)=u-\sqrt{[1-\beta-\log|S(u)|/\log m]_+}.
\]
It converges to \(\min(u,a)\) when retained with strict inequality. Use the largest positive proposal, including the normalized proposal from (2) if its gate opens. Use zero if none. Multiply by \(A_m\), attach the corresponding sign and add \(C\). At each fixed grid, equality cases have zero change probability if grid points with \(h(u)=1-\beta\) are omitted. This omission avoids an interval of equal exponents.

For \(\sqrt{\beta-1/2}<a<1/2\), \(u=2a\) gives \(f-h=a^2-(\beta-1/2)>0\). For \(1/2\le a<1\), values of \(u\) close enough to 1 give \(f>h\) since \(1-\beta>1/4\). In either case an open interval of \(u>a\) gives a consistent magnitude proposal. Larger changes already open the extreme gate. Below the detection threshold the maximum of \(f-h\) is negative, and the extreme gate stays closed. Let nested finite grids exhaust a dense subset omitting the exceptional point. The limiting risk for each grid is an upper bound on the limsup of the optimal risk. The proposals from counts have magnitude at most one in normalized units, so the same fourth-moment argument and then dominated convergence over grids give (1). No uniform convergence for a fast growing adaptive grid is asserted. ∎


## Finite numerical comparisons

**More efficient use of the extreme.** The asymptotic gate (2) can be badly biased by the offset between the leading extreme scale and the actual order statistic. For the known-origin one-sample density \(f_\delta\) at change \(\delta\), write \(H_\delta(y)=P_\delta(|Y-\theta|\le y)\). With \(n\) observations, the density of the signed observation farthest from the true origin is
\(n f_\delta(x)H_\delta(|x|)^{n-1}\)
in centered coordinates. We form a ratio of numerical integrals for the posterior mean of \(\delta\) using this density and its normal prior. We **substitute** the pilot mean for the unknown origin and form the extreme about that pilot. This is an implementable rule with approximate numerical evaluation. It is not a conditional expectation given the actual pilot-based extreme. For each archive the pilot is held out from the other observations, with the same \(m,p,s_m\). [Implementation](../../experiments/extremes.py).

The [simulation](../../results/rare/extremes.csv) samples each epoch's count and both extrema. For \(n\ge2\) iid uniforms, draw the minimum \(U=1-e^{-E_1/n}\) with a rate-one exponential \(E_1\), then \(1-\max=(1-U)(1-e^{-E_2/(n-1)})\) using an independent exponential. This follows from the conditional uniform law on the remaining interval. Transform by the standard normal quantile and scale and shift the two groups separately. Empty groups and singletons are handled explicitly. The pilot mean is a conditional normal given its fresh count. This samples the required law without simulating every value of a large archive. [Direct control](../../results/rare/extreme_direct.csv).

**A lower benchmark.** With old level and absolute change given, standardize by measurement SD and let \(\delta=d/\sqrt{s_m}\). Write \(f_+,f_-\) for the resulting one-observation densities under signs \(\pm\), \(L(x)=\tfrac12\log[f_+(x)/f_-(x)]\),
\[
 A(v)=\int \sqrt{f_+(x)f_-(x)}\cos(vL(x))\,dx,\qquad A=A(0).
\]
For \(m\) observations let \(F_\pm\) be the corresponding product densities. Conditional squared-error risk equals \(d^2\) times
\[
 J_m=\int\frac{2F_+F_-}{F_++F_-}
     =\int_0^\infty \operatorname{sech}(\pi v/2)A(v)^m\,dv,\qquad
 A^{2m}\le J_m\le A^m.
\]
The first integral is over the whole data vector. Rewrite the integrand as \(\sqrt{F_+F_-}\operatorname{sech}(\sum L)\). Fourier inversion [as in (1) here](epochs.md) and symmetry yield the transform. The upper bound uses \(\operatorname{sech}\le1\). Cauchy–Schwarz on the square roots of the harmonic and arithmetic means gives the lower bound. Supplying all dates as well bounds \(J_m\) below by \((1-p)^m\). In this last statement known \(d\) and a nonblank set of fresh dates can still leave some sign loss due to measurement error.

For stable [numerics](../../experiments/extreme_oracle.py), integrate the following small, positive quantity under the symmetric one-sample mixture instead of subtracting an affinity very close to one.
\[
 1-A(v)=\mathbb E\left[
   \frac{(1-e^{-|L|})^2}{1+e^{-2|L|}}+
   2\operatorname{sech}(L)\sin^2(vL/2)
 \right].
\]
Use log1p for powers. At large \(\delta\),
\(1-p\le A\le 1-p+2\sqrt{p(1-p)}e^{-\delta^2/8}+p e^{-\delta^2/2}\)
by expanding an upper bound on the square root of the mixture product. This controls the omitted tail after analytically separating constant limits. For \(\delta>24\) even \(2m\) times the excess is below \(3\,10^{-19}\) in the numerical range. For the real-frequency integral \(|A(v)|\le1\) in the complex strip \(|\operatorname{Im}v|\le1\) by the geometric-mean representation and \(|\cos(vL)|\le\cosh L\). Thus the trapezoid bound [used here](finite_epochs.md) can also be used with a shift of \(3/4\), replacing \(\sqrt2\) by \(1/\cos(3\pi/8)\) and \(\pi/h\) by \(3\pi/(2h)\) in the alias bound. The remaining Gaussian integrations use two quadrature resolutions. Their agreement is a diagnostic. A [separate integer enclosure](three.md) is used for the finite nonmonotonicity claim.
