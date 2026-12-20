# Moving below tangency can separate the mean and the typical lifetime

[Question](../../research/design/H-moving.md) · [Regular graph limit](critical-graphs.md) · [Cubic coefficient](saddle-mean.md) · [Origin of the two time scales](../../research/design/H-contact-limits.md)

All results in this note concern the specified count process. The gap below a selected graph's deterministic threshold is a design variable. It need not be realized by any physical system. This analysis is meant in particular to test a potential inference from simulation, that many short lifetimes imply a short mean.

## Statements and assumptions

Consider a fixed regular access graph with a positive contrast eigenvalue as in [H4b](critical-graphs.md). Keep the same rounding of both layers at exact uniformity and the **critical** density \(\theta\). The new parameter sequence is
\[
               B_K=b_K\rho=B_*-\Delta_K,\qquad \Delta_K\downarrow0.
\]
No monotonicity of the sequence is needed. All logarithms are natural. Let \(J=\log r>0\) with r as in H4b for the largest contrast eigenvalue \(\mu\). The derivative of log growth with respect to the previous density, at the critical point, is
\[
  \nu=\frac{b_*\mu a}{k(a+B_*\theta)^2 r(2r-1)}.
\]
Write
\[
\begin{split}
 A_0&=1-\gamma/\kappa^2,\qquad
 h=\sqrt{\alpha\Delta_K/\kappa},\qquad L_K=\log K,\\
 F_K&=\frac{\pi}{2\sqrt{\alpha\kappa\Delta_K}}+
                    A_0\log(1/h),\\
 W_K&=J F_K-\frac{\nu}{\kappa}\log(1/h)-\tfrac12 L_K.              \tag{1}
\end{split}
\]
Here \(\alpha,\kappa,\gamma\) are the homogeneous projected constants in the preceding notes. \(W_K\) is a deterministic number in this note. T denotes the first empty date.

**Claim.**

* If \(W_K\to+\infty\), then for some \(c_1,c_2>0\), \(\Pr(e^{c_1 K}<T<e^{c_2 K})\to1\).
* If \(W_K\to-\infty\), then
\[
               T=F_K+L_K/|\log a|+O_p(1).                          \tag{2}
\]
The first time at or below a fixed fraction strictly between 0 and \(\theta\) is \(F_K+O_p(1)\).
* **In both regimes, and even without assuming either sign of divergence**, the mean lifetime satisfies
\[
                   0<\liminf K^{-1}\log E T
                      \le\limsup K^{-1}\log E T<\infty .             \tag{3}
\]
In fact (3) holds uniformly in a sufficiently small fixed parameter neighborhood of \(B_*\) for these preparations.

The second and third claims are compatible. On the rapid-loss side, with probability tending to one the time is \(O(\log K)\), including the last low-density decline. Rare realizations can carry the expectation. Ordinary finite ensembles need not see any representative of this tail. The \(O_p(1)\) in (2) asserts tight errors in probability, without a bound on their expected absolute values.

For \(\Delta_K=C/L_K^2\) with C fixed positive, the first-order dividing constant is
\[
                       C_*=\pi^2 J^2/(\alpha\kappa).                \tag{4}
\]
Below this constant the long-lived outcome dominates and above it the short-lived one dominates. At \(C=C_*\), use the sign of \(A_0 J-\nu/\kappa\) if nonzero. This last distinction is extremely slow, on a \(\log\log K\) scale. Neither leading rule specifies the probability of each outcome at bounded \(W_K\).

## 1. An exact deterministic reference and its gain

Use the deterministic symmetric path \(n_{-1}=n_0=\theta\),
\[
 n_{t+1}=S(n_t(a+B_K n_{t-1})).
\]
For each fixed K the path decreases to zero by [the deterministic classification](traffic.md). Take N to be the first t with \(n_t\le\theta-\delta\), for a small fixed positive \(\delta\). On the symmetric path the linear response of a leading contrast to a perturbation of the current layer only is
\[
 l_{-1}=0,\quad l_0=1,\quad
 l_{t+1}=l_t+C_t l_{t-1},\qquad
 C_t=\frac{b_K\mu n_{t-1}}{k(a+B_K n_{t-1})}.                       \tag{5}
\]
We show
\[
 N=F_K+O(1),\quad
 \log l_N=J N-\frac{\nu}{\kappa}\log(1/h)+O(1).                      \tag{6}
\]

**Density.** Use \(z_t,d_t,y_t\) from [the mean calculation](saddle-mean.md), now with no noise. The deterministic map is smooth. For \(|z|\) small,
\[
 |d_{t+1}|\le\beta |d_t|+C(z_t^2+d_t^2+h^2),\quad
 |z_{t+1}-z_t|\le C(z_t^2+d_t^2+h^2).
\]
Starting with \(z=d=0\), contraction as in [the leading proof](saddle.md) gives \(|d_t|\le C_1(z_t^2+h^2)\) up to and including the crossing. In particular y and either density displacement differ by \(O(y^2+h^2)\). Substitution of the adjusted coordinate gives
\[
       y_{t+1}-y_t=-\kappa(y_t^2+h^2)+\gamma y_t^3
                     +O(h^2 |y_t|+(y_t^2+h^2)^2).
\]
This decrement is comparable to \(y_t^2+h^2\), and \(y_N=-\delta+O(\delta^2+h^2)\). It follows that \(\sum_{t<N}y_t^2=O(1)\) by telescoping, and \(N=O(1/h)\) by comparing increments of \(\arctan(y/h)\). The step is a small fraction of \(h+|y|\), so the denominators in this comparison stay comparable throughout each step.

Taylor expansion now gives two more precise identities, with \(\nabla\) denoting the one-step forward difference,
\[
\begin{split}
 \nabla\frac{\arctan(y/h)}{\kappa h}
   &=-1+(\gamma/\kappa-\kappa)y+O(h+y^2),\\
 \nabla\log(y^2+h^2)&=-2\kappa y+O(h^2+y^2).
\end{split}                                                        \tag{7}
\]
The term \(-\kappa y\) in the first equation is the quadratic Taylor term from the discrete deterministic update. The cubic error after Taylor expansion of the arctangent potential is \(O((h+|y|)^2)\). Summing the second equation gives \(\sum_{t<N}y_t=-\log(1/h)/\kappa+O(1)\). Summing the first then gives N in (6). This calculation needs the negative half of the passage since the preparation is at tangency. A fixed higher preparation would have a different leading duration.

**Contrast.** For \(t\ge1\), \(u_t=l_t/l_{t-1}\) satisfies \(u_1=1,\ u_{t+1}=1+C_t/u_t\). On this interval \(C_t\) is bounded above by a constant below 1/2 and below by a positive constant. The recursion in u is a uniform contraction on \([1,\infty)\). Thus the sum of distances between \(u_{t+1}\) and the instantaneous fixed point \(r_t=(1+\sqrt{1+4C_t})/2\) is bounded by a constant times the initial discrepancy plus the total variation of \(r_t\). The latter is bounded by monotonicity of the density. Since
\[
              \log r_t=J+\nu y_t+O(h^2+y_t^2),
\]
summing gives the other identity in (6). This loss of gain near the lower edge acts in the opposite direction to the positive duration correction when \(A_0>0\).

## 2. Following a time-varying linear response

Write \(Z_t\) for the two density and two share deviations **from the reference at date t**. Share deviations are from the uniform vector in both layers. All statements in this section stop by N. Let \(R_t\) be the derivative of the full map on that reference. By regularity it is block diagonal in density and the contrast eigenspaces. On the top space each coordinate satisfies (5). On the complementary blocks there exists a fixed equivalent norm with operator bounds strictly below r for all sufficiently small \(\delta\) and all large K. Indeed their limiting spectral radii at tangency are strictly less than r. Choose the norm for that matrix first, then use continuity. It follows by taking the neighborhood small enough that
\[
 \|R_{t-1}\cdots R_i\|\le C\, l_t/l_i
\]
and that the bound has an additional exponentially decreasing factor in \(t-i\) on the complementary blocks. Here are details of the comparison. On the top space any solution divided by \(l_t\), from dates at least 1, satisfies a weighted averaging equation on its last two values with weights \(1/u_{t+1}\) and \(1-1/u_{t+1}\). Hence normalized solutions are bounded and consecutive normalized differences contract uniformly. For ratios on the other blocks the same contraction for \(u_t\) used in (6), or monotonicity of the positive recursion in \(C_t\), gives \(l_t/l_i\ge c r_{\min}^{t-i}\), where \(r_{\min}\) can be taken above the complementary operator bound by reducing \(\delta\). This follows directly by comparison from \(l_i\) and previous value zero with a constant coefficient lower bound on \(C_t\). The first step contributes only a fixed factor.

Use \(a_t=l_t/\sqrt K\) for the amplitude scale in this section. Until exit from a small tube around the reference, centered innovations \(\xi_{i}\) have uniformly bounded scaled second moments \(K E\|\xi_i\|^2\) by the [one-step estimates](critical-graphs.md). Extend them by zeros upon stopping. For the linear solution driven by these differences, the supremum norm in units of \(a_t\) is bounded by a constant times
\[
           O(1/\sqrt K)+\sum_{i=1}^N\sqrt K\,\|\xi_i\|/l_i .
\]
Its expectation is bounded uniformly since \(l_i\) grows at least geometrically after the first update. The initial term covers deterministic density rounding. The deterministic remainder of each full update beyond the linear recursion costs \(O(\|Z_i\|^2+K^{-1})\). If the linear bound is at most M, insert a provisional \(\|Z_i\|\le 2 M a_i\) up to t. The propagated remainders at t are at most
\[
                    C M^2 a_t^2 + C a_t/\sqrt K,                    \tag{8}
\]
using \(\sum_{i<t}l_i\le C l_t\). Choose a final scale \(a_t\le s_0(M)\) sufficiently small to obtain the provisional bound by induction, with no tube exit. These inequalities apply on events of probability arbitrarily close to one by first choosing M large. They do not require a pathwise Gaussian approximation on the entire interval.

For deterministic \(t=t_K\le N\) tending to infinity such that both reference densities at t approach \(\theta\), the **linear** solution divided by \(a_t\) converges in distribution to
\[
         (0,0,U,U/r),\quad
         U\sim{\cal N}_{E}(0,H_\mu I_E/(r^2-1)).                      \tag{9}
\]
In fact a unit top-space impulse at date i contributes, after normalization, a factor tending to \(r^{-i}\) for each fixed i. For the constant-coefficient equation \(l_t=(r^{t+1}-(1-r)^{t+1})/(2r-1)\) this is the ratio \(l_{t-i}/l_t\). For changing coefficients, take the first m steps with m fixed, then use the uniform contraction of consecutive normalized differences after m. The normalized current contribution differs from its value at m by at most a constant times the last such difference, which tends to zero as m grows after the K limit. For the old coordinate also use \(u_t\to r\), by the same contraction and convergence of recent coefficients. Complementary blocks decay relatively, and the expected bound on the weighted innovation sum after any fixed cutoff tends to zero with that cutoff. The fixed-update normal limits in H4b give (9). Localization does not affect fixed early innovations since each fixed number of updates stays near balance with high probability. The covariance differs from H4b (7) because the normalizer here includes the full deterministic impulse response, not just \(r^t\).

## 3. Which outcome is typical?

**A fixed target independent of the early amplitude.** We detail an implication of the growing direction used below. In the deterministic critical map there is a cone about the leading subspace, valid at small displacement from the critical state, such that every nonzero state in this cone sufficiently close to the critical state reaches **one fixed protected set** in finite time. The set can be chosen independently of the initial distance inside the cone.

To prove it, decompose displacement from the *fixed critical state* as \(U+V\) in the leading growing subspace and its invariant complement. Use Euclidean norm for the current leading share amplitude u of U, so \(U=(0,0,u,u/r)\), and the contracting relative norm on V used above. The linear changes are multiplication by r and an operator of norm \(r_0<r\). Within \(\|V\|\le\eta\|u\|\) the two nonlinear remainders are \(O(\|u\|^2)\) with constants uniform for \(0<\eta\le1\). Choose a fixed small target amplitude d and \(\eta=C d\) with C large. While \(\|u\|<d\) the cone is invariant, since
\[
 \|u'\|\ge(r-C' d)\|u\|,\qquad
 \|V'\|\le (r_0\eta+C' d)\|u\|\le\eta(r-C'd)\|u\|.
\]
Choose d small so the growth factor exceeds one. On exit \(\|u\|\) is between d and \(2r d\) and the other coordinates are \(O(d^2)\). The estimates (9) of [H4b](critical-graphs.md) then give e and G beyond \(\rho+c d^2\), with both density errors \(O(d^2)\). By the strict-margin construction there, these exits are in the interior of one common protected set. Its threshold excludes stationary values on every support. A fixed exponential time \(e^{c_1 K}\) is protected with probability tending to one uniformly from the set for all sufficiently close coefficients, by one-step concentration. For any compact portion of the cone with the starting amplitude bounded below by a positive constant and above by a constant less than d, the deterministic time required is uniformly bounded. By continuity and fixed-time concentration **entry** therefore also has probability tending to one uniformly there. The lower bound on initial amplitude for this last assertion can be arbitrarily small but is fixed before taking the K limit.

**Long-lived side.** If \(W_K\to+\infty\), then \(a_N\to\infty\) by (6). Fix any small error probability. Choose M to bound the linear history outside that error probability as in (8), and choose a small positive lower bound m and finite upper bound for the norm in (9) outside another such error probability. Take t to be the first date \(a_t\ge s\) for a small fixed s. Then \(s\le a_t\le 2s\), and both t and \(N-t\) tend to infinity, since \(l_i\) has bounded step ratios. The reference densities at t converge to \(\theta\). Otherwise a fixed gap below \(\theta\) within this decreasing path would imply a bounded remaining time to N by fixed-step convergence or (7). Thus (9) applies. Choose s sufficiently small given these probability bounds so that \(2s\le s_0(M)\), the error (8) is a small fraction of \(m s\) relative to the fixed cone width, and the resulting leading amplitude is below d. The random state is then in a compact portion of that cone with starting amplitude bounded below, except for the chosen error probabilities and an \(o(1)\) term. Indeed the reference displacement is \(o(1)\) and the complementary component in (9) tends to zero. Continuing into the common protected set gives the same \(c_1\) for every choice of the error probabilities. Let them tend to zero. The upper bound is the uniform all-attempts-fail argument of H4b.

**Short-lived side.** If \(W_K\to-\infty\), then \(a_N\to0\). The bound (8) gives \(\sup_{t\le N}\|Z_t\|=o_p(1)\). Choose \(\delta\) also small enough for a specified low crossing level below \(\theta\). Then that level is not reached before N with probability tending to one. At N both densities lie a fixed distance below \(\theta\) and above zero with probability tending to one, by the \(O(\delta^2+h^2)\) estimate for d in section 1. The share vectors tend to uniform. In a fixed number of steps with high probability the process reaches the required low level and then a rectangle with two densities below a small c, the current one bounded below by a constant \(c_0>0\). This follows by deterministic comparison from both ends of the compact interval and fixed-time concentration. Balanced classes remain balanced on every fixed interval in the limit.

The [low-count proof](saddle-mean.md) applies up to the first escape from this rectangle through its upper boundary, allowing counts down to zero. Indeed the mean of the next count given all current data is between \(aX-CX^2/K\) and \((a+b_K c)X\), the first coverage dominates blank coverage and the variance is \(O(X)\) conditional on X users and all prior data. For the last estimate, expose only the X assigned old positions, each change affecting boundedly many expected ticket contributions by permutation coupling. Choose c so \(a+b_K c<\sqrt a\). The killed second-moment estimate and the shifted log estimate there give the remaining **stopped** time \((\log K)/|\log a|+O_p(1)\), with bounded mean absolute deviation. To avoid relying on any upper bound for the unrestricted mean in this argument, note that the mean stopped time is already \(O(\log K)\) by the killed expectation. Its probability of an upper escape is at most \(C e^{-c'K}\) times that mean by summing one-step conditional bounds up to the stopping time. This also bounds the contribution of the terminal log at escape. The stopped and unrestricted times therefore agree with probability tending to one. This proves (2), without a mean estimate on the rare exceptions.

## 4. Why even the rapid-loss side has an exponential mean

Consider a fixed small unit-direction perturbation in E of size \(\xi>0\) on the **current** layer at date 1. More precisely, take both densities at \(\theta\), old shares uniform, and current shares \(\boldsymbol{1}/k+\xi u\), with \(u\in E,\ \|u\|_2=1\). The first-order displacement has a nonzero projection \(r/(2r-1)\) in the growing direction. Choose a fixed number of critical deterministic steps large enough that the complementary displacement of this *linear* perturbation is strictly within half the fixed cone aperture relative to the growing displacement. By smoothness at this fixed time, for every sufficiently small positive \(\xi\) the nonlinear orbit is then inside the cone with amplitude between positive multiples of \(\xi\). By section 3 it reaches the same protected set with strict margins. For each such fixed \(\xi\), a whole open neighborhood of the date-1 perturbation also reaches the protected set in a bounded number of deterministic steps, with strictly positive margins. This remains true for parameters in a neighborhood of the critical choice. Conditional on entering the date-1 neighborhood the stochastic process reaches the set with probability tending to one, uniformly there after shrinking the neighborhood.

How costly is this perturbation? Let \(v_i\) be viable counts by label before seating and Y the total seated. For the exact uniform initial data, as \(K\to\infty\),
\[
    v_i/K\longrightarrow P/k,\qquad Y/K\longrightarrow\theta,\qquad
    P=\theta(a+B_*\theta)>\theta
\]
in probability under convergence to the critical choice. Given these counts the seated label vector is a uniform sample without replacement. For a realization close to the displayed limits, prescribe integers \(y_i\) summing to Y with \(|y_i-Y(1/k+\xi u_i)|\le1\). The strict slack \(P>\theta\) gives \(0<y_i<v_i\) for sufficiently small fixed \(\xi\) and sufficiently close counts, and the prescription reaches the desired date-1 neighborhood. The conditional probability is
\[
                  \frac{\prod_i\binom{v_i}{y_i}}{\binom{\sum_i v_i}{Y}} .
\]
By Stirling's formula its log divided by K tends, as counts approach the displayed limits, to
\[
       \frac Pk\sum_i \mathcal H\!\left(\frac{\theta}{P}
                            (1+k\xi u_i)\right)-P\mathcal H(\theta/P)
\]
where \(\mathcal H(s)=-s\log s-(1-s)\log(1-s)\). This expression tends to zero as \(\xi\downarrow0\), with no linear term. The approximation is uniform in a sufficiently small compact interior region about the specified counts. Choose \(\xi\) so the cost per capacity is below \(c_1/4\), then take a sufficiently small fixed neighborhood of the displayed limits to bound the conditional probability below by \(\exp(-c_1 K/2)\) for all large K. The unconditioned probability of reaching that count neighborhood tends to one. The same estimate holds uniformly under a suitably small fixed change of B by concentration and continuity.

Consequently the expected lifetime is at least
\((1-o(1))e^{c_1 K/2}\). At each update there is a chance at least \((1-g)^{2K}\) of complete loss, so \(E T\le(1-g)^{-2K}\). This proves (3). In particular there is an open interval of fixed subcritical B close enough to \(B_*\) in which a perfectly uniform deterministic start decays, finite histories typically empty on a logarithmic time scale, yet expected durations are exponential in K. For the fixed-gap version the deterministic time to the low rectangle is finite and independent of K, so fixed-time concentration and the stopped low-count argument suffice.

One can also replace T in this rare-path lower bound by any fixed positive power of T by choosing a smaller initial cost. This is a failure of uniform integrability on the typical time scale. No value of the exponential rate or the fraction of rare outcomes at a particular finite capacity follows from the existence proof.
