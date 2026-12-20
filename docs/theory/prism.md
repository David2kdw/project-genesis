# A probability of escaping symmetric collapse in a triangular prism

[Question](../../research/design/H-prism.md) · [Moving reference](moving-gap.md) · [Critical graph result](critical-graphs.md)

The moving-gap bounds leave the competition unresolved when the accumulated gain divided by \(\sqrt K\) stays of order one. Here a single deterministic separating curve supplies the missing information for one graph. No universality across graphs is assumed.

## A deterministic initial bias

The six labels are vertices of two triangles, joined by a matching. A label reads both other vertices of its own triangle and its matched vertex in the other one. The adjacency spectrum is \(3,1,0,0,-2,-2\), as follows by adding the triangle adjacency to the matrix swapping triangles. Write \(\rho=1/2,\ b=(B_*-\Delta)/\rho\), with all feasibility and rounding assumptions of [H4c](moving-gap.md). Each layer starts at tangency density \(\theta\) in the deterministic comparison. In the stochastic process **all six** starting label counts in each layer are \(\operatorname{round}(K\theta/6)\).

Consider the deterministic slice where labels within a triangle are equally common. Let \(s,w\) be the difference of the shares of the two triangles, now and on the previous date. The previous layer starts with \(w=0\), while the present layer has \(s\in[0,1]\). By symmetry of [the count limit](critical-graphs.md), the slice is invariant with
\[
 e=\tfrac12+\tfrac16 s w,\quad
 n'=S(n(a+b m e)),\quad
 s'=\frac{s+\chi w}{1+\chi s w},\qquad
 \chi=\frac{b m}{6(a+b m/2)},\quad m'=n,\quad w'=s .                 \tag{1}
\]
On this slice \(G=1/2+s^2/6-(s-w)^2/2\). Each coordinate of the map is nondecreasing in the four state variables on the nonnegative domain, and the sign s never decreases. Raising b also preserves this ordering. A solution with initial \(s>0\) that stays active has \(s\to1\), since then \(\chi\) is bounded below and a limiting sign strictly between zero and one would yield a positive increment. By [reciprocal convergence](diversity.md), a persistent solution converges to one of the two positive roots for full exposure \(2/3\) when \(\Delta\) is sufficiently small. At \(\Delta=0\) this coefficient is \(4B_*/3>B_*\), so the roots are distinct and straddle \(\theta\).

**Separating value.** For every sufficiently small \(\Delta>0\) there is a unique \(s_c(\Delta)\in(0,1)\) whose solution converges to the smaller root. Smaller starts decay to zero and larger ones converge to the upper root.

Indeed \(s=0\) yields strict subcritical decay, while \(s=1\) yields a second balanced sign of 1 at the next step and thereafter exposure \(2/3\). The first density then tends to \(\theta\) as the gap tends to zero, so both densities are above the lower root for small gap. Both extreme fates are open conditions on initial states and parameters. A decaying solution reaches two sufficiently small consecutive densities. For the upper fate the exposures eventually approach \(2/3\) with both densities above a point strictly between the roots, so a strict lower comparison applies. Two ordered starts with different positive s yield strict order of the densities after the first exposure difference. They cannot both converge to the lower root. If they did, the density gaps would eventually satisfy
\(d_{t+1}\ge A d_t+C d_{t-1}\)
with fixed positive A,C and \(A+C>1\), by differentiating the limiting lower-root map and using the nonnegative gap of the exposures. The minimum of a positive consecutive pair of gaps could no longer decrease. This also separates two ordered states with strictly different positive current and old signs on any later date. The existence and uniqueness follow by connectedness, order and convergence. Symmetry gives the threshold in absolute value for negative s.

In these same small-gap ranges the cut decreases strictly as b increases. If the same positive s approached the lower root for two different b, the higher b would give weakly larger densities by comparison, while its lower root is strictly smaller. Openness of the two extreme outcomes and uniqueness also give continuity of the interior cut. For each fixed \(s>0\) at \(\Delta=0\) the first density remains \(\theta\), then exposure exceeds \(1/2\) and stays larger. The trajectory reaches the upper regime, by comparison to fixed exposure \(1/2+s^2/6\). Thus \(s_c(\Delta)\to0\).

## Main formula

Take any sequence of positive gaps tending to zero. Define
\[
 \sigma_s^2=\frac{6H_1}{r^2-1},\quad
 z_K=\frac{\sqrt K\,s_c(\Delta_K)}{\sigma_s},\quad
 P_K=2\Phi(-z_K),                                                   \tag{2}
\]
where \(H_1\) is [the one-step share variance (5)](critical-graphs.md) on the unit positive contrast and \(\Phi\) is the standard normal CDF. Let T be time to extinction. For some fixed \(c>0\), and **any** deterministic horizon \(h_K\) with
\[
               h_K/\log K\to\infty,\qquad h_K\le e^{cK},
\]
we have
\[
                        \Pr(T>h_K)=P_K+o(1).                         \tag{3}
\]
In particular the probability gap in (3) need not be divided by \(P_K\) or \(1-P_K\). This is an **absolute** approximation and does not determine probabilities of exponentially rare outcomes or the mean lifetime. If \(z_K\) tends to a finite positive constant z the limiting probability is strictly between zero and one. Such sequences can be designed by continuity of the deterministic cut. No convergence of \(z_K\) is needed.

## Proof

Throughout use the reference path, N and \(l_t\) of [H4c, equations (5)–(9)](moving-gap.md), with \(\mu=1\). Fix the small reference departure level \(\theta-\delta\), choosing \(\delta\) as small as needed for that proof. Then \(N\to\infty\) and the gains grow geometrically after the first step, with bounded consecutive ratios. We will use that at \(t=N-L\) the two reference densities approach \(\theta\) **uniformly as L is increased** in the sense
\[
    \lim_{L\to\infty}\limsup_{\Delta\to0}
       \max_{i=0,1}|n_{N-L-i}-\theta|=0 .
\]
This follows from the uniformly bounded remaining time once the reference is any fixed distance below \(\theta\), by the density calculation of H4c.

### Deterministic gain at the cut

There exist finite positive constants \(c_0,C_0\) such that
\[
                     c_0\le l_N s_c(\Delta)\le C_0                  \tag{4}
\]
for small gaps. In the deterministic equations, a current bias v with zero previous bias has linear response \(v l_t\) and zero density change to first order. Applying the product bound in H4c and its geometric summation of quadratic remainders, the deviation from this linear prediction is uniformly \(O((v l_t)^2)\) whenever \(|v| l_t\) is sufficiently small. This statement is in the full two-layer state, with the signed variable converted into equal shares within triangles. If \(v l_N\) is a sufficiently small positive constant then the date-N state lies in the low basin. Indeed both reference densities are then below \(\theta-\delta/2\), with a compact balanced comparison to two small densities, robust under sufficiently small perturbations. This gives the lower bound.

For the upper bound take \(v=C_0/l_N\), with \(C_0\) large but fixed. Stop at the first t such that \(v l_t\) reaches a prescribed small \(\eta>0\), so it lies between \(\eta\) and \(2\eta\). Choose \(\eta\) sufficiently small for the deterministic remainders to lie well inside the [growing cone](moving-gap.md) relative to the linear amplitude. Next take \(C_0\) large so \(N-t\) is at least any chosen fixed L by the upper bound on consecutive gain ratios. Then for small gaps the reference density displacement is arbitrarily small compared with \(\eta\), and \(l_{t-1}/l_t\) is arbitrarily close to \(1/r\) by contraction of the ratio recursion. The current state is in a compact portion of that cone. Its continuation reaches the protected region at criticality, hence for small gaps also. On this slice that region gives the upper fate, since it keeps both densities above a fixed point strictly above the smaller root at full exposure. This proves (4).

Since \(\log(l_N/\sqrt K)=W_K+O(1)\), (4) and H4c give (3) when \(W_K\to\pm\infty\). It suffices by subsequences to consider \(W_K\) bounded. In that case \(l_N/\sqrt K\) and \(\sqrt K\,s_c\) are bounded above and away from zero, and \(N=O(\log K)\).

### Replacing early randomness by a random start

Let \(m=\lfloor N/2\rfloor\). Write \(a_t=l_t/\sqrt K\), and let \(A_K\) be the **realized signed** difference of triangle shares at m divided by \(a_m\), setting it to zero on extinction. By the linear limit and remainder bound in H4c, since \(a_m\to0\),
\[
                       A_K\Rightarrow N(0,\sigma_s^2).
\]
The unit contrast has values \(+1/\sqrt6,-1/\sqrt6\) on the two triangles, explaining the factor six. Normalizing by the deterministic \(l_t\) cancels the impulse factor \(r/(2r-1)\) in the normalization by \(r^t\).

Compare to a deterministic trajectory of (1) at the actual b, started with current bias \(A_K/\sqrt K\), zero old bias and densities \(\theta\). Outside arbitrarily small probability we may bound \(|A_K|\) by a fixed constant. At m the difference in the **entire** two-date state is \(o_p(a_m)\). In fact (9) of H4c and convergence of the last response ratio place both deviation vectors in the same leading direction up to this error. Density deviations, complementary share components and deterministic quadratic remainders at m are all \(o_p(a_m)\).

For any small probability tolerance, fix a sufficiently large L and compare up to \(t=N-L\). For bounded \(W_K\), \(a_t\) can be made uniformly small by taking L large, though it is bounded below by a positive constant depending on L. With the probability tolerance chosen, H4c (8) bounds both deviations from the reference by \(C a_i\) for \(m\le i\le t\). The difference \(D_i\) of the two trajectories in norm obeys
\[
 \frac{D_j}{a_j}\le C'\left[
   \frac{D_m}{a_m}+
   \sum_{i=m+1}^j\frac{\sqrt K\|\xi_i\|+K^{-1/2}}{l_i}
    +\sum_{i=m}^{j-1} a_i\frac{D_i}{a_i}\right],\qquad j\le t .
\]
Here \(\xi_i\) are the stopped centered innovations. This follows by subtracting the maps along the two paths, with common linear term \(R_i\) and derivative remainder bounded by a constant times the sum of deviations. No independence between \(A_K\) and the later path is needed for the norm inequality. The middle sum has expectation tending to zero and \(\sum_{i=m}^t a_i\) is bounded. The discrete Gronwall inequality yields \(D_t=o_p(1)\) outside events of the specified arbitrarily small probability. This argument retains the nonlinear feedback on density instead of extrapolating the linear contrast through the final selection.

### Deciding the eventual side

By exchanging the two triangles, take the random starting bias to be \(|A_K|/\sqrt K\). Exclude realizations with amplitudes outside the fixed bound and with
\(\big||A_K|-\sqrt K s_c\big|\le\zeta\) for a small fixed positive \(\zeta\). The latter probability is uniformly small as \(\zeta\) decreases since the limiting absolute normal distribution is continuous and the thresholds lie in a compact interval. Take L sufficiently large following these choices.

At \(t=N-L\), the deterministic state for the cut and the comparison deterministic state for the random bias are ordered by (1). The current and old signs at this date have gaps bounded **below** by positive constants depending on L, \(\zeta\) and the amplitude bound. Indeed their linear differences are at least \(\zeta a_t\) and \(\zeta a_{t-1}\) respectively. By choosing L large enough the uniform \(O(a_t^2)\) deterministic remainder is too small to offset these gaps, since \(a_{t-1}\ge a_t/2\). Both cut signs are bounded away from zero by (4) and the same argument.

Pass to subsequences of such deterministic pairs at date t. Their limit follows (1) at the critical parameter in subsequent fixed time. The limiting cut state must converge to the **lower** positive root at exposure \(2/3\). Its signs are positive, and convergence to zero or the upper root would imply the same fate for all sufficiently close states and parameters by the open comparisons, contradicting the choice of the cut. The other limiting state is ordered, strictly separated in the signs and with positive densities. This yields strict order of both densities within two updates. Two such ordered solutions cannot converge to the same lower root by the gap argument above. If the other state is above the cut, it must therefore approach the upper root and enter the interior of the common protected region, since the limiting exposure and G are \(2/3\) and the limiting density exceeds \(\theta\). If it is below the cut and has positive current sign, it must decay. If its current sign vanishes, its old sign vanishes as well since both signs along (1) are nondecreasing. In this last case the density remains below \(\theta\) at date t in the limit. To see this, zero limiting sign forces \(|A_K|\to0\) by the relative error bound on the deterministic linear response above. Both density limits then coincide with the reference values along the subsequence. For fixed L those values are **strictly** below \(\theta\): otherwise the deterministic limit at date N would equal \(\theta\) by continuity of L further steps, contradicting its fixed gap. Equivalently use monotonicity and the one-step lower bound from the reference. Thus the zero-sign limit also decays.

For clarity on the last point, if the older reference density at date t alone tends to \(\theta\), so does its predecessor whenever t is positive since the reference decreases from \(\theta\). The current density would then also tend to \(\theta\). This excludes either limit at the tangency for fixed L.

Consequently, by compactness, the deterministic comparison states in each retained class enter their respective open target regions after a uniformly bounded additional number of dates. For the lower class the target is a small rectangle with densities at most c and bounded away from zero before the remaining decline. For the upper class it is the protected set of H4b with strict margins. The digitized process follows to the corresponding region with probability approaching one apart from the already excluded probabilities, by the state comparison at t and uniform finite-step concentration. In the low case the [stopped low-density argument](moving-gap.md) gives a further \(\log K/|\log a|+O_p(1)\) steps. In the high case the probability of staying active past \(e^{cK}\) tends to one for a fixed small c independent of L. The probability that the comparison state is on the high side is \(2\Phi(-z_K)+o(1)\) by the convergence of \(A_K\) and uniform continuity of its limiting CDF. Sending the exclusion probabilities to zero proves (3). Bounded, positive-divergent and negative-divergent subsequences of \(W_K\) suffice to cover arbitrary sequences.

For bounded \(W_K\) the same argument permits an intermediate horizon \(H\log K\) with any fixed \(H>1/(2J)+1/|\log a|\). Indeed (6) of H4c gives \(N/\log K\to1/(2J)\), the late deterministic steps are bounded for each chosen exclusion tolerance, and the remainder of low trajectories has the stated tight time. The order of choices matters when interpreting finite experiments. A long delay at a deterministic saddle can still cause errors over a given finite horizon.
