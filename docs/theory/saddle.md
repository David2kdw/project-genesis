# Time to extinction near a delayed persistence threshold

[Placement and deterministic threshold](traffic.md) · [Conditional noise](audience.md) · [Reading record](../../literature/notes/density.md) · [Questions](../../research/design/H-saddle.md)

This is a limiting calculation for a specified stochastic model with one-step memory. The quadratic drift, exponents and the mean full-passage law of the scalar noisy saddle-node have precedents, including LM13 and HS21 in the [reading record](../../literature/notes/density.md). The work here is to identify the coefficients for this delayed process and justify the step from local fluctuations to the time of final extinction. No fitted physical conversion from updates to years is involved.

## Histories and an exact observational degeneracy

There are K positions, \(N_t\) users and \(N_{t-1}\) marked positions, each with a single common interpretation. Use the homogeneous version of [H1](traffic.md) with no local reservation or new arrivals. All operations write a mark regardless of success. The age of a mark is exactly one update. At the beginning of a step, conditional on both counts, users are assigned to a uniform subset of positions. An encountered mark is independently visible with probability h. A blank hides the input. Each viable ticket makes a single uniform visit, then on losing retries once independently with probability \(\eta\). Each visited position keeps at most one ticket. Put \(n_t=N_t/K\).

Write q for the uniform reference mass of the high symbol, p for the probability of a zero increment in the external stream, x for the operation setting, R for reset probability and g for ticket reliability. Assume \(0<q<x<1,\ q<p<1,\ 0<R\le1,\ 0<g<1,\ 0\le h,\eta\le1\). Let
\[
 a=g[1+R(q-x)],\qquad b=gR(p-q),\qquad B=bh .
\]
Here \(0<a,b<1\). The high-symbol probability for a user assigned to a marked position is \(q+h(p-q)\), after integrating over disclosure. At an unmarked position it is q. Given high-symbol probability j, the probabilities of two and zero *attempts* are \(Rj(1-x)\) and \(R(1-j)x\), with the balance at one. Each attempt survives independently with probability g.

**Exact identity.** Keep K, the initial counts and \(q,x,R,g,\eta\) fixed. Changing p and h while preserving B leaves the joint law of **every sequence of counts of viable tickets, first and second visits and activations** unchanged. Conditional on the matched positions, assignments have independent fresh increments and revelation coins, so one may draw a high symbol using probability \(q+B/(gR)\) at every encounter with an old mark. All subsequent total-count transitions are the same. Induction proves the identity even for observation until extinction. It need not hold for a log of access flags, original input symbols or a standardized intervention that changes h to a known common value. Even the mutual information of the external symbols can differ. This single-class result does not extend automatically to changing label contrasts.

Let \(S(z)=1-\exp[-z-\eta(z-1+e^{-z})]\) be the deterministic occupancy from viable load z. Write
\[
 F_B(u,v)=S(u(a+Bv)),\qquad \phi(n)=S^{-1}(n)/n .
\]
The [homogeneous classification](traffic.md) gives the critical value \(B_*=\min_{0<n<1}(\phi(n)-a)/n\) and unique tangency \(\theta\). Assume \(B_*\) is interior to the feasible range of B for fixed \(q,x,R,g,\eta\).

## Constants and stochastic limit

Evaluate S and its derivatives at \(z_*=\theta(a+B_*\theta)\) unless otherwise indicated. Define
\[
 \beta=S' B_*\theta,\quad
 \alpha=\frac{S'\theta^2}{1+\beta},\qquad
 \kappa=-\frac{S''(a+2B_*\theta)^2+2S' B_*}{2(1+\beta)}
        =\frac{S'\theta\phi''(\theta)}{2(1+\beta)}>0 .              \tag{1}
\]
The equality uses \(S'(a+2B_*\theta)=1\), \(\phi'(\theta)=B_*\). In particular \(0<\beta<1\). Let U be the limiting variance coefficient of the one-step density innovation given the previous two counts, so its variance is \(U/K+o(1/K)\) when both densities tend to \(\theta\). Define positive scales
\[
 \sigma^2=\frac{U}{(1+\beta)^2},\qquad
 L=(\sigma^2/\kappa)^{1/3},\qquad D=\frac{1}{\kappa L}.
\]
Take \(\epsilon=K^{-1/3}\) and any fixed real \(\lambda\) with
\[
 B_K=B_*+\lambda\,\frac{L}{D\alpha}\epsilon^2+o(\epsilon^2),\qquad
 z_t=\frac{(n_t-\theta)+\beta(n_{t-1}-\theta)}{1+\beta}.             \tag{2}
\]
The deterministic shift \(B_K-B_*\) may be produced by changing an external signal or the probability of revealing a mark within the specified single-class family.

**Claim.** From initial densities converging to two values strictly above \(\theta\), the first time \(T_K\) that \(N_t=0\) satisfies
\[
 \frac{\epsilon T_K}{D}\ \Rightarrow\ H_\lambda,\qquad
 E[(\epsilon T_K/D)^r]\longrightarrow E[H_\lambda^r]\quad(r>0).     \tag{3}
\]
Here \(H_\lambda\) is the passage time from \(+\infty\) to \(-\infty\) for
\[
                   dX=(\lambda-X^2)\,dt+dW.                         \tag{4}
\]
The precise entrance construction is given below. With both initial deviations of order \(\epsilon\) and \(z_0/(L\epsilon)\to u\), replace the entrance by u. Time is measured from date zero. A local version applies to stopped paths between finite levels. A full-passage mean alone does not predict every percentile or the probability of activity at a particular phase.

## Conditional increments

At general current/previous densities u,v, write \(j=q+Bv/(gR)\), \(A=a+Bv\), \(P=uA\). The raw second moment of the number of viable tickets per user is \(A+2g^2 Rj(1-x)\). Excluding repeated allocation of an old site gives covariance \(-B^2v(1-v)/(K-1)\) between distinct users' outputs. Hence at tangency
\[
 V = u[A+2g^2Rj(1-x)-A^2]-B_*^2 u^2 v(1-v),\qquad
 U = S'(P)^2 V+W(P),                                               \tag{5}
\]
where the right sides are evaluated at \(u=v=\theta,\ B=B_*\). W is the conditional variance of occupied counts divided by K in [H2, eq. (6)](audience.md). It includes randomness in the number of unsuccessful first attempts and retries. In the one-visit case \(W(P)=e^{-P}-(1+P)e^{-2P}\). Positive reliability noise and \(S'>0\) ensure \(U>0\).

Here are the bounds needed below. Conditional means of \(n_{t+1}\) equal \(F_{B_K}(u,v)+O(K^{-1})\) uniformly, with centered error \(\xi_{t+1}\) satisfying
\[
  \Pr(|\xi_{t+1}|>h\mid\mathcal F_t)\le C e^{-cK h^2}.
\]
One may condition successively on the hypergeometric number of marked assignments, their independent bounded ticket draws, first visit occupancy, and a second pass on the remaining sites. The input counts are bounded by \(2K\). Occupancy changes by at most one under replacement of one visit. Conditional on viable load P and first coverage f, the expected second increment is \((1-f)[1-(1-\eta/K)^{K(P-f)}]\). This and \(1-(1-1/K)^{KP}\) are uniformly within \(O(1/K)\) of the corresponding smooth exponential expressions on the bounded domains, with bounded first and second derivatives there. Hypergeometric and bounded-difference concentration at each stage, followed by Taylor expansion, give the stated estimates. The two-site occupancy calculation in H2 and the variance of viable tickets give (5) uniformly for shrinking neighborhoods of the tangency. Concentration bounds also give uniform fourth moments \(O(K^{-2})\) for the centered error.

## Local limit and the relevant coordinate

The derivative on two consecutive densities at the critical point has first row \((1-\beta,\beta)\) and second row \((1,0)\). Its eigenvalues are 1 and \(-\beta\). The projection (2) is by the normalized left eigenvector of 1. Writing \(d_t=n_t-n_{t-1}\), Taylor expansion yields uniformly for small deviations
\[
\begin{split}
 d_{t+1}&=-\beta d_t+O(z_t^2+d_t^2+\epsilon^2)+\xi_{t+1},\\
 z_{t+1}-z_t&=\alpha(B_K-B_*)-\kappa z_t^2+\xi_{t+1}/(1+\beta)\\
  &\quad+O(|z_t|^3+|z_t d_t|+d_t^2+
                   \epsilon^2(|z_t|+|d_t|)+K^{-1}).                \tag{6}
\end{split}
\]
The cancellation of the linear terms is the reason for using both dates. For a fixed time horizon in scaled units the maximum error is at most \(\zeta_K=C_0\sqrt{\log K/K}=o(\epsilon)\) with probability tending to one, by the tail estimate with sufficiently large \(C_0\). For \(|z_t|=O(\epsilon)\) and \(d_0=O(\epsilon)\), iteration of the first line gives a geometrically decaying initial contribution plus \(O(\epsilon^2+\zeta_K)\). The first \(O(\log K)\) updates change the scaled projection by \(o_p(1)\) by (6), including the accumulated noise. One may take this initial transient inside a slightly larger compact interval.

On any fixed compact interval of \(X=z/(L\epsilon)\), after the transient the mean increment is
\[
 \frac{\epsilon}{D}(\lambda-X^2+o(1))
\]
and the conditional variance of the martingale increment is \(\epsilon(1+o(1))/D\). To make localization explicit, stop when X leaves the interval or the fast coordinate exceeds its high-probability bound, and extend the martingale after stopping by independent centered normal increments of variance \(\epsilon/D\). On each bounded scaled time interval its predictable quadratic variation converges uniformly in probability to elapsed time. The maximum bracket jump is \(O(\epsilon)\), and the expected maximum squared martingale jump is \(O(\epsilon\log K)\), by integrating the union bound. The martingale functional limit theorem (W07, Theorem 2.1(ii), [reading record](../../literature/notes/density.md)) applies with deterministic time mesh \(\epsilon/D\). Extend the drift outside the interval by a bounded Lipschitz function. Convergence to the integral equation follows by uniform convergence in a representation with continuous Brownian limit and the Lipschitz estimate on the drift. Stop again on exiting. Brownian paths cross regular finite levels immediately after hitting with probability one, so the stopped exit times and sides converge, first on bounded times avoiding atoms, then as the time bound grows. The limiting diffusion leaves any bounded interval almost surely.

For fixed A, with initial value near A the upper boundary R can be removed when obtaining the time to \(-A\) by sending \(R\to\infty\). Indeed the scale density is \(\exp(2V_\lambda(x))\), where \(V_\lambda(x)=x^3/3-\lambda x\). The probability of reaching R before \(-A\) is the ratio of the integrated scale densities from \(-A\) to the start and from \(-A\) to R. This tends to zero. Local convergence holds also for initial projections tending to A with \(d=o(\epsilon)\), uniformly along such sequences.

## From local passage to full extinction

**Getting to a small neighborhood.** First suppose both initial densities tend to the same constant above \(\theta\), and take their finite initial counts equal. At \(B_*\) the deterministic comparison path from this point decreases to \(\theta\). Once it is close, its next decrement is at most \(n_t-F_{B_*}(n_t,n_t)=O((n_t-\theta)^2)\) since the older value is larger. Thus for any sufficiently small fixed \(\delta>0\) one may choose a fixed date with \(\delta/2<z_t<\delta\), \(|d_t|\le C z_t^2\), still on the deterministic path. Enlarge the constant slightly. By fixed-time convergence the random history satisfies the same bounds with probability tending to one. Take \(\delta\) smaller than the initial gap if necessary.

**Width of the transverse coordinate.** On the noise bound in the preceding section, while \(|z_t|\le 3\delta\),
\[
              |d_t|\le C_1(z_t^2+\zeta_K)                             \tag{7}
\]
continues to hold, starting with the preceding bounds. To see this choose \(C_1\) large so that in the first line of (6) the linear term and the \(O(z_t^2+\epsilon^2)+\zeta_K\) contributions together are bounded by \((1+\beta)C_1(z_t^2+\zeta_K)/2\), for large K. The quadratic term in d is an arbitrarily small extra fraction for small \(\delta\). Then \(|z_{t+1}-z_t|\le C_2(z_t^2+\zeta_K)\) and \(z_{t+1}^2+\zeta_K\ge(1-6C_2\delta)(z_t^2+\zeta_K)\), giving the induction for sufficiently small \(\delta\). Constants are chosen in this order. With an initial pair inside the scaled window, a transient of order \(\log K\) as above suffices for the same bound. All uses of the global noise bound in this proof can be restricted to \(O(1/\epsilon)\) dates with an arbitrary fixed prefactor.

**Crossing the outer parts of the small neighborhood.** For A sufficiently large depending on \(\lambda\), \(|z_t|\) between \(L A\epsilon\) and \(3\delta\), and (7) holding, the predictable drift of z lies between \(-C_3 z_t^2\) and \(-c_3 z_t^2\) for constants \(C_3>c_3>0\). This follows from (6) and \(\zeta_K=o(\epsilon)\). The drift claim is conditional on the current state only. We do not condition future martingale increments on satisfying a path bound.

For clarity use successive levels with ratios two, with the first or last subinterval shortened as needed. On the positive side descend from r to \(r/2\) or to the target \(L A\epsilon\), whichever is higher. Until hitting this lower level, stop also at \(2r\), a failure of (7), or \(\lceil C_4/r\rceil\) updates. On the negative side start at \(-r\) and head to \(-2r\) or the target \(-\delta\), whichever comes first. Stop also on returning to \(-r/2\), a failure of (7), or the same time limit. Use the drift bound also down to \(L A\epsilon/2\) by increasing A. Conditional on the starting history, the chance that the stopped centered increment sum exceeds \(r/8\) in absolute value anywhere in this interval is at most \(C_5/(K r^3)\) by the second moment maximal inequality. On the complementary event with the noise bound in force, the process cannot hit the wrong boundary and must cross the desired level before timeout, since the downward drift is at least \(c_3 r^2/4\) in magnitude. Choose \(C_4\) large enough. Overshoots are at most \(C_6(r^2+\zeta_K)\), smaller than \(r/8\) for sufficiently small \(\delta\) and then large K. Subsequent intervals start on the target side of the previous level. One may start the positive sequence of radii at the actual entry projection and the negative sequence at the nominal level \(L A\epsilon\).

Summing the geometric bounds gives total failure probability \(O(A^{-3})+o_K(1)\) and time at most \(C_7/(A\epsilon)\) for the two outer parts together on success. At first crossing of \(+L A\epsilon\) both overshoot and d are \(o(\epsilon)\) for fixed A. Between that time and the first crossing of \(-L A\epsilon\) apply the local result by the Markov property. Its exit again has both errors \(o_p(\epsilon)\). To keep the unscaled noise bound valid, first use any sufficiently large fixed time cutoff and a compact upper level on the middle passage. The limits of its time and supremum allow removal of these cutoffs at arbitrarily small extra probability for each fixed A. An initial pair inside the window requires only the middle and negative passages.

**From the lower side to zero.** At the crossing of \(-\delta\), both densities are below \(\theta-\delta/2\) by (7). Comparison with a deterministic constant start at this lower density and finite-step concentration take both densities below \(c/2\) in a fixed number of updates with high probability. Choose \(c>0\) small enough that \(a+B_K c\le\rho<1\). The expected next count for both densities below c is at most \(\rho N_t\) since no ticket can be seated twice. The chance of exit through c in \(O(\log K)\) steps is exponentially small up to this factor by the concentration inequality. Killing the count on such exit, its expectation after j steps is at most \(K\rho^j\). Hence zero is reached with high probability in \(O(\log K)=o(1/\epsilon)\) further steps. Finite-time convergence away from the saddle and these probability bounds can be applied at the random crossing date.

**Ordering and moments.** There is also an exact order coupling in the full homogeneous chain. For two ordered pairs of counts, use nested old sets, and nested uniform samples for the two current layers, obtained by taking initial segments of a common random permutation. Each common user in the smaller population has at most the access of its counterpart. An attempt count is monotone in its high-symbol indicator with shared reset and final equilibrium coins. Use common thinnings for the shared attempts. Make uniform first visits identical for all common tickets. The first coverage sets are nested, and the number of first failures is nondecreasing when adding tickets. Thus common retry coins and uniform visits for an initial segment of the unsuccessful tickets give nested final occupied sets. The specific identities of failed tickets are immaterial here. This proves the ordering for counts and hence extinction times. Squeezing by equal-count starts strictly above \(\theta\) proves the distributional result for the stated general starts.

The worst initial pair is \((K,K)\). By distributional convergence to a finite time (constructed next), for a sufficiently large finite C and all large K the chance of extinction by \(\lceil CD/\epsilon\rceil\) steps from that pair exceeds 1/2. Restart the comparison from that pair at multiples of this block length. The chance of needing j more blocks is bounded by \(2^{-j}\), giving uniform integrability for every fixed power and (3). This last argument uses the homogeneous comparison. A graph with heterogeneous labels requires a separate bound.

## What is the limiting clock?

Put \(V(y)=y^3/3-\lambda y\) in this section. For starting point x above a lower level l, the mean passage time is
\[
             2\int_l^x dy\int_y^\infty e^{2[V(y)-V(w)]}\,dw .         \tag{8}
\]
Indeed the right side solves \(\tfrac12 u''-V'u'=-1\) with \(u(l)=0\). It is bounded above, as seen from (9) below. Stop at l or at a finite upper level and use the scale estimate to remove the upper endpoint, giving the expectation. One may build the full crossing time as the sum of independent times between consecutive descending integer levels indexed over all integers, each with its diffusion law. By the strong Markov property the law of each finite partial passage agrees with the ordinary first-passage law. The expected total time is finite. This defines \(H_\lambda\), and gives the limit in distribution as the two truncation levels tend to their respective infinities. For a finite starting point take the first segment from that point to the first strictly lower integer and omit the earlier segments. Equivalently the mean contributions omitted at \(|y|>A\) are \(O(1/A)\) by (8), using \(V(w)-V(y)=(w-y)[(w^2+wy+y^2)/3-\lambda]\ge(w-y)(y^2/4-\lambda)\).

Setting \(h=w-y\) and integrating the Gaussian in \(y+h/2\) gives
\[
 M(\lambda)=E H_\lambda
   =\sqrt{2\pi}\int_0^\infty h^{-1/2}e^{-h^3/6+2\lambda h}\,dh
   =2^{1/3}\pi^2\left[\mathrm{Ai}(2^{2/3}\lambda)^2+
                             \mathrm{Bi}(2^{2/3}\lambda)^2\right].     \tag{9}
\]
For the Airy form compare the scalar saddle-node formula in HS21 after reversing orientation. Independently, integration by parts gives \(M'''=16\lambda M'+8M\). The Airy squares solve the same equation by \(\mathrm{Ai}''(x)=x\mathrm{Ai}(x)\) and similarly for Bi. At zero the first three data are \(\sqrt{2\pi}\,2^j 6^{(j+1/2)/3}\Gamma((j+1/2)/3)/3,\ j=0,1,2\), agreeing by the standard Airy values and gamma identities.

For \(s\ge0\) introduce the integral operator
\[
 (Q f)(x)=2\int_x^\infty dy\int_y^\infty
                e^{2[V(y)-V(w)]} f(w)\,dw,\qquad
 u_s=1+s Q u_s .                                                   \tag{10}
\]
The bounded solution exists by successive substitution. For a bounded f, \(|Q^j f(x)|\le\|f\|_\infty (Q1(x))^j/j!\), since \(Q1(w)\le Q1(y)\) for \(w\ge y\). In particular it is unique, positive and decreases to 1 at \(+\infty\). It solves \(\tfrac12 u_s''-V'u_s'=s u_s\). Stopping the discounted solution and using the same scale argument gives
\[
 E e^{-sH_\lambda}=1/u_s(-\infty),\qquad
 E_x e^{-sH_\lambda(x)}=u_s(x)/u_s(-\infty).                       \tag{11}
\]
Thus the passage law can be checked using linear equations or quadrature separately from simulating the entire microscopic population. The limit is for fixed \(\lambda\). There is no guarantee of uniformity over large positive barriers, short observation horizons or changes to the scaling of the final low-density decline.

## Exactly at the center

A useful further check on the normalization comes from splitting the double integral in (8) at zero. Reflection \((y,w)\mapsto(-w,-y)\) maps the region with both coordinates positive to the region with both negative, preserving weights since V is odd. The cross region \(y<0<w\) has integral \(2 I^2\) with \(I=\int_0^\infty e^{-2V(w)}dw\). Consequently
\[
 E_0 H_\lambda(0)=M(\lambda)/2+I^2 .
\]
At \(\lambda=0\), \(I=(3/2)^{1/3}\Gamma(1/3)/3\). Substitution in (9) with the gamma duplication and reflection identities gives \(I^2=M(0)/6\). Thus the mean remaining time from the center is **two thirds** of the full mean. For general \(\lambda\) it lies strictly between one half and the full mean. Even an exactly symmetric potential under simultaneous reflection and reversal of the integration order does not give equal mean durations on the two halves of the stochastic journey. The diffusion can return above zero after first reaching it.

For finite populations these calculations need the [separate starting and ending corrections](saddle-mean.md). The center result concerns a new start at the center or a continuous diffusion hitting it exactly. Replacing a discrete overshoot by zero can change lower-order terms.
