# A boundary law in two distinct replacement processes

We derive the leading constant behind the \(K^{1/3}\) bounds in [the scaling note](scaling.md) and test whether the same argument transfers to a second, asynchronous process. This is a theoretical result for two specified Markov kernels. It is not an empirical claim about abundance in the Universe. [Source comparison](../../literature/notes/extinction.md) documents the prior work, the precise version used, and a normalization ambiguity. The [audit](../../results/scaling/README.md) uses no fitted constants for the asymptotic prediction.

## Two kernels and the proposed result

Call K the maximum count, \(N_t\) the current count, \(J_t\) the state G or B and T the first time zero is reached. Start with at least \(\zeta K\) carriers, any fixed \(\zeta>0\) allowing this, and either sign. Every parameter other than K and the starting count stays fixed as K grows.

**R. Synchronous renewal.** The [one-record count kernel](finite.md) with \(y_B=1<y_G\) and \(0<\alpha<1\). The time unit is one renewal. At low density the mean intensity in B is exactly one, with variance per carrier \(\sigma_A^2=p_B(1-p_B)(H-L)^2\). Write \(P_{BB}\) for the B-to-B transition probability in the large-cohort limit **before conditioning on survival**. Use
\[
 c=(1+\sigma_A^2)/2,\qquad d=1/2,\qquad r=-\log P_{BB}.
\]

**E. Asynchronous encounter.** Use the transition events described in §III and Appendix A1 of [Yahalom, Steinmetz and Shnerb, v2](https://arxiv.org/abs/1902.09538v2), with N there called K here. There are K elementary steps per time unit. First switch signs with probability \(r/K\) each step, \(r=1/\tau>0\). Then move by \(+1,-1,0\) with probabilities \(u_j(n),w_j(n),1-u_j(n)-w_j(n)\) in the new sign j, where
\[
 F=\frac{2n(K-n)}{K(K-1)},\quad Q=\frac{n(n-1)}{K(K-1)},\quad
 u_j=(1-\nu)F p_j,\quad w_j=F(1-p_j)+\nu Q.
\]
Here \(0<\nu<1,\ p_B=1/(2-\nu),\ p_B<p_G<1\). The p's in E are conditional contest probabilities, different from the cue accuracies in R. In B,
\[
 u_B=c\,n(K-n)/[K(K-1)],\qquad w_B=u_B+\nu Q.
\]
The linear drift in B vanishes. In G it is positive near zero density. Use
\(c=2(1-\nu)/(2-\nu)\), \(d=\nu\) and the r just defined. The printed A2 is interpreted by assigning to each branch its switch probability as total mass.

**Claim.** For either R or E, with \(b=K^{1/3}\),
\[
 \lim_{K\to\infty}\frac{\log ET}{b}=I,\qquad
 \frac{\log T}{b}\xrightarrow{p} I,\qquad
 I=\frac{\mathrm B(1/3,1/3)}{2}
             \left(\frac{r^2}{cd}\right)^{1/3}. \tag{1}
\]
The time convention matters for finite estimates. A polynomial rescaling of time leaves (1) invariant. These are logarithmic equivalents. They do **not** assert that \(ET/\exp(Ib)\to1\).

## How the coefficient arises

At counts \(n=b^2z\), define a positive slope
\[
 a(z)=\frac{2r}{d z^2+\sqrt{d^2 z^4+4rcz}},\qquad
 cza(z)^2+dz^2a(z)=r.
\]
Near zero it grows as \(z^{-1/2}\) times a constant and at infinity it decays as \(z^{-2}\) times a constant. The integral of a is the area in \((z,a)\) with \(cza^2+dz^2a\le r\) in the positive quadrant. Put \(z=(cr/d^2)^{1/3}x,\ a=(dr/c^2)^{1/3}y\). The resulting region is \(xy(x+y)\le1\). With \(t=x/(x+y),w=x+y\) the area element is \(w\,dw\,dt\), and \(w\le[t(1-t)]^{-1/3}\). This proves
\(\int_0^\infty a(z)\,dz=I\).

We will match upper and lower exponential bounds on each compact strip \(\ell\le z\le R_0\), then let \(\ell\downarrow0,\ R_0\uparrow\infty\). Define \(s_\pm(z)=(1\pm\epsilon)a(z)\) for fixed \(0<\epsilon<1\) and extend both to all \(z\ge0\) by clipping the argument to that strip. Define
\[
 \Phi_\pm(z)=\int_0^z s_\pm(v)\,dv,\qquad
 f_\pm(n)=\exp[-b\Phi_\pm(n/b^2)].
\]
The extended slopes are positive, bounded and Lipschitz for fixed endpoints. In particular \(0<f_\pm\le1\), even on jumps across the lower boundary. Define \(A(z,s)=czs^2+dz^2s\). Uniformly on the strip,
\(A(z,s_-)\le(1-\epsilon)r\) and \(A(z,s_+)\ge(1+\epsilon)r\).

## Local ratios in the encounter process E

Write \(f=f_\pm\), \(s=s_\pm(z)\), and M for next count. In a step **given the sign used in the contest**,
\[
 \frac{f(n\pm1)}{f(n)}
 = 1\mp s/b+s^2/(2b^2)+O(b^{-3}).
\]
This follows from the Lipschitz bound, so includes steps leaving the strip. In B, \(u_B=cz/b+O(b^{-2})\), \(w_B-u_B=dz^2/b^2+O(b^{-4})\). Consequently
\[
 L_B=\frac{E_B f(M)}{f(n)}=1+\frac{A(z,s)}K+o(K^{-1}).
\]
For G there is a positive lower bound of order \(b^{-1}\) on \(u_G-w_G\) on the strip, so \(L_G\le1-C/b^2\) for some \(C>0\). Errors are uniform on each such strip.

## Local ratios in the renewal process R

Here a one-step move need not be small. In B the intensity A of all claims is a sum of n bounded independent terms of mean one. The conditional characteristic function, or the elementary central limit theorem applied in two stages, gives, as \(n/b^2\to z>0\),
\[
 \frac{M-n}{b}\ \Rightarrow\
 {\cal N}(-z^2/2,\ (1+\sigma_A^2)z).
\]
For detail, \((A-n)/b\) converges to a centered normal of variance \(\sigma_A^2 z\), including the zero-variance case. The slot mean
\(K(1-e^{-A/K})=A-A^2/(2K)+O(A^3/K^2)\)
has correction divided by b converging to \(-z^2/2\). The conditional variance of M divided by \(b^2\) tends to z in probability. The conditional characteristic function of the centered binomial noise divided by b therefore tends in probability to \(\exp(-z t^2/2)\) at argument t by the expansion of the Bernoulli characteristic function. It is bounded in modulus by one. Multiplying by the characteristic function factor for the random mean and averaging yields the stated joint-noise limit.

On bounded values of \((M-n)/b\), the log test-function ratio differs from \(-s(M-n)/b\) by \(O((M-n)^2/b^3)\). For large downward jumps use \(f(M)/f(n)\le\exp[\sup s\,(n-M)_+/b]\). Its second moment is uniformly bounded by (1) of the [scaling note](scaling.md) with \(\lambda=2\sup s/b\), since \(y_B=1\). The uniform integrability permits expectation of the limiting ratio. Furthermore, conditional on the correct action count and M, the probability of either new sign j converges in probability to \(P_{Bj}\), since \(c_{\rm correct}/n\to p_B\). Cauchy–Schwarz controls the product with the test ratio. Thus
\[
 E_B\!\left[\frac{f(M)}{f(n)}\mathbf1_{\{J'=j\}}\right]
 =P_{Bj}\exp(A(z,s))+o(1).
\]
The subscript B denotes the **starting** sign in R. In G, \(M/n\to y_G>1\), the slope is bounded away from zero on the entire extended domain, and the ratio tends to zero in probability. The same second-moment bound, using \(y_G>1\), gives \(E_G[f(M)/f(n)]=o(1)\). Compactness and the sequential argument for every converging sequence of z make the errors uniform on the strip.

## Rare loss cannot be much faster

Use \(H(n,j)=h_j f_-(n)\) with \(h_B=1\) and \(h_G\in(0,1)\) small and fixed. We show \(EH(M,J')\le H(n,j)\) on the strip for all sufficiently large K.

- In E, starting in B, the ratio is \((1-r/K)L_B+(r/K)h_G L_G\), at most \(1+[A(z,s_-)-r(1-h_G)+o(1)]/K\). Take \(h_G<\epsilon\). Starting in G the negative term of order \(b^{-2}\) dominates the sign-switch term \(O(K^{-1})\).
- In R, starting in B, it is \([P_{BB}+h_G P_{BG}]\exp(A(z,s_-))+o(1)\), strictly below one for sufficiently small \(h_G\) because \(P_{BB}=e^{-r}\). Starting in G it is \(o(1)/h_G\).

For \(n\ge R_0 b^2\), the one-step expectation is bounded by \(C f_-(R_0 b^2)\) with C independent of K. In E a step decreases n by at most one. In R use monotonicity of the count given a coupled set of action and claim draws to compare to B at \(\lfloor R_0 b^2\rfloor\), using \(h_j\le1\) and the ratio bound there. Extend f to real arguments by the displayed definition.

Stop H on first reaching \(n\le\ell b^2\). The expected stopped value at step t is at most \((1+Ct)f_-(R_0 b^2)\), as the initial count exceeds the strip for large K. At low entry the value is at least \(h_G f_-(\ell b^2)\). Thus
\[
 \Pr(T\le t\text{ elementary steps})\le
 \frac{1+Ct}{h_G}\exp\left[-b(1-\epsilon)
                         \int_\ell^{R_0}a(z)\,dz\right].
\]
Send \(R_0\) up, \(\ell\) down and \(\epsilon\) down after the large-K bounds, each fixed for any prescribed margin. This proves the lower inequalities for both parts of (1).

## A descent across the strip

For an upper lifetime bound it suffices to exhibit a path event of the right log probability in polynomially many steps, uniformly over initial states. Start in B with \(n\le R_0 b^2/2\) and choose \(0<\ell<R_0/2\). If already at \(n\le\ell b^2\), skip this stage. Otherwise follow the chain until reaching the low boundary \(n\le\ell b^2\), reaching \(n\ge R_0 b^2\), or leaving B. Give a switch precedence over boundary hits and assign zero test value on that event.

The killed function \(f_+\) is subharmonic on this strip. In E the surviving ratio is \((1-r/K)L_B\ge1\), and in R it is \(P_{BB}\exp(A(z,s_+))+o(1)>1\). The exit time is almost surely finite since leaving B has probability bounded below by \(r/K\) or \(\eta\) respectively at each step. The stopped function is bounded by one. Its expected exit value is at least the starting value. A high exit contributes at most \(f_+(R_0 b^2)\) and a low exit at most one. The probability of reaching the low set while remaining in B is therefore at least
\[
 f_+(R_0 b^2/2)-f_+(R_0 b^2)\ge
 \tfrac12\exp[-b(1+\epsilon) I]
\]
for large K. Indeed \(\int_0^{R_0/2}s_+\le(1+\epsilon)I\), since clipping a decreasing integrand lowers the integral near zero. Clipping also accounts for overshooting the low threshold in R. By the geometric switching bound, this probability is reduced by at most \(e^{-C b}\) on truncating at sufficiently many multiples of b renewals in R or Kb elementary steps in E. C may be chosen above \((1+\epsilon)I\).

## Entering the strip at the top

Here and below constants in the additional log costs can be chosen independently of \(\ell\) and \(R_0\) (for \(R_0\ge1,\ 0<\ell<1\)). We first need to reach \(n\le R_0 b^2/2\) in B at log cost at most \(C b/R_0+o(b)\).

In R use the forcing construction of the [scaling note](scaling.md) for one preparation step and \(m=\lceil 8 b/R_0\rceil\) bad renewals, including a final B sign. These events depend on separate uniform variables. The expected count under forcing is at most \(2K/m\), giving conditional success probability at least 1/2 by Markov's inequality. The probability cost is at most \(O(b/R_0)+O(1)\) in negative log.

In E switch to B if necessary and stay there for \(m=\lceil 10 Kb/(\nu R_0)\rceil\) steps. Under this sign forcing, if the current mean count is x, the next is at most \(x-\nu x(x-1)/[K(K-1)]\) by Jensen, and is always at most x. Thus the positive part of \(x-1\) after m steps is at most \(K(K-1)/(\nu m)\), by taking reciprocals whenever it remains positive. This gives the required conditional probability for large K. The negative log cost is at most \(O(\log K)+O(b/R_0)\), including an initial switch of probability \(r/K\) if needed.

## Finishing at the bottom

We now show that starting in B from \(n\le\ell b^2\), loss can be completed at additional log cost at most \(C\sqrt{\ell}\,b+o(b)\).

In R force B for \(m=\lceil \sqrt{\ell}\,b\rceil\) renewals. The independent branching comparison in the [scaling note](scaling.md) bounds the probability of total loss from below by \(\eta^m(1-2/m)^{\ell b^2}\). It has the required order. No ambiguity about signs after hitting zero affects the count path.

In E use \(v(n)=e^{-D\sqrt n}\). For \(1\le n<K/2\), concavity of the square root gives
\[
 \frac{v(n-1)+v(n+1)-2v(n)}{v(n)}
 \ge 2\cosh(D/(2\sqrt n))-2\ge D^2/(4n).
\]
In B the downward probability is at least the upward one, \(u_B\ge c n/(2K)\), and the extra downward drift only helps. Consequently
\((1-r/K)E_B[v(M)]/v(n)\ge(1-r/K)(1+cD^2/(8K))\ge1\)
for fixed D sufficiently large and large K. Stop on zero, \(n\ge K/2\), or a switch, with value zero on a switch. As before, the expected stopped value is at least its initial value. Thus the probability of loss before either a switch or a high exit is at least
\[
 e^{-D\sqrt{\ell}\,b}-e^{-D\sqrt{K/2}} .
\]
The no-switch tail again permits truncation to \(O(Kb)\) steps with negligible reduction.

## Joining the estimates

The Markov property joins the three stages. Hitting zero prematurely already counts as success for the loss event. For any fixed margin \(\xi>0\), choose \(\epsilon\) small, \(R_0\) large, and \(\ell\) small enough. Then from every positive state the chance of loss within a polynomial-size block is at least \(\exp[-b(I+\xi)]\) for large K. Geometric domination and the negligible logarithm of the block length give \(\limsup b^{-1}\log ET\le I\). Markov's inequality gives the upper tail in probability, finishing (1).

For R a fresh empty record changes neither conclusion by concentration after the first renewal. The single-founder **mean** extension in the scaling note also gives the same coefficient, since the chance to reach a positive fraction of K has a positive lower bound independent of K. This last extension is not being asserted here for the encounter process.

## Interpretation and boundaries

A rare critical spell need not last the *typical* loss time in an always-critical world. Costly, unusually fast demographic decline can coincide with a shorter critical spell. The balance occurs near a count of order \(K^{2/3}\). The leading coefficient depends on the cost of staying in the bad state, critical variance and the first crowding correction. Agreement of (1) across two kernels is a specific robustness check. A different density dependence, unbounded common shocks, collective rescue, persistent substructure, an additional memory state or vanishing switch rates would require a new argument. A finite-size fitted slope alone cannot settle any of these questions.
