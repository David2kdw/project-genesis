# Finite extinction time at critical independent allocation

[Allocation law and constants](offers.md) · [Design](../../research/design/F-slow.md) · [Related work and reading record](../../literature/notes/conventions.md)

This proof is for discrete simultaneous updates. The number of active locations need not be Markov. It uses a nonnegative weighted size, control of times near both ends of the scale, and the Poisson equations for all moments. A closely related scalar logistic diffusion limit, including hitting time, is already known for a continuous-time birth–death chain. See Foxall, [Theorem 4](https://arxiv.org/abs/1805.08339v2). The square-root scaling itself is not a new conjecture. The question for this process is whether the moving controllers, nonmoving marks, and shared assignment suffice to change that result.

## Claim

Fix the binary F1 parameters with independent offers. For fixed \(0<\mu\le .02\), set \(\lambda=\lambda_b(\mu)\). Use all 12 types. A separate case allows \(\mu=0,\ \lambda=\lambda_b(0)\) by continuity of the formula, **if all controllers always have the same common pair of compatible signs and any valid marks have that same sign**. In this second case retain only the two types (with or without a valid mark), which form a closed set up to extinction.

Use column counts \(Z_j\), total \(m_j=\mathbf1^\top Z_j\), capacity K, \(H=\sqrt K\), and \(\tau=\inf\{j:m_j=0\}\). In this note H denotes the scale, not the reservation rate. Let M be the mean column update with all pooled tickets reaching blanks, and \(\pi\) its right Perron vector of unit mass. Normalize the score from the [allocation proof](offers.md) by \(P_0\) to form \(\ell\), so \(\ell^\top M=\ell^\top,\ \ell^\top\pi=1\). Define
\[
 X_j=\ell^\top Z_j/H.
\]
Put \(C_i\) equal to the vector of **all** descendants of one type i under the dilute law, including the local reservation if made. Set
\[
 \sigma^2=\sum_i\pi_i\,\operatorname{Var}(\ell^\top C_i)>0.
\]

The variance must use the joint law of delivered tickets, reservation, and the two independent setting changes for each child. It is not the variance obtained by treating the total number delivered as Poisson or by drawing the parent type afresh inside the variance.

Let B be \(B_2\) of the allocation proof for \(\kappa=1/2\) at positive error. At zero error in the stated closed set use instead
\[
 B=\frac{(1-t_0)^2(1/2-\alpha)}{1+\alpha t_0},\qquad
 t_0=(1-a)/b,\quad \alpha=b+(1-a)j_1/h_1.
 \tag{1}
\]
For every integer \(p\ge1\), uniformly over all allowed initial counts,
\[
 E[(\tau/H)^p]=u_p(X_0)+o(1)
 \tag{2}
\]
where \(u_0=1\) and
\[
 u_p(x)=\frac{2p}{\sigma^2}\int_0^x
       \exp(B z^2/\sigma^2)\int_z^\infty
        \exp(-B y^2/\sigma^2) u_{p-1}(y)\,\frac{dy}{y}\,dz .
 \tag{3}
\]
The statement is absolute, not a relative error when \(X_0\) tends to zero. Uniformity is over starting censuses at fixed error, not over the error parameter. If \(X_0\to x\) in the extended nonnegative reals, the scaled time converges in law to a distribution uniquely determined by these moments. In particular, from **any fixed positive initial fraction**
\[
 \boxed{\ E\tau\sim \frac{\pi_{\rm circ}^{3/2}}{2\sigma\sqrt B}\sqrt K\ } .
 \tag{4}
\]
Here \(\pi_{\rm circ}\) is the circular constant. To evaluate the integral at infinity for \(p=1\), interchange order and substitute \(z=uy\). Integrating the Gaussian over y gives \(\sqrt{\pi_{\rm circ}}\sigma/(2\sqrt B)\) times \((1-u^2)^{-1/2}\). Integration from zero to one supplies the remaining factor.

## Two facts about the dilute limit

First, M is primitive with unit root and \(\ell\) is strictly positive for every fixed error in scope. The positive-error case follows from the allocation proof. For the two-type case the matrix is strictly positive. The fraction with a valid mark under \(\pi\) is \(t_0\) since the reservation rate averaged under this mixture is \(\lambda_b(0)(h_1+j_1 t_0)=t_0\) and the average viable count is one. At zero error the limiting score before normalization is \(2(1+\alpha y)\), \(y=1\) on that mark and zero on blanks. It gives a positive left eigenvector. Each parent can leave no children or a positive number, so its weighted variance is positive.

Write F for the full census update on fractions under the deterministic independent-offer law. It is analytic near zero with
\[
 F(z)=M z+Q(z)+O(\|z\|^3),
 \qquad \ell^\top Q(\pi)=-B
\]
for a quadratic map Q. In the positive-error case this coefficient was computed in [the decay proof](offers.md). At zero error all signs agree. Per unit of density squared, competition removes \((1-t_0)^2/2\) would-be blank recipients. Reaching a valid mark instead of a blank increases the unnormalized score by \(2\alpha\), with leading mass \((1-t_0)^2\) per unit of density squared. Dividing by \(2(1+\alpha t_0)\) yields (1).

Second, set \(V(z)=e^{.23 n}\ell^\top z,\ n=\mathbf1^\top z\). There is a constant \(c>0\) such that
\[
 V(F(z))-V(z)\le-c n^2\qquad (0\le n\le1). \tag{5}
\]
Indeed the compact normalized composition domain has a strictly positive margin in inequality (4) of the allocation proof at each fixed positive error. At zero error in our two-type set the sign product x is always positive. The corresponding \(x_+=x_-=1\) rows of the [coefficient table](../../results/handoff/margins.csv) have strictly positive entries even at zero error. The other score and absolute-value inequalities hold by continuity. Carry this uniform gap through (3) of that proof, noting that the factor \(c(q)/(1-nH_{\rm rate})\) is bounded away from zero. The exponential factor at the next step is at least one. This gives (5) also in the restricted zero-error case.

## Finite-step estimates

All constants below may depend on the fixed parameters. A prime denotes the next renewal conditional on the complete current census. Put \(z=Z/K,\ m=\mathbf1^\top Z,\ W=K V(z)\). Positive constants bound \(W/m\) above and below at nonzero m.

**Drift in counts.** Uniformly in the census,
\[
 E Z'=K F(z)+O(m/K),\qquad E W'=K V(F(z))+O(m/K). \tag{6}
\]
Here O for a vector may be taken in any fixed norm. To see this, first count tentative reserved children by type, proposals by pair and unreserved positions by mark. Changes to settings can be drawn before routing. These totals are sums of m independent bounded random vectors, plus known vacancies. Total variances are \(O(m)\). At least a fixed fraction of K positions remain unreserved except on an event with probability exponentially small in K, since the maximum reservation rate is less than one. If \(m\le K/2\), at least half remain deterministically.

Conditional on those totals, with j proposals and d free positions, the mean contribution of the pool is the product of proposal counts and free-position proportions times
\[
 \{1-(1-1/d)^j\}/(j/d).
\]
With zero proposals there is no contribution. When \(d\ge c K\) for a fixed positive c, this acceptance differs from \(c(j/d)\) by \(O(1/K)\), using \(\log(1-1/d)=-1/d+O(d^{-2})\). The resulting count error is \(O(m/K)\). The deterministic formula on the normalized totals has uniformly bounded second derivatives there, including at zero proposal mass. Taylor expansion at the means costs another \(O(m/K)\) in counts. The exceptional probability, even multiplied by K, is absorbed by this bound. This proves the first statement.

Conditional variances of final counts given tentative totals are \(O(m)\). Expose an independent position and tie-breaking priority per proposal. Changing one affects at most two selected positions. The variance bound follows by bounded differences, and variation of the conditional mean is also \(O(m)\) by its bounded first derivatives on the good event and the same error estimate. Taylor expansion of V now gives the second statement. In particular
\[
 E(W'-W)\le-c_1 W^2/K+C W/K . \tag{7}
\]

**Fluctuations up to the square-root scale.** Fix A finite. When \(1\le m\le A H\), compare the actual children to the dilute children using the same ticket, reservation and copying draws. Only losses in collisions and proposals routed to nonblank marks can change the count vector. Call an offer exceptional if it hits an occupied location from the prior round or a position targeted earlier in this renewal. At each offer conditional on the past the chance is at most \(3m/(K-m)\) for K large. Thus the number of such offers is dominated by a binomial with at most \(2m\) trials at this probability. Each contributes at most a constant to the discrepancy in counts, regardless of which ticket wins. All its fixed positive integer moments are \(O_A(m^2/K)\) by factorial moments. In particular
\[
 E\|Z'-MZ\|\le C_A\sqrt m,\qquad E\|Z'-MZ\|^4\le C_A m^2 .
\]
These estimates use the second and fourth moments of independent bounded centered dilute contributions. The dilute weighted increment has variance between positive multiples of m. The squared \(L^2\) discrepancy of \(W'-W\) from that increment is \(O_A(m^2/K+m^4/K^2)=o(m)\), since the exponential weighting adds \(O(m^2/K)\) to either count projection. Consequently
\[
 E[(W'-W)^2]\ge c_A m.
 \tag{8}
\]
For \(X=\ell^\top Z/H\) the corresponding scaled second moment satisfies
\[
 H E[(X'-X)^2]=\sum_i (Z_i/H)\operatorname{Var}(\ell^\top C_i)+o(1)
\]
uniformly on this range, and \(H E|X'-X|^3=O_A(H^{-1/2})\). These bounds concern increments, including their conditional means.

## Entering and leaving the scale

Take the increasing concave function
\[
 f_H(w)=
 \begin{cases}
 \sqrt w,&0\le w\le H,\\
 \sqrt H+\tfrac12 H^{3/2}(H^{-1}-w^{-1}),&w>H .
 \end{cases}
\]
The slopes agree at H and \(f_H\le 3\sqrt H/2\). For \(w\ge H\) its tangent bound and (7) show that the conditional expected increment is at most \(-c/\sqrt H\) for K sufficiently large. If \(0<w\le H\), then \(W'\le Cw\) because a controller can leave at most two children and the weights are comparable to mass. On the interval between w and \(W'\), the negative second derivative of \(f_H\) is bounded below by a positive multiple of \(w^{-3/2}\) on either side of the join. The Taylor bound extends to zero by continuity. By (7) and (8),
\[
 E[f_H(W')-f_H(w)]\le C\sqrt w/K-c/\sqrt w\le -c'/\sqrt H.
\]
Summing up to absorption or a bounded time, then passing to the limit, gives
\[
 E\tau\le C H\min(1,\sqrt{W_0/H}). \tag{9}
\]
By the Markov property this gives a geometric tail in blocks of \(\lceil 2 C H\rceil\) rounds uniformly over starting states. Thus all scaled moments are uniformly bounded. For \(W_0/H\to0\) they tend to zero by (9) and uniform integrability.

For large starts, let \(T_R\) be the first time \(W\le RH\), with \(R\ge1\). Uniformly in the start,
\[
 E T_R\le C H/R. \tag{10}
\]
Use the concave increasing function \(2-RH/w\) for \(w\ge RH\), with its tangent \(w/(RH)\) below. It is between zero and two. Its tangent and (7) give a negative drift of at least \(c R/H\) before \(T_R\). Moreover, from above the threshold the probability of entering with \(W<c_0 RH\) tends to zero for some fixed \(c_0>0\). Each parent reserves independently with probability bounded below, so at least a positive fraction of the parents survive through their reservations except with probability \(e^{-c m}\). Sum this one-step bound over the expected time in (10). In particular \(X_{T_R}\) is in \([c_0 R e^{-.23},R]\) with high probability when starting above. The constants need not be useful as numerical approximations to a short finite path.

## Why the composition disappears at fixed positive error

On a compact interval \(\epsilon<X<R\), introduce the remainder
\(D_j=Z_j/H-\pi X_j\). Let S be first exit from this interval. Equations (6)–(8) and Taylor expansion for a bounded three-times differentiable test function with bounded derivatives imply
\[
 H E[f(X')-f(X)\mid Z]
 =-B X^2 f'(X)+\tfrac12\sigma^2 X f''(X)
     +O_{\epsilon,R,f}(\|D\|)+o(1). \tag{11}
\]
Indeed \(H E[X'-X]=\ell^\top Q(Z/H)+O_R(H^{-1})\) by (6) and criticality, and both the quadratic and variance expressions are Lipschitz on a bounded set. The one-step composition need not already be close to its limit.

Let \(M_0=M-\pi\ell^\top\). Its powers are summable in norm. The exact recursion is
\[
 D_{j+1}=M_0 D_j+(I-\pi\ell^\top)(Z_{j+1}-MZ_j)/H.
\]
Iterate up to S, sum the norms, and take expectations. Each noise term before S has conditional expected norm bounded by \(C_R/\sqrt H\) by the fluctuation estimate. Dropping later survival indicators after taking absolute values gives
\[
 E\sum_{j<S}\|D_j\|\le C_R(\|D_0\|+E S/\sqrt H)=o(H)
\]
when starting in the compact interval. In the last step use \(S\le\tau\). Thus (11) can be integrated along the stopped trajectory with a total error \(o(1)\) after dividing by H. The constant from summing the powers depends on the error rate. A second almost-conserved sign near zero copying error can make convergence very slow.

## The stopped moment equations

The functions (3) are bounded, increasing and continuous at zero and infinity, by induction and the finite integral for \(u_1(\infty)\). They are smooth on the positive half line and satisfy
\[
 -B x^2 u'_p(x)+\tfrac12\sigma^2 x u''_p(x)=-p u_{p-1}(x).
\]
On a compact interval away from zero use a smooth bounded extension equal to \(u_p\) on \([\epsilon/2,2R]\). At exit, replacing the extension by \(u_p\) changes its expectation by \(o(1)\). A jump from inside \((\epsilon,R)\) to outside this larger interval has probability \(O_{\epsilon,R}(H^{-2})\) per step by the fourth moment bound. Sum until S using (9). Summing (11) now yields
\[
 u_p(X_0)=E u_p(X_S)+
 \frac pH E\sum_{j<S}u_{p-1}(X_j)+o(1). \tag{12}
\]

Write \(F_p(Z)=E_Z[(\tau/H)^p]\) and \(F_0=1\). Suppose (2) is known uniformly for all orders below p. The exact first-step recursion for \(F_p\) before absorption gives
\[
 F_p(Z)-E[F_p(Z')\mid Z]
 =\sum_{k=0}^{p-1}\binom pk H^{k-p}E[F_k(Z')\mid Z]
 =\frac pH u_{p-1}(X)+o(1/H)
\]
on the interval. Here the induction hypothesis, uniform moment bounds, uniform continuity of \(u_{p-1}\) and vanishing increments suffice. Sum to S to get (12) with the left and the exit value replaced by \(F_p\).

For starts with \(X_0\le A<R\), exit through the upper boundary has probability at most \(e^{.23} A/R\), because W is a nonnegative supermartingale until S for fixed \(\epsilon>0\) and sufficiently large K by (7). The lower exit has both terminal moments small uniformly as \(\epsilon\downarrow0\) by (9) and continuity at zero. The same is true for starts already below \(\epsilon\). Comparing the equations, sending K to infinity and then R to infinity and \(\epsilon\) to zero proves (2) uniformly for starts \(X_0\le A\).

For the remaining starts \(X_0>A\), stop at \(T_A\). The time spent before entry divided by H has expectation \(O(1/A)\) by (10) and a uniform geometric tail by (9). Its contribution to the p-th moment tends uniformly to zero as A grows, by Hölder's inequality. At entry we already know the convergence uniformly for \(X\le A\) at each fixed A. With probability tending to one, \(X\ge c_0 A e^{-.23}\), so both limiting function values approach \(u_p(\infty)\) as A grows. This closes the induction. Tightness and uniform integrability follow from the geometric tail. Every subsequential limit has an exponential moment in a common neighborhood of zero and hence is determined by its moments. This proves the assertion in law.

The proof is specific to independent offers with the stated finite ticket law. A different finite mechanism can have the identical deterministic acceptance curve and a different variance or a different time boundary. In particular no interchange of the limits K large and error small is used.
