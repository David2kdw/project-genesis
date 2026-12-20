# Two different contributions to lifetime at rapid sign exchange

[Process and entrances](joint-limit.md) · [Deterministic transient](slow.md) · [Timing potential](offer-time.md) · [Question](../../research/design/F-exchange.md)

These are results for the stochastic differential equation (SDE) **after taking the joint limit**. They provide neither a bound on the finite census error nor uniform convergence for fixed positive copying error. We give the derivation for independent review.

Let \(Y=P+N,\ D=P-N\) and abbreviate
\[
 c=C_0/2,\quad b=C_0\alpha,\quad a=c-b>0,\quad v=\sigma_0^2.
\]
Here b is the benefit coefficient, not the across-sign competition coefficient \(b_*=c+b\). In the SDE the local drifts of Y and D are
\[
 -cY^2+b D^2,\qquad -(\eta+aY)D .
\]
Their quadratic variation rates both equal \(vY\) and their covariation rate is \(vD\). Use T for the absorption time. Write \(u_k(y)\) for the one-type mean from scaled size y with loss coefficient k and variance coefficient v, namely (3) of [the fixed-error note](offer-time.md) at order one.

**Claim.** For any positive exchange \(\eta\) and positive starting total y, including the two entrances at \(y=\infty\),
\[
 u_c(y)< E T < u_a(y).
\]
Moreover, as \(\eta\to\infty\), for entrance at infinity,
\[
 E T=\frac{\pi^{3/2}}{2\sqrt{c v}}
 +\frac1\eta\left[\frac bc\log 2+
 \begin{cases}
 \Delta,&\text{common},\\
 0,&\text{fair}
 \end{cases}\right]+o(1/\eta).
 \tag{1}
\]
The delay \(\Delta\) is defined by [the deterministic reduced trajectory](slow.md). In these units the leading mean is about **14.70264**, and the correction coefficients are **1.88140** (common) and **.54725** (fair). The difference is the delay **1.33415**. In particular, the fair mean has its own positive correction even when the limiting deterministic census would stay perfectly balanced.

## An occupation identity

On \(y>0\) write \(f(y)=u'_c(y)\). Direct substitution gives
\[
 f(y)=\frac{1}{v} e^{c y^2/v} E_1(c y^2/v)
      =\frac1v\int_0^\infty\frac{e^{-s}}{s+c y^2/v}\,ds,\qquad
 E_1(q)=\int_q^\infty e^{-r} dr/r .
\]
Hence \(0<y^2 f(y)<1/c\), \(y^2 f(y)\to1/c\) at infinity, \(0<-yf'(y)\le 2f(y)\), and near zero \(f=O(1+|\log y|),\ |f'|=O(1/y)\). Put \(F(Y,D)=D^2 f(Y)\), zero at the origin.

The Itô formula for \(u_c(Y)\), followed by the same calculation with \(u_a\), yields
\[
 \begin{aligned}
 E T &= u_c(y)+b E\int_0^T F(Y,D)\,dt ,\\
 E T &= u_a(y)-b E\int_0^T (Y^2-D^2)u'_a(Y)\,dt .
 \end{aligned}\tag{2}
\]
Stop first on a compact positive interval and at bounded time. The second identity gives the bound \(E T\le u_a(\infty)\) by nonnegativity as the stops increase. Nonexplosion, bounded potentials and monotone convergence on the nonnegative integrals give equality. For entrance starts begin at any positive time and send it down to zero, using boundedness and divergence of the initial size in probability. The first integral is strictly positive since D cannot vanish throughout a positive-time interval with \(Y>0\) by its quadratic variation. The second is strictly positive since at \(\eta>0\) a zero component cannot stay zero on a time interval with the other positive. These facts prove the strict bounds. They already give a variance-reducing way of measuring small departures from the balanced limit.

## The part regenerated after the initial transient

Define \(w(0)=0\) and
\[
 w'(y)=\frac{2}{v}e^{cy^2/v}\int_y^\infty e^{-cz^2/v} f(z)\,dz.
\]
This solves the scalar equation \(-c y^2 w'+v y w''/2=-y f(y)\). Since \(y f(y)\) is bounded, \(w'\le C f\) by the positive integral kernel, so w is bounded and nonnegative. Applying the same argument as for (2),
\[
 E\int_0^T Y f(Y)\,dt=w(y)+b E\int_0^T D^2 w'(Y)\,dt.
 \tag{3}
\]
Let \(I_\eta(p,n)=E_{p,n}\int_0^T F\,dt\), where \(p,n\) now denote initial values of P,N. For each small fixed \(\delta>0\), as \(\eta\to\infty\), uniformly on \(y=p+n\le\delta\eta\), we claim
\[
 2\eta I_\eta(p,n)= F(y,p-n)+v w(y)+O(\delta)+o_\delta(1).
 \tag{4}
\]
The first O constant is independent of small \(\delta\), and the last term goes to zero at fixed \(\delta\).

To prove it, use the generator \(\mathcal L\) of the two-type process. The scalar derivative satisfies \(-cy^2 f'+v y f''/2=2c y f-v f'/2\) by differentiation of the potential equation. The product rule gives
\[
 \mathcal L F=v Y f(Y)-2\eta F+R,\qquad
 R=2 b Y F+b D^4 f'(Y)+\tfrac32 v D^2 f'(Y).
 \tag{5}
\]
The first two terms of R have absolute sum at most \(4 b Y F\), using \(D^2\le Y^2\). The last term is bounded, and is \(O(Y)\) uniformly near zero.

In (5) stop at extinction or on reaching \(2\delta\eta\). The chance of the upper event from \(y\le\delta\eta\) is exponentially small in \(\delta^2\eta^2\) for large \(\delta\eta\). Indeed the scale function \(S(y)=\int_0^y e^{a z^2/v}dz\) has nonpositive drift. Use \(S(\delta\eta)/S(2\delta\eta)\) as an upper bound. All integrals of bounded functions over the rest of the trajectory can be dropped at cost at most a constant times this probability by \(E T\le u_a(\infty)\). This remains negligible when multiplied by \(\eta\).

Integrate (5) up to the stop, localizing above zero and passing to the limit as for (2). The terminal F has negligible expectation. The bounded terms give
\[
 2\eta I_\eta\le C+8 b\delta\eta I_\eta+o_\delta(1).
\]
Choose \(\delta\) sufficiently small. Hence \(\limsup_{\eta\to\infty}\sup_{y\le\delta\eta}\eta I_\eta\le C\), uniformly in such \(\delta\). The first two terms of R in the stopped integral now cost \(O(\delta)+o_\delta(1)\). The last tends to zero in expectation. For \(Y<\epsilon\) its absolute integral costs \(O(\epsilon)\) by the mean time bound. For \(Y\ge\epsilon\) it costs \(C_\epsilon I_\eta\) by \(|f'|\le 2f/Y\). Using (3), the leading integral of \(vY f\) differs from \(v w(y)\) by at most \(C I_\eta\). This proves (4).

We will also need
\[
 \limsup_{\eta\to\infty}\ \sup_{p,n\ge0}\eta I_\eta(p,n)<\infty .
 \tag{6}
\]
For larger starts, the mean time to reach \(\delta\eta\) is at most \(1/(a\delta\eta)\), since \(1/Y\) has drift at least a before that level. Use localization and \(1/Y\le1/(\delta\eta)\). Take one fixed small \(\delta\), use \(F\le 1/c\) before entry, then (4).

### Evaluation of the constant

Applying Tonelli to the expression for \(w(\infty)\), scaling both variables by \(\sqrt{c/v}\), then writing the smaller variable as r times the larger x gives
\[
 \begin{aligned}
 \tfrac12 b v w(\infty)
 &=\frac bc\int_0^\infty\int_0^x e^{z^2}E_1(x^2)\,dz\,dx\\
 &=\frac b{2c}\int_0^1\int_1^\infty\frac{du\,dr}{u(u-r^2)}
 =\frac b{2c}\int_0^1\frac{-\log(1-r^2)}{r^2}\,dr
 =\frac bc\log2 .
 \end{aligned}
\]
The inner integral over x used \(E_1(x^2)=\int_1^\infty e^{-ux^2}\,du/u\). In the last step integrate the positive series to obtain \(\sum_{k\ge1}1/[k(2k-1)]=2\log2\). This contribution is generated even at zero initial D.

## The shrinking time window at a dense entrance

In time s equal to \(\eta t\), scale both components down by \(\eta\):
\[
 U_\eta(s)=\big(P(s/\eta),N(s/\eta)\big)/\eta .
\]
Their drift is the same as (1) of [the joint limit](joint-limit.md) with exchange one, and their noise coefficients are \(\sqrt v\,\sqrt{U_{\eta,i}}/\eta\). Their deterministic counterpart \(U_0^{\rm det}(s)\), abbreviated m below, is the zero-noise entrance from [the deterministic reduction](slow.md), with components \((Y_{\rm det}\pm D_{\rm det})/2\). In particular \(m\sim(1/a,0)/s\) in the sense of a scaled vector at the common entrance, and \(s m\to(1/(2c),1/(2c))\) at the fair entrance. For each fixed \(\eta\), \(U_\eta-m=O_p(1)\) as \(s\downarrow0\), by the entrance descriptions. We show convergence to m in probability on compact positive intervals as \(\eta\to\infty\).

Set \(V=(U_{\eta,1}-m_1)^2+r(U_{\eta,2}-m_2)^2\). For the fair case use \(r=1\) and for the common case take \(r>(c+b)/(8a)\). The difference of the two drifts is the Jacobian at the midpoint acting on the difference, since the drift is quadratic. The Jacobian of its quadratic part at \((p,n)\) is
\[
 \begin{pmatrix}
 -2ap-(c+b)n&-(c+b)p\\
 -(c+b)n&-2an-(c+b)p
 \end{pmatrix}.
\]
At \(p=n>0\) it is negative definite. At \(p>0,n=0\) its symmetric part after left multiplication by \(\operatorname{diag}(1,r)\) is negative definite by the stated determinant condition. By continuity, for sufficiently small constants \(S_0,\epsilon>0\), while \(s\le S_0\) and \(V\le\epsilon/s^2\), the drift of V is at most
\[
 -k V/s+C/(\eta^2 s),\qquad 0<k<2.
\]
The linear exchange term has bounded derivative and can be absorbed by reducing \(S_0\). The trace term uses \(U_{\eta,i}=O(1/s)\) in the indicated region.

Start at \(\ell>0\) on \(V(\ell)\le M\), stop at failure of this region, and apply the product rule to \(s^k V\). At the first exit before \(S_0\) this product is at least \(\epsilon S_0^{k-2}\). Its expected stopped value on the initial event is at most \(\ell^k M+C S_0^k/\eta^2\). At fixed \(\eta\) send \(\ell\) to zero, then M to infinity by tightness at entrance. Thus the upper bound on the exit probability is \(C S_0^2/(\epsilon\eta^2)\), and on paths staying in the region the expectation of \(V(S_0)\) with that indicator is \(O(\eta^{-2})\). The same applies at any smaller fixed time. From each such time, localization in a bounded neighborhood of m, the martingale maximal inequality and ordinary Lipschitz stability give the asserted convergence on the rest of a compact interval. This argument controls the initially singular coefficients before applying small-noise convergence at finite sizes.

It follows from \(F\le1/c\) and dominated convergence that for fixed \(S>0\),
\[
 \lim_{\eta\to\infty}\eta E\int_0^{S/\eta} F\,dt
 =\frac1c\int_0^S x_{\rm det}(s)^2\,ds,\qquad
 x_{\rm det}=D_{\rm det}/Y_{\rm det}.
\]
Take \(S\) large, and use (4) for the conditional remainder after \(S/\eta\), with \(\delta=2Y_{\rm det}(S)\). The chance that the starting total for this remainder exceeds \(\delta\eta\) tends to zero by the small-noise limit. Its scaled contribution is negligible by (6). At this starting time \(w(Y)\to w(\infty)\) and \(F\to x_{\rm det}(S)^2/c\) in probability. Both are bounded. Therefore the remaining scaled integral differs in the limit from
\(v w(\infty)/2+x_{\rm det}(S)^2/(2c)\)
by at most \(C Y_{\rm det}(S)\). Send S to infinity. The total tends to zero and \(x_{\rm det}(S)\to0\), with the fair value identically zero. Multiplying the two contributions by b in (2) gives (1), since the deterministic delay is \((b/c)\int_0^\infty x_{\rm det}^2\,ds\).

## Why this is a limited result

The expansion first takes the original finite process to a two-type continuous limit for fixed positive \(\mu K^{1/4}\), then takes the resulting exchange coefficient large. It says nothing quantitative about interchanging those limits, or about the rate of the remainder in (1). Extrapolating (1) toward zero exchange eventually violates even the upper bound from (2). The single-type prediction can also fail inside the range where the two-type prediction works. These are different approximation errors.
