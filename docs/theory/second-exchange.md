# A shared second correction for two different launches

[First-order result and notation](exchange.md) · [Joint limit](joint-limit.md)

The first calculation separates the contribution of a preferred initial sign from that of sampling. The latter persists even from a perfectly balanced entrance. Here we ask how fast the coefficient itself approaches its limit. Numerically this is difficult because multiplying a noisy excess by another factor of exchange amplifies both Monte Carlo and splitting errors. An alternative occupation formula follows from the proof.

Continue to use \(Y=P+N,\ D=P-N,\ x=D/Y,\ a=c-b>0,\ v=\sigma_0^2\) and \(\eta>0\). In this note, \(u_c\) is the balanced **mean** potential, \(f=u'_c\), and \(w\) is the scalar potential with source \(Y f(Y)\), as in the [first calculation](exchange.md). Let
\[
 M=u_c(\infty),\qquad A=\frac bc\log 2,\qquad
 L=\begin{cases}\Delta&\text{common entrance},\\0&\text{fair entrance}.\end{cases}
\]
We give a proposed expansion, conditional on the model and the entrance result, as \(\eta\to\infty\):
\[
 \boxed{ E T=M+\frac{A+L}{\eta}+\frac{B}{\eta^2}+o(\eta^{-2}),\qquad
 B=\frac{b}{2}\sqrt{\frac{\pi v}{c}}\left(\frac bc-\frac{3\pi}{8}\right). }
 \tag{1}
\]
For the two-copy mechanism \(B\simeq-.051486\), the same for both entrances. The second-order effect is not guaranteed to have this sign for a different dynamic law. As throughout, the order of limits is first the original joint scaling at fixed exchange, then rapid exchange in that limit.

## A regular initial law

Write
\[
 F=D^2 f(Y),\qquad
 G=D^2\phi(Y)+b D^4 f'(Y),\qquad
 \phi(y)=v b w'(y)+2 b y f(y)+\tfrac32 v f'(y).
\]
For finite starts \((y,d)\) in the total and difference coordinates, combine (3) and (5) of [the first calculation](exchange.md). With \(I=E\int_0^T F\,dt\),
\[
 2\eta I=E F(y,d)+v E w(y)+E\int_0^T G\,dt .
 \tag{2}
\]
We allow random initial values independent of future driving Brownian increments, and write E to include these values. Unbounded initial laws or an entrance at infinity need integrability of G before dropping stops. This is checked below in the required cases.

First consider the fair entrance, or a sequence of finite initial laws as \(\eta\to\infty\) satisfying
\[
 y\to\infty\ \text{in probability},\quad
 \eta E\big[F(y,d)+w(\infty)-w(y)\big]\to0,\qquad
 E[d^2/y^p]\to0\quad(p=1/4,3/2).
 \tag{3}
\]
We will prove
\[
 \lim_{\eta\to\infty} \eta E\int_0^T G\,dt
  =\frac v2\int_0^\infty y\phi(y)\,\nu_c(y)\,dy,\qquad
 \nu_k(y)=\frac{2}{v y}e^{-k y^2/v}\int_0^y e^{k z^2/v}\,dz .
 \tag{4}
\]
Thus \(b I\) is \(A/\eta\) plus the claimed \(B/\eta^2\) after evaluation. The fair entrance has vanishing initial F and diverging y in probability. For its moment bounds at the entrance we use initial truncation, as described below, rather than assume moment convergence there.

### Tight integrals near both boundaries

For any nonnegative continuous source h with \(\int h\,\nu_a\) finite, the scalar potential of loss a with that source solves
\[
 -a y^2 u'(y)+v y u''(y)/2=-h(y),\qquad
 u(0)=0,\quad
 u'(y)=\frac2v e^{a y^2/v}\int_y^\infty h(z)e^{-a z^2/v}\,\frac{dz}{z}.
\]
It is increasing and bounded by \(u(\infty)=\int h\,\nu_a\) by integration in the other order. Since the actual total has drift at most \(-aY^2\), Itô's formula with truncation gives \(E\int_0^T h(Y)\,dt\le\int h\,\nu_a\), also from the entrances. In particular the integrals of \(Y^{1-p}\) are uniformly bounded for \(0<p<2\), since \(\nu_a\) is bounded near zero and \(O(y^{-2})\) at infinity.

For \(J_p=D^2/Y^p\), a direct generator calculation gives
\[
 \mathcal L J_p=-2\eta J_p+
 [p(c-bx^2)-2a]Y J_p+\tfrac12 p(p-3)v J_p/Y+v Y^{1-p}.
 \tag{5}
\]
At \(p=1/4\), \(p c-2a<0\) for the constants here. Thus \(\eta E\int J_{1/4}\,dt\le C\). At \(p=3/2\) the positive part of the second term is bounded by \(C J_{3/2}\) on \(Y\le1\), and by \(C J_{1/4}\) on \(Y>1\). Absorbing the former at large exchange and using the previous estimate gives
\[
 \eta E\int_0^T (J_{1/4}+J_{3/2})\,dt\le C .
 \tag{6}
\]
These estimates follow by stopping on compact positive intervals and dropping nonnegative terminal terms. For the fair entrance, start at a positive time s only on the event \(Y_s>0,\ J_{1/4}(s)+J_{3/2}(s)\le1\). Its probability tends to one by the fair entrance estimates, for each fixed exchange. The stopped bounds are uniform on that event. Pass along a sequence where the indicators tend almost surely to one, using Fatou to recover the unconditional integral.

Since \(y f(y)\) is bounded, \(w'\le C f\). We have \(|\phi(y)|+y^2|f'(y)|\le C/y\) by the slope estimates in the first calculation. Thus \(|G|\le C D^2/Y\). The integrals in (4) outside \(\epsilon<Y<R\) are bounded in absolute value by \(C(\epsilon^{1/2}+R^{-3/4})\) uniformly for large exchange, from (6). This supplies integrability in (2). Indeed the other terms in (5) of the first calculation are integrable as well, and F is bounded with F at the fair entrance tending to zero in probability. For a finite random start use the same argument conditional on the start followed by integration, or directly localize.

### On the interior

For any smooth test \(\chi\) compactly supported in the open positive half-line, apply the generator to \(D^2\chi(Y)\). The initial expectation tends to zero. Besides \(-2\eta D^2\chi+vY\chi\), all drift terms are bounded by a constant depending on \(\chi\) times \(D^2\) on a compact subset of the interior. Their integrated expectations tend to zero by (6). Thus
\[
 2\eta E\int_0^T D^2\chi(Y)\,dt
 =v E\int_0^T Y\chi(Y)\,dt+o(1).
\]
Repeating with \(D^4\chi(Y)\) shows that \(\eta E\int D^4\chi(Y)\,dt\to0\). In this case the additive quadratic variation term is \(6vY D^2\chi\), already of vanishing integrated expectation. For the remaining source \(h(y)=y\chi(y)\), use its scalar potential with coefficient c. The difference between the actual expectation of its time integral and the initial potential is at most \(C E\int D^2 f(Y)\,dt\), since \(|u'|\le C f\) for bounded h. This tends to zero by (6), using \(f(y)\le C(y^{-1/4}+y^{-3/2})\). The initial potential converges to its value at infinity. Smooth interior cutoffs of \(\phi\) and \(f'\), followed by removal of the cutoffs using the preceding tail estimates, prove (4).

### Evaluating the integral

Set \(z=y\sqrt{c/v}\) and use the functions
\[
 U(q)=q e^q E_1(q),\quad
 A_1(z)=\sqrt\pi z e^{z^2}\operatorname{erfc}(z),\quad
 D_1(z)=e^{-z^2}\int_0^z e^{s^2}\,ds .
\]
Here \(D_1\) denotes Dawson's integral. Since
\(\int_z^\infty E_1(s^2)\,ds=\sqrt\pi\operatorname{erfc}(z)-z E_1(z^2)\),
the formula for \(w'\) yields \(v b y w'=2(b/c)[A_1(z)-U(z^2)]\). Using \(v y f'=2[U(z^2)-1]\) gives
\[
 y\phi(y)=2(b/c) A_1(z)+3[U(z^2)-1].
 \tag{7}
\]
Two integrals suffice. First,
\[
 \int_0^\infty\frac{D_1(z)}z A_1(z)\,dz
 =2\int_0^\infty e^{-u^2}\int_0^u (u-s)e^{s^2}\,ds\,du
 =\frac{\sqrt\pi}{2}\int_0^1\frac{1-r}{(1-r^2)^{3/2}}\,dr
 =\frac{\sqrt\pi}{2}.
\]
Second, \(1-U(z^2)=\int_0^\infty e^{-t z^2}(1+t)^{-2}\,dt\) by integration by parts, and \(D_1(z)/z=\int_0^1 e^{-(1-r^2)z^2}\,dr\). Thus
\[
 \int_0^\infty\frac{D_1(z)}z (1-U(z^2))\,dz
 =\frac{\sqrt\pi}{2}\int_0^\infty
 \frac{\arcsin((1+t)^{-1/2})}{(1+t)^2}\,dt
 =\frac{\pi^{3/2}}8 .
\]
All interchanges here are for nonnegative terms. Substitute both into (4), using \(\nu_c(y)=(2/v)D_1(z)/z\). Multiplying its right side by \(b/2\) gives B in (1). Also \(bv w(\infty)/2=A\) by [the first calculation](exchange.md). This proves (1) for the fair entrance, and the expansion of \(b I\) with \(L=0\) for starts satisfying (3).

## Taking out the inherited signal

The common entrance is singular for (6), since \(D/Y\to1\) instead of zero. Work first in the scaled time \(s=\eta t\) with \(U_\eta=(P,N)/\eta\) and deterministic entrance m of the previous calculation. Thus the exchange rate is one and the noise amplitude is \(\sqrt v/\eta\) in the scaled equation. Write \(Z=U_\eta-m\), and \(S=4\log\eta\). In this paragraph only, let \(\mathcal P(S)\) denote an unspecified polynomial bound, independent of large \(\eta\).

We need a **weak** small-noise estimate because the absolute first-order noise is as large as the next contribution of interest. For each \(0<s\le S\), let \(E_s\) be the event of remaining within a small fixed tube \(\|Z(u)\|_r\le\delta/u\) up to s, where \(\|Z\|_r^2=Z_1^2+r Z_2^2\) is the common-entrance norm in the first calculation. Choose \(\delta\) so small that throughout the tube the scaled total is comparable to \(1/s\). This is possible for all s by the deterministic inverse-size equation. Then
\[
 \sup_{0<s\le S}
 \left[\Pr(E_s^c)+E(\|Z(s)\|^2\,;\ E_s)
            +\big\|E[Z(s)\,;\ E_s]\big\|\right]
 \le \mathcal P(S)/\eta^2 .
 \tag{8}
\]
We justify the bound explicitly. For \(0<s\le S_0\) small, the product estimate for \(s^k\|Z\|_r^2\) from the first calculation gives
\(\Pr(E_s^c)\le C s^2/\eta^2\)
and \(E[\|Z(s)\|^2\,;\ E_s]\le C/\eta^2\). One may impose the tube from \(\ell>0\) first, restricting to \(\|Z(\ell)\|_r\le M_0\), sending \(\ell\downarrow0\) then \(M_0\uparrow\infty\) by entrance tightness. The failure bound passes to the increasing union of failures on compact subintervals. In particular a first failure time is positive almost surely.

Use first contact with the tube boundary for stopping (equivalently take the tube open). Let \(\rho\) be that time and \(\Phi(s,u)\) the fundamental matrix from u to s of the linearized deterministic drift along m. The weighted negative-definiteness estimate gives \(\|\Phi(s,u)\|\le C (u/s)^{k_1}\) at these early times, \(k_1>0\). Before first contact, the deviation has linear drift plus the quadratic remainder \(Q(Z)\) with \(\|Q(Z)\|\le C\|Z\|^2\). Variation of constants for the deviation killed on first contact gives
\[
 E[Z(s)\,;\ E_s]
 =\int_0^s\Phi(s,u)\,E[Q(Z(u))\,;\ E_u]\,du
   -E[\Phi(s,\rho)Z(\rho)\,;\ \rho\le s] .
 \tag{9}
\]
The noise has zero expectation with this deterministic propagator up to stopping. To justify the lower endpoint, first integrate from \(\ell>0\) on the event of survival through \(\ell\). The initial expectation times \(\Phi(s,\ell)\) vanishes by the second-moment bound and the power of \(\ell/s\). The contact term has norm bounded by \(C E[1/\rho\,;\ \rho\le s]\le C s/\eta^2\), by the failure bound and integration by parts. Hence the first moment in (9) is \(O(s/\eta^2)\).

After \(S_0\), use the ordinary Euclidean norm in the estimate within the same tube. The exchange matrix is negative semidefinite, and derivatives of the remaining drift there are \(O(1/s)\). The drift of \(\|Z\|^2\) is at most \(C\|Z\|^2/s+C/(\eta^2 s)\). Apply the product rule to \(s^{-k_2}\|Z\|^2\) stopped at first contact, with \(k_2>C\). At contact by S and after \(S_0\) the product is at least \(c_1 S^{-k_2-2}\) for some \(c_1>0\). Thus the contact probability and the surviving second moment have the polynomial bounds of (8). The linear propagator for \(s\ge u\ge S_0\) grows at most by \((s/u)^C\). The same killed identity starting at \(S_0\) now gives the polynomial bound for the first moment as well. No time-uniform bound on the scaled absolute error of order \(\eta^{-2}\) is presumed.

The square of the imbalance ratio, as a function of the scaled components on the tube at time s, has first and second derivatives bounded by \(Cs\) and \(Cs^2\). Using (8) and Taylor expansion around m gives a discrepancy in its expectation bounded by \(\mathcal P(S)/\eta^2\), including the discarded probability by boundedness. Also \(F=x^2 U(cY^2/v)/c\), where \(0\le1-U(q)\le1/q\). On the tube \(Y\ge c_2\eta/s\). Hence, with \(x_{\rm det}\) the imbalance ratio along m,
\[
 b\eta E\int_0^{S/\eta} F\,dt
 =\frac bc\int_0^S x_{\rm det}^2\,ds+O(\mathcal P(S)/\eta^2)
 =\Delta+o(1/\eta).
 \tag{10}
\]
Here \(x_{\rm det}(s)=O(e^{-s/2})\) eventually from its deterministic equation, sufficient at \(S=4\log\eta\). F is set to zero after absorption.

At \(S/\eta\) condition on \(E_S\). The total y is between fixed multiples of \(\eta/S\), and the expected square of the difference d is at most \(\mathcal P(S)\) by the second moment in (8) and the exponential decay of the deterministic difference. Since \(F\le d^2/(c y^2)\) and \(w(\infty)-w(y)=O(1/y^2)\), all conditions of (3) hold for these conditional laws. The tail bound for w follows directly from its derivative formula, \(f(y)\le C/y^2\) and the Gaussian tail inequality. Off \(E_S\) the remaining expected integral of F, times \(\eta\), contributes at most \(O(\mathcal P(S)/\eta^2)\) by the uniform estimate (6) of [the first calculation](exchange.md) and the Markov property. Apply the regular-start expansion to the remainder and combine with (10) and \(E T=M+b I\) for the original entrance. This proves (1) for the common launch.

## A more sensitive measurement

At either entrance, equation (2) and the identity for the deterministic trajectory give
\[
 \eta^2\left[E T-M-(A+L)/\eta\right]
 =\frac{b\eta}{2}\left(E\int_0^T G\,dt-\int_0^\infty G_0(t)\,dt\right),
 \tag{11}
\]
where
\[
 G_0(t)=2(b/c)Y_d(t)x_d(t)^2(1-x_d(t)^2).
\]
Here \(Y_d(t),x_d(t)\) solve the same deterministic equations with exchange \(\eta\) and the chosen entrance, without demographic noise. In particular \(G_0=0\) from the fair entrance. To check the subtraction integrate the deterministic equation
\((x_d^2)'=-2\eta x_d^2+2bY_d x_d^2(1-x_d^2)\)
to get \(\int G_0=2 L/b-x_d(0+)^2/c\). This cancels both the delay and the initial F. For stable evaluation put \(q=cY^2/v\). By (7),
\[
 G=Y x^2\left\{2(b/c)[A_1(\sqrt q)-x^2 q(1-U(q))]
                  -3(1-U(q))\right\}.
\]

To extend (2) to the common entrance at fixed positive exchange, note \(|G|\le C(1+N)\). Indeed at large q both \(A_1(\sqrt q)\) and \(q(1-U(q))\) are \(1+O(1/q)\), by the Gaussian tail integral and the integral representation of U. Also \(Y(1-x^2)=4PN/Y\le4N\). On bounded Y the formula is bounded. At each \(t>0\), \(E Y(t)^2\le C(1+t^{-2})\), by restarting at \(t/2\) and using \(\mathcal L Y^2\le -2aY^3+vY\). For a finite start this follows by Jensen from the scalar differential inequality \(m_2'\le -a m_2^{3/2}+C\) for the second moment, with finite-time moments justified by localization of polynomial moments (\(\mathcal L Y^j\le C_j(1+Y^j)\)). The bound after positive elapsed time is independent of the initial size.

Near zero, on the tube at \(s=\eta t\), the second-moment part of (8) and \(m_2^{\rm det}(s)=O(1)\) for the **second component** of m give \(E[N(t)\,;\ E_s]=O_\eta(1)\). Off the tube use Cauchy–Schwarz with the second-moment bound for Y and failure probability \(O(s^2/\eta^2)\), giving the same order. Thus the absolute expectation of G is bounded at early times. After any fixed positive time its integrated expectation is finite on \(Y\le1\) by boundedness and finite mean duration. On \(Y>1\), use \(|G|\le C J_{1/4}\) and (5) with the finite initial moment at the restart. Passing the lower endpoint of (2) to zero is now justified, with \(F(0+)=1/c\) in probability. For the fair entrance the large-Y argument using \(J_{1/4}\) works already from the entrance, and small Y is bounded. This proves (11).

The identity eliminates the need to subtract two independently noisy means of order one before multiplying by \(\eta^2\). In the common case one still subtracts a deterministic integral. A numerical check should use the same deterministic split grid for the reference to assess possible cancellation of its quadrature and drift errors. The identity is exact in continuous time. The split chain itself is not claimed to obey it.
