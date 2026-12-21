# H4j · Time dependence breaks a cancellation in the mean passage time

[Question](../../research/design/H-scheduled.md) · [Autonomous calculation and coefficient notation](saddle-mean.md) · [Underlying count chain](saddle.md) · [Why this schedule](growing-parts.md)

## 1. Result

Use the single-interpretation finite chain with deterministic, date-dependent effective reinforcement
\[
 B_{K,t}=B_*+\frac{L}{D\alpha}\epsilon^2\lambda(t\epsilon/D)
                      +O(\epsilon^3),\qquad
 \lambda(s)=\lambda_\infty+b e^{-r s},\quad b\ge0,\quad r>0,           \tag{1}
\]
uniformly at all update dates. Here \(\epsilon=K^{-1/3}\). Assume the same interior conditions on \(B_*\) as in the autonomous result. Such a deterministic sequence can be implemented by varying the external source probability at fixed full visibility. The H4i scheduled comparison uses \(\lambda=-C m_\gamma\) from (1) of [H4g](growing-parts.md) at finite positive \(\gamma\). That application sets \(b=-\lambda_\infty>0\). This note does **not** supply a bounded-error expansion for the full many-part chain giving rise to the comparison.

For \(dX=(\lambda(s)-X^2)\,ds+dW_s\), let \(m(s,x)\) be expected *additional* time to explosion at the lower end, starting from x at date s. Use \(m(s,+\infty)=\lim_{x\to+\infty}m(s,x)\), and write
\[
                   A(s)=m_s(s,+\infty),\qquad
        C_0=\frac{1-\gamma_3/\kappa^2}{3},\quad
                   \gamma_3=t_3-\kappa c_3
\]
where \(t_3,c_3\) are the t,c in [H4's autonomous expansion](saddle-mean.md), distinct from time and the parameter in the share dynamics. For the first crossing \(T_\ell\) to or below any fixed density \(0<\ell<\theta\),
\[
\begin{array}{ll}
 E T_\ell= D m(0,u)/\epsilon + C_0\log K+O(1),
  &z_0=L\epsilon u+O(\epsilon^2),\ d_0=O(\epsilon),\\[1mm]
 E T_\ell= D m(0,+\infty)/\epsilon - C_0 A(0)\log K+O(1),
  &\text{both starting densities at least }\theta+\delta_0 .
\end{array}                                                         \tag{2}
\]
Here \(z,d\) are the slow projection and fast difference of the two densities and \(\delta_0>0\) is fixed. Add \((\log K)/|\log a|\) for extinction in each line, retaining a bounded error. All O(1) terms can depend on the stated fixed parameters. In particular no convergence of slopes of adjacent finite sizes is implied by a bounded remainder alone.

When b is zero, A vanishes and there is no high-start logarithm in the time to a fixed lower density. For \(b>0\), \(-1\le A(s)<0\) at every finite s. A timing error acquired on the way *into* the slow region now also changes the remaining journey through it. The difference in the two logarithmic coefficients follows from the derivative of the remaining time with respect to the starting date.

## 2. Properties of the inhomogeneous mean

We give details since a smooth time-dependent approximation in the interior without estimates on its derivatives at the ends would not justify (2).

### Temporal derivatives

Order solutions with the same Brownian path, up to finite exits and then by limits. A constant drift parameter \(\lambda_\infty+b\) bounds the lifetime above. The expected constant-parameter lifetime is uniformly bounded even at the upper entrance by the [homogeneous integral](saddle.md). Markov's inequality and restart at equal intervals give uniformly bounded moments of every positive order. Monotone limits suffice for either endpoint. For constant \(\lambda_\infty\) the lifetime \(\tau_x\) from x is continuous in x in \(L^1\), including at the endpoints with values 0 and the upper limit. This follows from pathwise ordering and continuity of its integral mean. The higher moment bounds upgrade this to every finite \(L^p\).

Relative to that constant parameter process, put \(u=b e^{-rs}\), and \(G=\int_0^\infty e^{-rt}\,dW_t\). The Brownian drift translation identity gives
\[
              m(s,x)= E\big[\tau_x\exp(uG-u^2/(4r))\big].           \tag{3}
\]
Indeed for step-function deterministic shifts on finite intervals this is the shifted density of independent Gaussian increments, and the conditional centered bridges within steps are unchanged. Approximate \(u e^{-rt}\) in \(L^2\) by these shifts. The exponential densities converge in every finite \(L^p\) by Gaussian moments and identify the translated Brownian law on cylinder events, hence on the continuous path space. Up to explosion the solution is a measurable function of this driving path by localization on compact intervals. Translating the driving path adds the desired deterministic drift. Equation (3) follows first for bounded lifetimes and then by integrability.

Differentiating (3) in s any fixed number of times is justified uniformly by polynomial times Gaussian exponential moments. These derivatives are continuous in \((s,x)\), bounded for \(s\ge0\), and vanish at the lower endpoint. They also commute with the limit to the upper endpoint. In particular A and its derivative are bounded.

### Spatial equation and derivative estimates

With \({\cal L}_s=\frac12\partial_{xx}+(\lambda(s)-x^2)\partial_x\),
\[
                         {\cal L}_s m=-1-m_s .                      \tag{4}
\]
One way to verify spatial differentiability is to fix s and a compact x interval, and solve this ordinary equation with the known continuous forcing on the right and endpoint data from m. The Dirichlet solution h exists by an integrating factor. For \(\psi\) solving \({\cal L}_s\psi=-1\) with zero endpoint values, \(m(s,\cdot)-(h+\delta\psi)\) cannot have a positive interior maximum when \(\delta>0\). Start at such a maximum. Stop after a small duration v or at the interval boundary, whichever is earlier. The dynamic programming identity for m, its continuous time derivative, and Itô's formula for \(h+\delta\psi\) give \(0\le -\delta v+o(v)\). Here the stopped time divided by v tends to one almost surely, and continuity on a compact set gives the time expansion in expectation. The opposite inequality follows with \(-\delta\psi\), and then let \(\delta\downarrow0\). This proves (4).

Integration in x gives
\[
 m_x(s,x)=2\int_0^\infty
  e^{-2h(x^2+xh+h^2/3-\lambda(s))}
       [1+m_s(s,x+h)]\,dh .                                         \tag{5}
\]
The growing homogeneous term at \(+\infty\) must vanish by boundedness of m. The integral defines a bounded derivative and is locally uniformly differentiable in s. In particular temporal derivatives have the corresponding spatial derivatives, by integrating on compact x intervals and differentiating. Further spatial differentiability follows by (4) and this argument for temporal derivatives.

For any fixed finite number p of time derivatives and \(j=1,\ldots,4\),
\[
             |\partial_s^p\partial_x^j m|\le C_{p,j}(1+|x|)^{-1-j}.
                                                                        \tag{6}
\]
For \(j=1\) use \(x^2+xh+h^2/3\ge x^2/4\) for large \(|x|\) and cubic decay in h on compact x sets. To see the higher bounds put \(h=v/x^2\) in (5). The exponential becomes
\[
 \exp[-2v(1+v/x^3+v^2/(3x^6)-\lambda(s)/x^2)] .
\]
It is bounded by \(\exp(-v/4)\) at large \(|x|\). A spatial derivative of order i of the prefactor \(x^{-2}\) gains \(|x|^{-i}\). For the exponential its derivatives have this gain up to polynomials in v, also after time derivatives. When \(v\le |x|^3/2\), terms differentiating the function at \(x+v/x^2\) have the same gain by the earlier spatial bounds, inducting on j simultaneously for every fixed temporal order. Beyond that threshold bounded lower derivatives and the exponential tail suffice. This proves (6). Integrating the first derivative bound to the corresponding end yields \(m_s(s,x)=A_\pm(s)+O(1/|x|)\), with \(A_-=0,\ A_+=A\). Returning to the rescaled integral, uniformly for large \(|x|\),
\[
 m_x=\frac{1+A_\pm(s)}{x^2}+O(|x|^{-3}),\qquad
 m_{xx}=-\frac{2(1+A_\pm(s))}{x^3}+O(|x|^{-4}).                     \tag{7}
\]
For the second identity the term differentiating \(m_s\) inside the rescaled integral is \(O(|x|^{-4})\) after the outside factor. Taylor estimation of the exponential relative to \(e^{-2v}\) uses the same polynomial-exponential bounds.

### Sign

Pathwise ordering gives \(m_x\ge0\), so (7) implies \(A\ge-1\). Differentiating (4) in time and applying the stopped diffusion identity to \(m_s\) gives
\[
      m_s(s,x)=E_{s,x}\int_0^\tau
                      \lambda'(s+t)m_x(s+t,X_{s+t})\,dt .            \tag{8}
\]
The lower terminal value is zero, all displayed derivatives here are bounded, and the time tail is integrable. Take compact-space stops and a bounded horizon first, then send them to their limits. On each finite horizon a high exit is negligible for fixed x as the upper level increases, by comparison to Brownian motion plus a bounded upward drift. For \(b>0\) the integral has strictly negative expectation at each finite x. Indeed at each time \(m_x\) is positive on some open interval because m increases from zero to a positive value. By continuity this extends to an open space-time set. From a finite x the process has positive probability to stay in a compact interval and cross such a set before exit. A Brownian path within a sufficiently small uniform tube about a prescribed piecewise smooth driver suffices by continuous dependence there, and such tubes have positive probability by Gaussian increments and Brownian continuity. Finally from any x above a fixed \(x_0\), the time to reach \(x_0\) has uniformly bounded mean by the lifetime bound. With probability at least one half it is below a fixed finite T. Apply (8) from that crossing and use the strictly negative maximum of \(m_s(v,x_0)\) for \(s\le v\le s+T\). The upper entrance therefore also has strictly negative derivative.


## 3. The two contributions to the discrete mean

Use the corrected y coordinate in (3) of [the autonomous calculation](saddle-mean.md). The step-moment bounds (5) there hold uniformly, replacing \(\lambda\) by \(\lambda(s)\), since every single update at date t uses the indicated admissible parameter. As there, work through the slow-region stops with \(|d|\le C(z^2+\epsilon)\) and small fixed \(|z|\). Write
\[
 R=\epsilon+|y|,\quad h=\Delta y,\quad
 H(s,y)=D m(s,y/(L\epsilon))/\epsilon,\quad
 J(y)=\log(y^2+\epsilon^2),\quad J_+(y)=\log(1+y_+^2/\epsilon^2).
\]
All increments of functions of time use \(\Delta s=\epsilon/D\). In particular (4) gives
\[
          m_s(s,y/(L\epsilon))+
          H_y\mu_0 + H_{yy}\sigma^2\epsilon^3/2=-1,\qquad
          \mu_0=\lambda(s)L\epsilon^2/D-\kappa y^2 .
\]
Equations (6) and (7) give \(|\partial_y^j H|\le C R^{-1-j}\), and for \(|y|\ge\epsilon\)
\[
 H_y=\frac{1+A_\pm}{\kappa y^2}+O(\epsilon/|y|^3),\qquad
 H_{yy}=-\frac{2(1+A_\pm)}{\kappa y^3}+O(\epsilon/|y|^4).
\]

The expected change in H on advancing time at \(y+h\) is \(m_s(s,y/(L\epsilon))+O(\epsilon)\). In fact (3) bounds \(m_{ss}\), and the spatial derivatives of the rescaled \(m_s\) cost \(O(\epsilon/R^2)\) and \(O(\epsilon/R^3)\). Apply the signed conditional mean \(E h=O(R^2)\), \(E h^2=O(R^4+\epsilon^3)\), and the negligible probability of \(|h|>R/2\). For the spatial update at fixed time the Taylor argument in (6) of the autonomous note applies. The leading linear errors arise from \(H_y\gamma_3 y^3\) and \(H_{yy}\kappa^2 y^4/2\). The less accurate remainders in the two derivative expansions above still cost \(O(\epsilon)\) after these multiplications. For \(|y|<\epsilon\) both terms are \(O(\epsilon)\) directly. Consequently, with \(a_1=\gamma_3/\kappa-\kappa\),
\[
 \begin{split}
 E\Delta H &= -1+a_1[y+A(s)y_+]+O(\epsilon+y^2),\\
 E\Delta J &= -2\kappa y+O(\epsilon+y^2),\\
 E\Delta J_+ &= -2\kappa y_++O(\epsilon+y^2).
 \end{split}                                                        \tag{9}
\]
The last line needs only a first-order expansion with locally Lipschitz first derivative, with Lipschitz constant \(O(R^{-2})\) on \([y-R/2,y+R/2]\), including intervals containing zero.

Consider now
\[
                 P(s,y)=H(s,y)+\frac{a_1}{2\kappa}
                              [J(y)+A(s)J_+(y)].                   \tag{10}
\]
The time dependence of the last coefficient contributes at most \(C\epsilon E J_+(y+h)\) in absolute conditional expectation. The following estimates verify that this term has bounded **total** contribution up to the narrow-region stop time \(\tau\).

### Summability of the extra term

Uniformly in the starting date, the old upper bounds on total passage time and exceptional stops still apply. Indeed choose a fixed autonomous \(\lambda\) larger than \(\lambda_\infty+b\) to dominate the chain by the [order coupling](saddle.md) at all dates. Take the maximal initial pair. Its moments give \(E\tau=O(1/\epsilon)\) and negligible tails beyond a polynomial cutoff by moments of sufficiently high order. The local high-probability corridor argument of the autonomous proof uses one-step bounds uniform under (1). Summing \(E\Delta y\le C\epsilon^2-c y^2\) in that corridor gives \(E\sum_{i<\tau} y_i^2=O(1)\).

Define the bounded function
\[
            F(y)=\int_0^y\frac{\sqrt\epsilon}{(\epsilon+|v|)^{3/2}}\,dv.
\]
Its first derivative on the same local interval as above has Lipschitz constant at most \(C\sqrt\epsilon/R^{5/2}\). Thus
\[
 E\Delta F\le F'(y)(C\epsilon^2-c y^2)
                       +C\sqrt\epsilon(R^4+\epsilon^3)/R^{5/2}
                       +o(\epsilon).
\]
For \(|y|\ge\epsilon\) the negative term dominates a constant times \(\sqrt{\epsilon |y|}\), and the \(R^4\) error is absorbed by shrinking the fixed corridor. The other error costs \(O(\epsilon)\), as do the positive terms in the inner region. Hence
\[
              E\sum_{i<\tau}\sqrt{\epsilon |y_i|}=O(1).
\]
Since \(\epsilon J_+(y)\le C\sqrt{\epsilon|y|}\), this also bounds the shifted sum with \(y_{i+1}\), the last y being bounded. This argument avoids summing an \(O(\epsilon|\log\epsilon|)\) error over order \(1/\epsilon\) steps, which could conceal the very effect under study.

### Endpoint evaluation

By (9)–(10) the expected stopped duration equals the expected potential at entry minus its expectation at exit, up to \(O(1)\). Bounded-time stopping and the estimates above justify telescoping. At the lower exit, y lies in a fixed compact negative interval except with negligible probability, \(J_+=0\), and H is bounded by (6) and its zero lower limit. Exit errors are negligible since the potential is \(O(1/\epsilon+|\log\epsilon|)\) throughout. From there to the fixed low target takes bounded mean time by the same finite-step comparison as in [the autonomous proof](saddle-mean.md).

For the first line of (2), \(y_0=L\epsilon u+O(\epsilon^2)\), so the J term sees \(2\log\epsilon+O(1)\) and \(J_+=O(1)\). This gives \(C_0\log K\). For equal high starts, entry occurs at a fixed date with y in a compact positive interval except with negligible probability. In H this gives \(D m(0,+\infty)/\epsilon+O(1)\), by the temporal derivative bound and (6). J stays bounded but \(J_+=-2\log\epsilon+O(1)\), multiplied by \(A(0)+O(\epsilon)\). Since \(a_1/(2\kappa)=-3 C_0/2\), the resulting contribution is \(-C_0 A(0)\log K\). Squeezing between equal high starts at the same dates covers the other high preparations. In the final small rectangle the argument for the terminal logarithm uses only a fixed upper bound on the admissible reinforcement and the unchanged blank coefficient a. This proves (2) and the claim for extinction.

The sign of the effect on the total duration still depends on the physical coefficients of the local rule. There is no contradiction between a changing cost that reduces the leading mean and a positive correction relative to that reduced leading term.
