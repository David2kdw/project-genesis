# Optimizing the duration of a paid physical encounter

[E3d design](../../research/design/E-clock.md) · [Poisson contacts](partial.md) · [Prior work](../../literature/notes/engines.md)

We give an exact two-state benchmark for **any** number of level changes and any total contact time in the specified bath. Write \(p\in(q,1)\) for the input probability of a higher-probability group, whose reference mass is \(q\in(0,1)\). An ordinary binary input has \(q=1/2\). For grouped examples use equal probabilities inside each group and restrict the settings to the same symmetry. At setting \(x\in(0,1)\), the high group has Gibbs probability \(x\); its two energy levels relative to the reference are \(-\ln(x/q)\) and \(-\ln[(1-x)/(1-q)]\). Instant jumps in the setting produce the log-ratio work. During a wait the bath replaces the microstate by a draw from the current setting at rate one, independently of the old state. The clock measures contact time only. Arbitrarily rapid changes are free and the work protocol is selected before the input. There is no observation during an encounter.

Use \(z\ge0\), \(\Phi_z=-z^{-1}\ln E e^{-zW}\) with its mean limit, and charge \(g>0\) per unit time. Define
\[
 B_z(p)=\sup_{\text{finite protocols}}\{\Phi_z-gT\}.
\]
Zero duration and zero work are available. A continuous schedule below describes a supremum approximable by finite quenches. A strictly positive \(B_z(p)\) need not cover the additional per-input load.

## Why an intermediate quench must be included in the account

Let \(a_1,a_0\) be the contributions of the two current microstates to \(E e^{-zW}\) **if the setting were returned to \(q\) now**. At zero risk these are ordinary probabilities. Initialize \(a=(p,1-p)\). Changing \(x\) instantaneously leaves \(a\) unchanged, since that change and an immediate return telescope. During a dwell the rate matrix for these contributions yields
\[
 \dot a_1=-(1-x)a_1+x e^{zh}a_0,\quad
 \dot a_0=(1-x)e^{-zh}a_1-x a_0,\qquad
 h=\operatorname{logit}(x)-\operatorname{logit}(q).
\]
For example a low-to-high transition changes the work of a hypothetical return by \(-h\). Use \(y=a_1/(a_1+a_0)\), \(D=1-y+y e^{-zh}\) and \(Q=y(1-x)-(1-y)x e^{zh}\). Then
\[
 -\dot y=u=D Q,\quad \dot\Phi_z=u v,\qquad
 v=\frac{1-e^{-zh}}{zD},\quad v\big|_{z=0}=h . \tag{1}
\]
At zero risk, \(\dot y=x-y\), and the result for mean work follows directly by integrating by parts or taking \(z\downarrow0\). For positive risk \(y\) is a normalized exponential weight, not the microstate frequency. At termination the hypothetical return is actually made, so integrating (1) pays for both endpoints.

## Pay per change in the state variable

Fix \(y>q\). We have \(u>0\) just when \(h<h_e=(\operatorname{logit}y-\operatorname{logit}q)/(1+z)\). Write
\[
 H(y)=\max_h u v,\qquad
 b(y)=\max\{0,\sup_{h<h_e}[v-g/u]\}.
\]
Only \(0<h<h_e\) can give a positive net rate. \(H(y)\) is continuous and strictly increasing from zero at \(q\), since \(u v=(1-e^{-zh})Q/z\) is strictly increasing in \(y\) for each such fixed \(h\). It equals the sharp short-time slope in [E3c](partial.md), since the first-order dwell reward is the one-reset objective converted by the probability of a Poisson event. Thus \(b(y)>0\) precisely when \(H(y)>g\).

For \(y\ge q\) put \(V(y)=\int_q^y b(r)\,dr\). For \(y<q\) define \(V\) by interchanging group labels and using \(1-y,1-q\). This nonnegative potential satisfies
\[
 \dot\Phi_z-g\le -\dot y V'(y)
 \tag{2}
\]
for every setting. Indeed if \(u>0\), use the supremum in \(b\). At \(u=0\) the cost is strictly positive. When \(u<0\), the quantity \(v\) is at least \(v(y,h_e)\ge b(y)\) since \(\partial_h v=e^{-zh}/D^2>0\). This reverses the inequality on multiplication by \(u\). The label swap supplies the other half of the domain, and at \(y=q\) all instantaneous rewards are nonpositive. The derivative is locally bounded and continuous by the interior maximization below, including at the zero-net threshold. Integration rules out gains from going backward, crossing the reference law or repeating partial cycles.

If \(g\ge H(p)\), zero time attains \(V(p)=0\). Otherwise the optimal path descends from \(p\) to the unique \(y_f>q\) with \(H(y_f)=g\), maximizing \(v-g/u\) pointwise, then returns to \(q\) immediately. Equality holds in (2) and \(V(y_f)=0\). Consequently **\(B_z(p)=V(p)\)**.

## Solving the pointwise optimum

Put \(\beta=1+z,\ s(x)=\sqrt{x(1-x)}\) and \(Y=y e^{-zh}/D\). On \(0<h<h_e\), \(Y>x\), \(u>0\) and \(\partial_h u<0\). Direct differentiation gives
\[
 \frac{u^2\,\partial_h v}{-\partial_h u}
 =\frac{(Y-x)^2}{\beta x(1-x)+z(Y-x)^2} . \tag{3}
\]
For instance \(-\partial_h u=e^{zh}D^2[\beta x(1-x)+z(Y-x)^2]\). The right side of (3) decreases strictly towards zero as \(h\) increases. The ratio \((Y-x)/s(x)\) decreases because \(Y\) is nonincreasing and \(\partial_x[(Y-x)/s(x)]\) at fixed \(Y\) equals \(-(x+Y-2xY)/(2s(x)^3)\). The sign of the derivative of \(v-g/u\) is the sign of (3) minus \(g\). Whenever \(H(y)\ge g\), an interior maximizer with value at least zero exists, is unique, and solves
\[
 Y=x+c s(x),\qquad c=\sqrt{\beta g/(1-zg)}. \tag{4}
\]
Here \(zg<1\) by the one-reset bound when \(z>0\). At \(z=0\), (4) is the same first integral as in Esposito, Kawai, Lindenberg & Van den Broeck, [eqs. 3, 13–14](https://arxiv.org/abs/0909.3618v1) with group labels and energy origin chosen accordingly. That paper studies a fixed-time mean-work problem. No priority claim is made about mean optimal control or endpoint jumps.

Equation (4) parametrizes the trajectory by \(x\). Write \(Y(x)=x+c s(x)\), \(h(x)=\operatorname{logit}x-\operatorname{logit}q\),
\[
 B(x)=1+Y(x)(e^{z h(x)}-1),\qquad y(x)=Y(x)e^{z h(x)}/B(x).
\]
Here \(B(x)=1/D\) is just a normalization factor. The feasible branch \(Y<1\) has \(Y'(x)>0\), hence \(y'(x)>0\). Solve \(y(x_i)=p\). The terminal \(x_f\in(q,x_i)\) is the unique root along this branch of
\[
 \frac{c\,s(x_f)}{B(x_f)}\,\frac{e^{z h(x_f)}-1}{z}=g,
 \tag{5}
\]
with the exponential quotient interpreted as \(h(x_f)\) at zero. This is \(uv=g\), just where the optimized ratio is zero.

Put \(\Delta=\arcsin\sqrt{x_i}-\arcsin\sqrt{x_f}\). Integration of \(dy/u=[dY+zY(1-Y)\,dh]/(Y-x)\) and \(d\Phi_z=d\ln D/z+Y\,dh\) gives
\[
 \begin{split}
 T &= \frac{2(\beta-zc^2)}{c}\Delta+
    (\tfrac12+z)\ln\frac{x_i(1-x_i)}{x_f(1-x_f)},\\
 \Phi_z &=\frac{\ln B(x_i)-\ln B(x_f)}{z}+
           \ln\frac{1-x_i}{1-x_f}-2c\Delta .
 \end{split} \tag{6}
\]
At \(z=0\), replace each \(\ln B(x)/z\) by \(Y(x) h(x)\). There are instantaneous jumps from \(q\) to \(x_i\) and \(x_f\) back to \(q\). The formulas depend on the contact clock and the fixed fee, not the absolute temperature after nondimensionalization. The path is regular and remains in a compact subset of \((0,1)\). Approximating it by finitely many constant controls preserves the endpoint and work limits by continuous dependence of the linear equation for \(a\), or of (1) at zero risk. Monotonicity also bounds the largest sum of absolute work increments along such approximations by a constant independent of the discretization.
