# Copying errors, memory of a sign and a delayed critical law

[Question](../../research/design/F-slow.md) · [Test schedule](../../research/design/F-delay.md) · [Global loss](offers.md) · [Finite lifetime](offer-time.md)

At the threshold of the independent-offer process, a common initial coding can influence activity long after the duration of any individual operation or any physical mark (one round). There are two different singular limits here. One concerns deterministic occupation, the other the mean duration in finite systems. We treat them separately. All numerical constants use the binary controller settings of F1, with symmetric, independent copying errors.

## Limits in the wrong order

Tune \(\lambda\) to \(\lambda_b(\mu)\) as the common error probability \(\mu\) varies. Start full with all settings at offset zero and all marks blank. Let \(n_i\) be the occupied fraction after i steps in the deterministic limit. Write
\[
 \alpha=b+(1-a)j_1/h_1=20478/51875,\qquad
 C_0=(1-t_0)^2/(1+\alpha t_0)=410901875/1804019391,\qquad
 t_0=(1-a)/b.
\]
For both offer acceptance rules \(c(q)=(1-e^{-q})/q\) and \(1/(1+q)\) set \(\kappa=-c'(0)\), respectively \(1/2,1\). Then
\[
 \lim_{\mu\downarrow0}\lim_{i\to\infty} i n_i=\frac1{\kappa C_0},
 \qquad
 \lim_{i\to\infty}\lim_{\mu\downarrow0} i n_i=\frac1{(\kappa-\alpha) C_0}.
 \tag{1}
\]
For independent offers the two values are **8.781 and 41.717**. The first equality follows from the formula for \(B_2\) and continuity of the balanced dilute mixture. For the second, every finite number of steps is continuous at zero error. At exactly zero error the initial sign is preserved and only two types occur, with a valid mark or a blank. The [two-type calculation](offer-time.md) gives the coefficient with \(1/2\) replaced by \(\kappa\) and the same projection argument as in the global proof gives its reciprocal as the limit. The initial lack of valid marks changes the transient.

For the finite random independent-offer process from the same common start, write \(\tau\) for the absorption time. The two corresponding orders for \(E\tau/\sqrt K\) give **14.703** (large K first) and **32.047** (zero error first). The variance coefficient at positive error tends to its value for one sign, since at zero error the balanced Perron vector converges to an equal mixture of identical components related by sign reversal. Apply [the moment theorem](offer-time.md) to obtain their ratio \(\sqrt{(1/2)/(1/2-\alpha)}\). For each finite K the mean is continuous at zero error. All transitions are continuous, and the uniform per-step chance of loss is at least \((1-\gamma)^{2K}\). These statements do not give a finite-K error bound.

## Relaxation perpendicular to balance

At low density, when all pooled recipients are blank, use the odd coordinate order \(w,r,u,k\) of [the moment map](conventions.md) per capacity. The linear update is
\[
 \begin{pmatrix}
 va&0&vb&0\\
 0&va&0&vb\\
 0&v^2 h&0&v^2 j\\
 h&0&j&0
 \end{pmatrix},\qquad v=1-2\mu,\quad h=\lambda_b h_1,\quad j=\lambda_b j_1 .
\]
Writing its Perron value as \(\rho_o\), set \(u=Dw,\ k=Dr,\ D=(\rho_o-va)/(vb)\). The bottom rows imply \(r=w/v\) and \(\rho_o D=v(h+jD)\). Therefore the gap g is
\[
 g=1-\rho_o=1-\frac v2\left[a+j+\sqrt{(a-j)^2+4bh}\right]
 =\frac{9785461426875}{984178734662}\mu^2+O(\mu^3).
 \tag{2}
\]
The constant and linear coefficients of g vanish exactly by substituting (3) of the binary model. [The verifier](../../experiments/slow_modes.py) differentiates the radical twice in rational arithmetic. At .003 the gap is about .000086815, corresponding to 11,519 rounds per inverse gap. The disappearance of the first-order term depends on **following the critical curve**. At zero copying error the two matching pairs cannot be connected by a single setting change. Either one change produces an incompatible pair. The quadratic scale reflects that structure. A channel that flips both signs together need not have this property.

## A singular time scale in the deterministic history

Let \(\pi_\pm\) be the two dilute unit-mass distributions at zero copying error. They use matching settings of sign \(+\) or \(-\) and valid marks of that sign with probability \(t_0\), otherwise blanks. The corresponding left functionals are
\[
 L_\pm(z)=\sum_{w=r=\pm1} z_{wrk}\,(1+\alpha rk)/(1+\alpha t_0).
\]
Their value on incompatible types is zero. Start with a family of censuses \(z_0/g\to z_*\) as \(\mu\downarrow0\), with \(Y_*=L_+(z_*)+L_-(z_*)>0\), and set \(D_*=L_+(z_*)-L_-(z_*)\).

**Crossover claim.** For either deterministic placement above, take \(i=\lfloor s/g\rfloor\). Uniformly on closed finite intervals of **positive** s,
\[
 z_i/g\ \longrightarrow\ (Y+D)\pi_+/2+(Y-D)\pi_-/2,
\]
where
\[
 \dot Y=-C_0(\kappa Y^2-\alpha D^2),\qquad
 \dot D=-D-C_0(\kappa-\alpha)YD,\qquad (Y(0),D(0))=(Y_*,D_*).
 \tag{3}
\]
Equivalently \(y=1/Y\), \(x=D/Y\) (limiting conditional writer bias) solve
\[
 \dot y=C_0(\kappa-\alpha x^2),\qquad
 \dot x=-x+C_0\alpha x(1-x^2)/y . \tag{4}
\]
The claim also holds for the dense start with all settings identical and blank marks. In that case the entrance values for (4) are \(y(0+)=0,\ x(0+)=1\) or −1 according to the settings. For a dense initial mixture of exactly fair independent settings on blank marks the values are \(y(0+)=x(0+)=0\) with \(x(s)\equiv0\). The last statement concerns an **exact symmetry** of a deterministic law. It does not prescribe which sign a finite population will choose.

### Reduction on bounded mass scales

Write M for the dilute census operator at the current error. At zero error and critical retention each matching pair has its own primitive two-type class, reached in at most one step also from an inconsistent previous mark. The two classes with incompatible settings become subcritical after one step. Such controllers only get marks with mean viable count \(a-b\) or a blank with mean a, both below one. Thus the two copies of eigenvalue one are semisimple and all remaining eigenvalues lie strictly inside the unit disk. Under simultaneous sign reversal each symmetry subspace has one simple leading eigenvalue. At small positive error these eigenvalues are 1 and \(1-g\). The even and odd signed moment projections have nonzero overlap with their respective leading vectors at zero, hence also nearby. This justifies using the eigenvalue in (2) of this note for the full census.

Choose analytic eigenvectors \(u_e,u_o\) and dual functionals \(\ell_e,\ell_o\) in the two subspaces, paired to one. At zero they are
\[
 u_e=(\pi_++\pi_-)/2,\quad u_o=(\pi_+-\pi_-)/2,\qquad
 \ell_e=L_++L_-,\quad \ell_o=L_+-L_- .
\]
Normalize \(u_e\) to unit mass and \(u_o\) to unit writer moment. Local analyticity follows by solving the normalized simple eigenvalue equation separately in each subspace. Decompose
\(z=u_e A+u_o B+r\)
with \(\ell_e r=\ell_o r=0\). Here A and B are amplitudes. On the complementary subspace powers decay geometrically, uniformly for small error. One can fix a norm in which the full complementary matrix \(M-u_e\ell_e-(1-g)u_o\ell_o\) has norm strictly below one, first at zero using a weighted sum of norms of its powers, then nearby by continuity.

The full update is \(M z+Q_\mu(z)+O(\|z\|^3)\) with smooth quadratic part near zero. Evaluate the two projection components of \(Q_0\) on \(p_+\pi_++p_-\pi_-\), \(A=p_++p_-,\ B=p_+-p_-\). The spare mass from sign i is \((1-t_0)p_i\). A fraction \(\kappa(1-t_0)A\) is lost to first order, and an accepted spare sees mean signed mark \((1-t_0)B\) to first order. A blank offspring is worth \(1/(1+\alpha t_0)\) under its own left projection. For sign \(i=\pm1\), the quadratic change in that projection is therefore
\[
 -C_0 p_i(\kappa A-i\alpha B).
\]
Taking sum and difference gives the two quadratic terms of (3). The only first-order leakage is the term \(-g B\).

When \(\|z\|=O(g)\), the remainder satisfies \(\|r_{j+1}\|\le\eta\|r_j\|+O(g^2)\) with \(\eta<1\). On \(O(1/g)\) steps its norm sums to \(O(g)\). Divide A and B by g. The updates are Euler steps of length g for (3) with vanishing total error, since evaluating the quadratic term off the limiting subspace costs \(O(g\|r_j\|+\mu g^2)\) per step before scaling, and the cubic remainder costs \(O(g^3)\). Equation (4) keeps \(|x|\le1\) and y increases at least at rate \(C_0(\kappa-\alpha)>0\). To justify the boundedness assumed above, stop when the scaled amplitudes leave a fixed larger bounded neighborhood of the limiting solution. The complementary estimate up to that exit bounds \(\|z\|/g\) by a constant by induction, and the Lipschitz Euler error bound on this interval prevents exit for small g. The initial complementary term divided by g vanishes away from \(s=0\). This proves the finite-mass claim.

### Entrance from a dense start

We give more detail because substituting an infinite initial mass into (3) is not an ordinary initial-value problem. At zero error the common-sign launch eventually has arbitrarily small A and \(\|r\|/A\), by (1) and convergence of the normalized two-type census. The exactly balanced launch also has this property. In its zero-error dynamics the incompatible types see only mismatched marks after a reservation and mean-zero marks after pooling. Thus from the first update their total mass decreases at least geometrically with factor a. The compatible types have positive mass. Their projection A loses precisely the blank-recipient contribution from pooled rejections since the pooled signal is zero. The fractional loss is comparable to n because \(1-c\) is comparable to n, the spare rates are bounded away from zero and the compatible weights are positive. Hence \(A\to0\) and \(A_{j+1}/A_j\to1\). The incompatible mass is \(o(A)\), and geometric contraction of the complementary matrix gives \(r/A\to0\).

Fix a sufficiently late but finite entry time J on the zero-error trajectory. Continuity gives the same smallness conditions at J for small positive errors. We use the following uniform estimates thereafter:
\[
 n\asymp A,\quad |B|/A\le1+C\mu,\quad
 c_1 A^2\le A-A'\le c_2 A^2,\qquad
 \|r_j\|\le C A_j^2+C\eta^{j-J}\|r_J\|. \tag{5}
\]
Here and below \(\eta<1\) may be enlarged. To check the estimates, assume \(A\) small and \(\|r\|\le\delta A\) for small fixed \(\delta\). Total mass is \(A+\mathbf1^\top r\), so it is comparable to A. At zero the two projection functionals satisfy \(|\ell_o z|\le\ell_e z\) on nonnegative vectors. At small error this gives \(|B|\le A+O(\mu n)\). The quadratic projections above then yield, uniformly,
\[
 A'=A-C_0(\kappa A^2-\alpha B^2)+O((\mu+\delta+A)A^2).
\]
Since \(\kappa>\alpha\), the two-sided descent follows. Complementary contraction gives \(\|r'\|\le\eta\|r\|+C A^2\). This preserves the assumed cone if A is sufficiently small relative to \(\delta\). The lower bound \(A'/A\ge1-c_2 A\) can be made larger than \(\sqrt\eta\) by choosing J late. Summing the contraction against the past squared amplitudes gives the sharper last estimate of (5).

Write \(y_j=g/A_j,\ x_j=B_j/A_j\). The bounds on A imply \(A_j\asymp(A_J^{-1}+j-J)^{-1}\). On every compact interval of positive scaled times s, (5) gives \(\|r_j\|=O(g^2)\), and \(y_j\) is bounded above and away from zero there. The bounded-amplitude argument, or direct substitution into the recursions, gives (4) for every subsequential limit of the linearly interpolated variables. Compactness on each such interval follows from uniform \(O(g)\) increments, and \(y(0+)=0\) follows from the inverse-amplitude bound. In the exactly balanced case \(x_j=0\) identically, giving the asserted solution.

For the positive common launch, the identity for the odd projection also yields
\[
 x_{j+1}-x_j=-g x_j+C_0\alpha A_j x_j(1-x_j^2)
    +O(A_j^2+\mu A_j+g A_j+\|r_j\|).
\]
While \(x_j\ge0\), the second term is at least \(-C\mu A_j\). For fixed small b, sum up to \(j=\lfloor b/g\rfloor\). The total possible downward displacement before crossing zero is bounded by
\[
 C\big[b+(\mu+g)\log(1/g)+ A_J+\|r_J\|\big]
\]
for sufficiently small g with J fixed. At fixed J, \(x_J\to1\). Taking J large and b small therefore precludes a first crossing there. This proves the entrance condition \(x(0+)=1\). A negative launch follows by reversal.

As y is strictly increasing, parametrize x by y. Then
\[
 \frac{dx}{dy}=-\frac{x}{C_0(\kappa-\alpha x^2)}
        +\frac{\alpha x(1-x^2)}{(\kappa-\alpha x^2)y}.
\]
Near \(x=1\) the numerator function of the \(1/y\) term has strictly negative derivative, and so does the first term. Two solutions entering at one cannot separate, since their distance is nonincreasing there and tends to zero as y tends to zero. Ordinary uniqueness continues them for all positive s. The scaled trajectories therefore converge without subsequence extraction.

### What the delay measures

At the positive entrance \(y\sim C_0(\kappa-\alpha)s\), and \(x=1-s(\kappa-\alpha)/(\kappa+\alpha)+o(s)\). For instance substitute \(1-x\) into the differential equation in y. It has a constant forcing plus a damping coefficient \([2\alpha/(\kappa-\alpha)+o(1)]/y\). Integrating with bounds on that coefficient gives the stated first-order term. At large s the bias decays at least exponentially from some time onward by (4) and linear growth of y. Integration gives
\[
 y(s)=C_0\kappa(s-\Delta)+o(1),\qquad
 \Delta=\frac{\alpha}{\kappa}\int_0^\infty x(s)^2\,ds .
\]
The numerical shifts obtained by evaluating \(s-y(s)/(C_0\kappa)\) at s=48 are about **1.33415** for independent offers and **.33860** for the reciprocal rule. They are delays on the inverse-gap time scale **in the limiting equation**. At a particular fixed error there can be further corrections. In particular one should not infer a fixed time shift at arbitrarily long times from these two leading-order calculations.

For numerical work [the reduced equation](../../genesis/slow.py) starts at \(s=10^{-7}\) or earlier and [the comparison](../../experiments/slow_modes.py) uses a separate extended-precision [twelve-cell update](../../experiments/slow_census.cpp). The [prespecified test](../../research/design/F-delay.md) includes a simple adjustment of the vertical normalization to agree with the fixed-error limit. This improves some late-time values but worsens some early values. Neither form guards physical capacity at large error. Consult the stored [errors](../../results/offer_time/slow_errors.csv) before using either as a predictor.
