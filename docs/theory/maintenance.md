# Maintaining an established offset is a separate problem

[F4 plan](../../research/design/F-maintenance.md) · [Controller model](conventions.md) · [Exact coefficient checks](../../experiments/steady_certificate.py) · [Failure log](../../research/failures/convention-boundaries.md)

These results describe the deterministic limit for each step of an externally driven process. They concern expected work under competing, limited renewal. A positive fixed point is an invariant distribution of **site fractions**. Every finite population with ticket success probability below one still eventually empties without reseeding.

## Eliminate positional continuity

Allow \(d\ge2\) offsets. Suppose copy changes in w and r are independent, and the w channel is symmetric with probability \(\mu_w\) of changing to a uniformly chosen different value. Assume
\(\alpha=|1-d\mu_w/(d-1)|<1\). Use matching of tickets to free places as in F1. The following variants both eliminate the long-time advantage of an initial common offset.

1. Give no reservations, \(\lambda=0\).
2. Preserve who gets an activation, including any reserved priority, and all selected sites. Uniformly permute the winning controllers among these selected places before each encounter, independently of their marks. This can leave the set of occupied places exactly unchanged in the current round.

Take \(0<\gamma,R<1,\ x>1/d,\ p>1/d\). For every nonempty initial distribution, both fluid histories satisfy
\[
 n_t\sim C\{\gamma[1+R(1/d-x)]\}^t\quad (0<C<\infty). \tag{1}
\]
No assumption of initially independent writing and reading, or of initially blank marks, is needed.

**Proof.** From the first reallocation onward the mark and the current pair of offsets are independent conditional on activity. In variant 1 this is the product in the pooled part of the census map. In variant 2 it follows from the random permutation. Let D be the largest total variation distance to uniform of w conditional on a populated value of r. The expected weight with which a controller contributes seated copies, after averaging over the previous mark, depends on r and not w. This remains true under capacity truncation, which takes a common fraction of pooled proposals. For a given new reading offset, the distribution of old w is therefore a mixture of its old distributions conditional on r. Convexity and the symmetric copying kernel give \(D_{t+1}\le\alpha D_t\). Changing the **reader** alone is not enough for this conclusion.

A valid mark carries the old w. In variant 1 the occupied sites sample the previous places uniformly. In variant 2 the probability a destination is occupied depends on its old controller via its probability of reserving, plus the common chance of accepting a pooled ticket if unreserved. After averaging over old marks it too depends only on old r. Thus the offset distribution of valid marks among occupied sites is a mixture of previous writer distributions conditional on r, within \(D_{t-1}\) of uniform. Blanks already have the reference high probability. The mean high probability at an active site differs from \(1/d\) by at most \(D_{t-1}\). The ratio of expected viable tickets to current mass tends to \(a=\gamma[1+R(1/d-x)]\in(0,1)\) with summable errors. Eventually there is no truncation and \(n_{t+1}/n_t=a+O(\alpha^{t-2})\). The ratios are strictly positive, proving (1) by convergence of the product.

**Boundary case.** Use F1's default binary probabilities with \(\lambda=0\) and exactly inherited \(w=r=0\). From full occupancy facing blanks, \(n_0=1,\ n_1=.836,\ n_{t+1}=\min(1,n_t(.836+.342 n_{t-1}))\). Density returns to one at t=3 and stays there. Even arbitrarily small positive copying noise in w changes this infinite-duration conclusion. Equation (1) concerns the large-system dynamics. Finite drift can keep a particular sign common much longer or remove it sooner.

## A steady-state diagram for positive error

Use the **original** allocation without the additional permutation. Fix the F1 binary parameters except \(\lambda\in[0,1]\) and \(0<\mu\le .02\), with equal and independent alteration probabilities for the two signs. Let \(\lambda_b\) denote the threshold (3) in the [binary reduction](conventions.md). There is a second value \(0<\lambda_m<.2\), strictly increasing with \(\mu\) through this range. The following table lists **all nonempty stationary censuses**. A pair in the table consists of two states that exchange under simultaneous reversal of signs. The empty state always exists.

| Reservation probability | Stationary possibilities |
|---|---|
| \([0,\lambda_m)\) | None |
| \(\lambda_m\) | One full pair, just at zero surplus |
| \((\lambda_m,\lambda_b)\) | One full pair and one lower-density pair |
| \(\lambda_b\) | One full pair, plus a sign-symmetric family at every density \(0<n\le1\) |
| \((\lambda_b,1]\) | One full pair and one full sign-symmetric state |

For \(\mu=.003\), \(\lambda_m\) lies between .01399877933004 and .01399877933005, while \(\lambda_b\) is about .60732383. These statements classify stationary solutions, neither their basins nor the absence of other recurrent motions. Positive sign bias need not reach the 90% entry criterion. The gap between \(\lambda_m\) and \(\lambda_b\) is not a direct measure of irreversibility.

### Reduction to two scalar equations

Let \(v=1-2\mu\). Use \(a=.836,\ b=.342,\ h=\lambda h_1,\ j=\lambda j_1,\ h_1=.70965,\ j_1=.228285,\ m=a-h,\ l=b-j\). Normalized by the occupied fraction n, write the eight signed moments in (2) of the model as
\[
 (1,t,d_0,f,w,r,u,k).
\]
Here w,r,k are **conditional mean signs**, not individual signs. Every nonzero equilibrium satisfies
\[
 c=\frac{1-h-jt}{m+lt},\quad t_0=\frac{1-a}{b}\le t\le 1,\quad
 n=1\quad\text{or}\quad c=1\ (t=t_0).
\]
Indeed \(A=h+cm,\ B=j+cl\) multiply the two mass terms, so \(1=A+Bt\). The spare-ticket rate \(m+lt\) is positive throughout the physical range. A strictly positive fraction of sites is available even at full occupancy since \(h+j<1\). Consequently \(B>0\) and \(c>0\).

For compactness define
\[
\begin{array}{ll}
 H=h+jt,\quad N=m+lt,\quad G=jm+l(1-h),& B=G/N,\\
 C=t+(1-v)/(vB),\quad E=t+(1-v^2)/(v^2 B), & U=h+j C,\quad J=h/E+j,\\
 Q=c(m+l C),\qquad P=c(m/E+l),&
 \xi=n(1-U)/(1-nH),\quad z=U+(1-H)\xi.
\end{array}
\]
In particular \(G=.342-.28013904\lambda>0\), \(H<1\), \(U\le h+j+(1-v)/v<1\) since \(j\le B\). All fractions used below have positive denominators for nonzero density.

The signed equilibrium equations for \(d_0,w,r\) first give
\[
 d_0=f/E,\qquad u=Cw,\qquad k=Cr.
\]
The mean sign of marks available to the pool is then \(\xi w\). Substitution into the k equation gives \(k=zw\). If \(w=0\) all odd moments vanish and the balanced analysis applies. For \(w\ne0\), the equations for f, t and u become
\[
 f=v(H+\xi Q w^2),\qquad
 t=v(J f+\xi Q w^2 z/C),\qquad
 C/v^2=U z/C+\xi P f .
\]
Thus a candidate needs
\[
 f=\frac{C t+v z H}{v C J+z},\qquad
 w^2=\frac{f/v-H}{\xi Q},\qquad
 \mathcal R=Uz/C+\xi P f-C/v^2=0 . \tag{2}
\]
The sign of \(w^2\) is the sign of \(Z=t-v^2JH\). A sign choice for w uniquely determines all eight moments.

### Full occupancy

Here \(n=z=1,\ \xi=(1-U)/(1-H)\). Define
\[
 \widehat C=v T G+(1-v)N,\quad
 \widehat E=v^2 T G+(1-v^2)N,\quad
 \widehat U=v hG+j\widehat C,
\]
with \(T=t\) as the polynomial variable. The following polynomial has the sign of \(\mathcal R\):
\[
\begin{split}
 F={}&(v^3\widehat U G-\widehat C^2)
 [\widehat C(v^2 h G+j\widehat E)+\widehat E G]\\
 &+v\widehat C(vG-\widehat U)[v^2G+l(1-v^2)]
             (\widehat C T+v^2 H G).
\end{split}
\]
For verification, \(\widehat C=v G C,\ \widehat E=v^2 G E,\ \widehat U=v G U\). Use \(mG+l GE=N[G+l(1-v^2)/v^2]\) in the term from \(\xi P\). The polynomial \(Z_*=T\widehat E-v^2 H(v^2hG+j\widehat E)\) similarly has the sign of Z.

**Counting roots.** On the unit square in \(\lambda\) and \(s=(T-t_0)/(1-t_0)\) write F in the tensor Bernstein basis of degrees (5,4), with coefficients \(R_{ij}(\mu)\). The [exact verifier](../../experiments/steady_certificate.py) and [bounds](../../results/conventions/bernstein.csv) establish the following signs on \(0<\mu\le.02\).

- \(R_{0j}<0\) for all j. For i=1 through 5, \(R_{i0}>0,\ R_{i4}<0\). For every such i, \(R_{ij}/(-R_{0j})\) is strictly decreasing in j. Cross multiplication checks four inequalities per row.
- \(F(.2,t_0)>0\). On \(0\le\lambda\le.2\), \(F(\lambda,t_0)\) strictly increases in \(\lambda\) and decreases in \(\mu\).
- For \(\lambda\ge .585\), \(t_s=.954-9.5\mu\) gives \(F(\lambda,t_s)>0,\ Z_*(\lambda,t_s)>0\). At \(t_0\), \(Z_*>0\) for \(\lambda=.585\) and \(Z_*<0\) for \(\lambda=.75\).

To reproduce each sign, convert monomials on \([0,1]\) by replacing \(x^r\) with coefficient \(\binom{i}{r}/\binom{d}{r}\) at Bernstein index i, zero for \(i<r\), and take tensor products. For checks with a vanishing factor of \(\mu\) remove it exactly before bounding the quotient. Rescale the relevant intervals to \([0,1]\). Each remaining coefficient in each listed positive test has a strictly positive rational lower bound. There is no floating-point extremum test in these sign certificates.

At \(t_0\) there is just one sign change in the degree-five coefficients in \(\lambda\). Substituting \(\lambda=y/(1+y)\) and applying Descartes' rule gives at most one positive root. The endpoint signs locate it in \((0,.2)\). Call it \(\lambda_m\). The derivative signs prove strict increase with copying error. For fixed positive \(\lambda\), divide each t coefficient by \(-R_{0j}\). It is a Bernstein average over i of strictly decreasing rows and one constant row, so is strictly decreasing in j. The last coefficient is negative. The same sign argument now gives no full root below \(\lambda_m\), exactly the endpoint \(t_0\) at equality, and a unique interior root above it. All these roots are simple in t, including at that endpoint.

For the full root to represent a nonzero bias, check Z. At \(t_0\) the sign switches at \(\lambda_b\) by the balanced equation. For increasing t, \(E\) increases, \(J\) decreases, and
\[
 \partial_t Z\ge1-v^2 j J\ge1-j_1(h_1/t_0+j_1)>0.
\]
Hence \(Z>0\) on the full roots up through \(\lambda_b\). Beyond that value, the sign certificates at \(t_s\) place the unique root above \(t_s\) with \(Z>0\).

### Below capacity

When \(n<1\), \(t=t_0,\ c=1\) and Z is positive only below \(\lambda_b\). The case \(\lambda=0\) was settled by (1). For the rest take \(0<\lambda<\lambda_b\). The variable z increases strictly from U to 1 as n rises from 0 to 1. Its inverse is
\[
 \xi=(z-U)/(1-H),\qquad n=\xi/(1-U+\xi H).
\]
At \(z=U\), \(\mathcal R=U^2/C-C/v^2<0\). To verify strictness even at \(\lambda_b\), substitute
\[
 C_0=(1-va)/(vb),\qquad E_0=(1-v^2 a)/(v^2 b),\qquad
 \lambda_b^2=t_0 E_0/[v^2(h_1+j_1 E_0)(h_1+j_1 t_0)].
\]
The required inequality becomes
\[
 C_0^2(h_1+j_1 E_0)(h_1+j_1 t_0)-t_0 E_0(h_1+j_1 C_0)^2>0 .
\]
Its product with \(v^4/\mu^2\) has a strictly positive Bernstein bound in the same certificate. Decreasing \(\lambda\) decreases U. At \(z=1\) the residual is positive exactly for \(\lambda>\lambda_m\) by the full-capacity result. Between these endpoints the residual increases strictly. Indeed \(zf\) increases because \(z/(v C J+z)\) and \(Ct+v z H\) increase, and \((z-U)f=(1-U/z)zf\). This proves uniqueness of the lower-density candidate in the stated interval. Its limits as \(\lambda\) tends to \(\lambda_m\) from above and \(\lambda_b\) from below are the full root at \(t_0\) and a **positive** density with \(w=0\), respectively. The latter density need not be typical of a fair launch.

### Are the signed solutions physical?

For the balanced cases, the Perron construction in [the binary reduction](conventions.md) uses a common fixed c. To make the realization argument precise, first give pooled daughters independent fair *valid* marks. This is a positive linear reproduction map on nonblank types, commuting with simultaneous reversal. For positive \(\lambda,c,\mu\), all its entries are positive because both signs can be copied with positive probability and both pooled ticket probabilities are positive. Its Perron vector is balanced. The projection of fair nonblank initial types has even coordinates \((1,0,0,0)\), so the full and even Perron roots agree by iteration. At a unit root, use its normalized moments scaled to the desired density. Distribute the actual unreserved marks, including blanks, by the census map. The mean of these marks remains zero. All eight moments are therefore unchanged. At full density the mass equation ensures the required c. Below capacity \(c=1\) is possible only at \(\lambda_b\). The balanced unit-root equation is necessary for **any** nonnegative balanced realization even if the even moments were at first allowed to be signed. Indeed the fixed-c map with fair valid marks has the same moments on every iteration and is positive, so a nonzero constant mass requires Perron root one.

For a general signed candidate, the proportions of parent sign pairs \((\alpha,\beta)\) and their contributions weighted by the parent reader times its mark are
\[
 X_{\alpha\beta}=\tfrac14(1+\alpha w+\beta r+\alpha\beta d_0),\qquad
 Y_{\alpha\beta}=\tfrac14(t+\alpha u+\beta k+\alpha\beta f).
\]
The fractions per active parent reserving and proposing are \(hX+jY\) and \(mX+lY\). The free-place masses are \(n\sum_\beta [(1-h)X_{\alpha\beta}-jY_{\alpha\beta}]\) and \(1-n\) for blanks. Thus one application of the census formula, including both copy channels, reconstructs a **unique** signed census from the eight moments. Use the given c, which obeys the mass balance, and distribute proposals over the free places in proportion to their masses. The resulting census has precisely the input moments and is fixed by construction.

Follow the lower-density biased branch continuously from its balanced endpoint at \(\lambda_b\). This is possible by the simple residual root and the explicit inversion above. At any nonnegative stationary census with positive mass, all sign pairs occur since both signs can result from either sign. Both valid marks receive strictly positive free-place mass. All proposed sign pairs have positive mass even at \(\lambda=1\) because the probability of two deliveries is positive for each type. Every **nonblank** cell is then positive, and so is every blank cell if \(n<1\). Hence a first zero on the interior of the lower branch is impossible. At \(\lambda_m\) the limit remains nonnegative and loses only the blank cells. Continue back up the full branch from \(\lambda_m\) to 1 using the same argument on the nonblank cells. This also rules out roots that would require, for instance, a conditional mean sign greater than one.

### Vanishing copying error

At \(T=t_0,\ \lambda=\mu=0\), the polynomial F vanishes with strictly positive derivative in \(\lambda\). Implicit differentiation twice gives
\[
 \lambda_m(\mu)=
 \frac{1025000000}{230551563}\mu+
 \frac{417430893831250000}{5906002577971441}\mu^2+O(\mu^3)
 \simeq 4.44586\mu+70.67909\mu^2 .
\]
The [brackets](../../results/conventions/boundaries.csv) compare this expansion with exact rational bisections for ten errors. These numbers use a common probability of altering the two signs, independently. Changing the channel or changing the number of symbols requires a new calculation. The loss under complete mixing in (1) holds more broadly.

## A global loss result at small positive retention

No fixed point by itself is a weak diagnostic of collapse. The next argument excludes oscillatory persistence on a smaller interval. At the F1 settings with \(\mu=.003\), for every nonempty initial census and \(0\le\lambda\le.006\),
\[
 n_t\sim C\rho^t,\qquad C>0,\quad \rho=\rho(E(1))<1 .
\]
Throughout this section take \(L=.006,\ h_*=L(h_1+j_1)\). Regardless of census, the fraction of proposals accepted satisfies
\[
 c\ge c_*=(1-h_*)/(a+b-h_*).
\]
Indeed total viability is at most \(a+b\), and if capped with reserved mass s, \(c\ge(1-s)/(a+b-s)\), decreasing in s. For each old type its reservation rate divided by viable tickets is at most L. Therefore the fraction of reserved copies among all accepted copies of **each** type, and each new sign pair after copying, is at most
\[
 \tau=L/[L+c_*(1-L)].
\]
Given any new sign pair, its mean mark lies in \((1-\tau)y+[-\tau,\tau]\), using the previous pool signal y. All pooled copies see the common mean y, and reserved contributions have absolute mean at most one.

Let \(D_t=\max_r|E[w\mid r]|\) over occupied reader types. An upper bound D on its limsup gives the following limsup bounds on the absolute pool signal and the absolute conditional mean mark, respectively:
\[
 Y=\min(1,(D+h_*)/(1-h_*)),\qquad M=(1-\tau)Y+\tau .
\]
This follows by subtracting the reserved mass from the total writer mass. To update D, weight each old pair by its rate of accepted tickets \(A+B r E[k\mid w,r]\), with \(A=h+cm,\ B=j+cl\). Here \(B/A\le\kappa=b/a\), since \(j_1/h_1<b/a\). For the two w values at fixed r the relative difference of weights (absolute difference divided by sum) has limsup at most
\[
 \delta=\frac{\kappa\tau}{1-\kappa(1-\tau)Y}.
\]
The interval above for the conditional mean mark gives the extreme weights by taking its opposite endpoints. The new absolute conditional writer bias after weighting is bounded by \((D_t+\delta_t)/(1+D_t\delta_t)\) using the actual maximum relative difference \(\delta_t\). This is the two-value reweighting formula. Reader copying then mixes conditional distributions and writer copying multiplies their biases by v.

Thus \(D_\infty=\limsup D_t\) obeys \(D_\infty\le v(D_\infty+\delta)/(1+D_\infty\delta)\) whenever \(D_\infty\le D\). Starting at 1, the successive rational upper bounds .5559, .4784 and .4664 each satisfy the **strict reverse inequality** with \(\delta\) computed at the previous bound. Substitution suffices since the quadratic \(\delta x^2+(1-v)x-v\delta\) increases on \(x\ge0\). The last bound gives \(M<.4785<t_0\), so eventually \(n_{t+1}/n_t\le a+b\,|T_t/n_t|\) is bounded strictly below one.

For positive \(\lambda\), near zero the census map equals the primitive dilute operator plus a remainder \(O(n^2)\) since only an \(O(n)\) fraction of destinations seen by pooled tickets have valid marks. Projecting on its positive left Perron eigenvector (column census convention) gives a scalar comparable to n with successive ratios \(\rho+O(n)\). The relative errors are summable, so the scaled projection has a strictly positive finite limit. All transverse components scaled by \(\rho^t\) vanish by the strictly smaller remaining spectral radius and the summable scaled remainder. At zero retention use (1). The gap between .006 and \(\lambda_m(.003)\) remains open for the global conclusion.

## Stability is a separate question

Away from the switching surface \(an+bT=1\), the update is differentiable. Write \(\mathcal J\) for its Jacobian in the eight moment coordinates. The full twelve-type map has the same nonzero eigenvalues. Indeed it is a linear projection followed by the census reconstruction, so its derivative has the two factors in the reverse order. The nonzero eigenvalues on the full branch are also attainable within the nonblank, unit-mass face, since the map sends a neighborhood to this face after at most two steps there. Inside the lower branch the census lies in the interior.

### The lower pair is always unstable

Consider the residual in the original moment order, divide each row by n and change inputs to n and the seven normalized moments. At a fixed point only positive determinant factors are introduced. Eliminate with row order \((n,d_0,w,r,k,f,t,u)\) and column order \((t,d_0,u,r,k,f,w,n)\) below capacity. First solve the mass equation for t. Then solve successively for \(d_0,u,r,k,f\) as in (2), using r in terms of k. The pivots are
\[
 -b,\quad v^2 B E,\quad -vB,\quad v B C,\quad 1,\quad 1 .
\]
The t residual has become
\[
 Z-v\xi Q w^2(vJ+z/C),
\]
with w pivot of sign \(-\operatorname{sgn}w\). Eliminating w leaves the last residual \(-v^2w\mathcal R\) with n pivot of sign \(-\operatorname{sgn}(w\mathcal R_n)\). The row permutation is odd and the column permutation even. Therefore
\[
 \operatorname{sgn}\det(I-\mathcal J)=-\operatorname{sgn}\mathcal R_n=-1 .
\]
Complex conjugate eigenvalues give positive paired contributions. At least one real eigenvalue exceeds one, which proves instability, even arbitrarily close to the endpoints of the open interval.

At strict saturation interchange n and t in this column order. The mass pivot is now positive because its residual is \(1-1/n\). The final pivot uses \(\mathcal R_t\), differentiating with the acceptance c determined by t. The determinant has sign \(-\operatorname{sgn}\mathcal R_t=+1\), by the simple crossing from positive to negative above. This alone does **not** show attraction.

### The balanced states change transverse stability

At a balanced stationary state put
\[
 g=ncN/(1-nH),\quad x=nc(m d_0+l f)/(1-nH).
\]
Then \(0<x\le g\le1\) because the old sign product times the pooled ticket rate has mean \(m d_0+l f\) and the rate is nonnegative. To analyze tiny odd perturbations write them as \(w,r,u,k\) normalized to the constant n. The transverse derivative is
\[
 w'=v(Aw+Bu),\qquad r'=v(Ar+Bk),\qquad
 u'=v^2[x((1-h)w-ju)+hr+jk],\qquad
 k'=[h+g(1-h)]w+j(1-g)u.
\]
This odd response is the same on either side of the capacity switch because the unperturbed odd coordinates vanish. In coordinates \((w,r,u+w,k)\) its matrix is primitive and nonnegative. In particular the new third diagonal entry is \(vB-v^2xj>0\), the first diagonal is \(v(A-B)>0\) and the last row begins with \(h-j+g(1-h+j)>0\). The other entries are nonnegative and the graph has the cycle \(w\to k\to r\to u+w\to w\) through all coordinates.

Apply this matrix to the positive vector \((1,z/C,1+C,z)\). Only the third coordinate changes, by exactly \(v^2\mathcal R\), using \(f=vH\) at \(Z=0\). A positive left Perron vector therefore puts the growth factor above, at, or below one according to the sign of the residual. At \(\lambda>\lambda_b\) the full balanced state has a strictly smaller t than the full biased root by the sign of Z. Hence \(\mathcal R>0\) and the balanced state is unstable. At \(\lambda=\lambda_b\), the density where the lower pair meets the balanced line is the **unique transverse threshold**. Smaller densities contract the odd perturbations, larger densities amplify them. This statement is local and the even density direction along the line is neutral. At switch points a one-sided test need not decide nonlinear stability.

### The strictly full biased pair is locally attracting

**Computer-assisted result.** For the whole parameter family of the stationary diagram, \(\lambda>\lambda_m(\mu)\) implies that the biased full states are locally exponentially attracting. At \(\lambda=\lambda_m\) this test only describes the capped side. A basin boundary need not coincide with the stable manifold of one of the lower equilibria.

Here are the algebraic reduction and verification procedure. The mass row at saturation is zero, so drop its coordinate. Divide the odd perturbations by the nonzero equilibrium w. This is a similarity transform. Put
\[
 L=l/N,\quad M_C=(m+l C)/N,\quad M_E=(m+l E)/N,\quad
 V=1-U,\quad T_s=V/N,\quad X=f/v-H,\quad W=X/(V M_C)=w^2.
\]
In this subsection \(A=1-Bt,\ d=d_0=f/E,\ z=1\). In particular
\(M_C=1+(1-v)l/(vG)\) and \(M_E=1+(1-v^2)l/(v^2 G)\). When n is fixed at 1 the product of the pooled acceptance and the mean free signal equals \(((1-h)w-ju)/(m+lt)\). Its t derivative is minus L times itself. Also \(c_t=-B/N\). With columns \((t,d,f,w,r,u,k)\) in the transformed coordinates, the derivative has rows
\[
\small
\begin{pmatrix}
 -v L X/C & v h & v j & v(1-h) M_C W/C & v m T_s W & -v j M_C W/C & v l T_s W\\
 -v^2 B M_E d&v^2 A&v^2 B&0&0&0&0\\
 v(j-L X)&0&0&v W [(1-h) M_C+m T_s]&0&v W (l T_s-j M_C)&0\\
 -v B M_C&0&0&v A&0&v B&0\\
 -v B M_C/C&0&0&0&v A&0&v B\\
 -v^2 L V M_E d&v^2 T_s m&v^2 T_s l&v^2(1-h) M_E d&v^2 h&-v^2 j M_E d&v^2 j\\
 0&0&0&1&0&0&0
\end{pmatrix}.
\]
All entries are rational functions of \(\lambda,\mu,t\). No square roots are needed. This matrix also gives an algebraic extension away from the roots. Only when its arguments solve the stated equilibrium equations is it used as a derivative at a stationary point.

Let p be its monic characteristic polynomial. Start at degree seven. Given the current monic polynomial of degree q and constant coefficient d, verify \(|d|<1\) and replace it by
\[
 \frac{p(s)-d s^q p(1/s)}{s(1-d^2)} .
\]
This reduction preserves the property of having all roots strictly inside the unit disk. A root on the unit circle occurs in both or neither because \(|p(s)|=|s^q p(1/s)|\) there and \(|d|<1\). Otherwise Rouché's theorem gives the same number of interior roots for the numerator and p, and one zero is removed by division by s. The value at one is divided by \(1+d>0\), so its **sign** is unchanged. We already proved \(p(1)>0\) at the strictly full biased roots via the determinant. For the final linear polynomial \(s+d\), this gives \(d>-1\), and it suffices to verify \(d<1\). This avoids trying to bound the slowest contraction uniformly away from one as copying error vanishes.

**Enclosure.** The [C++ verifier](../../experiments/steady_stability.cpp) checks bounds for these seven inequalities. Its inputs cover the full box \([0,1]\times[0,.02]\times[.479,1]\), including values of t below \(t_0\). Write each trial variable on a subbox as center plus slope times an independent coordinate in \([-1,1]\). Every intermediate scalar is enclosed in the form
\[
 [a_0+a_1x_1+a_2x_2+a_3x_3+e\eta]/10^{12},
 \qquad |\eta|\le 1,\quad e\ge0
\]
where the coefficients are integers. No assumption is made about dependence of successive remainders. Let \(D=10^{12}\), \(r_a=\sum_{i=1}^3 |a_i|+e_a\). Sums and negations are direct. In a product, retain constant and linear terms and charge
\[
 |a_0|e_b+|b_0|e_a+r_a r_b
\]
plus every absolute division remainder against the error budget before dividing upward by D. For a quotient by a form b with \(b_0>r_b\), choose \(q_0\) by truncating \(D a_0/b_0\), and \(q_i\) by truncating \((D a_i-q_0 b_i)/b_0\). The error \(e_q\) bounds the discrepancy in this linear guess by bounding \(a-bq\). Its numerator is
\[
 D e_a+|q_0| e_b+\sum_{i=1}^3|q_i|r_b
\]
plus the four absolute division remainders. Divide upward by \(b_0-r_b\). The enclosures preserve first-order cancellation across repeated uses of the three input variables. All stored forms have norm at most \(10^{16}\). Intermediate products use signed 128-bit integers. Each bound before division is below \(10^{34}\) by the norm guard and the number of terms. A failed positivity, size, or strict inequality check triggers subdivision. Any undecided finest box causes a nonzero exit.

The determinant expansion sums partial permutations and collects powers of s. The [Python verifier](../../experiments/steady_proof.py) checks all 49 derivative entries and eight coefficients at 36 selected rational triples against the independent general derivative and Newton identities. The point comparisons are diagnostics. Continuum coverage comes from the recursive enclosures.

- The [short proof](../../results/conventions/stability.csv) discards 3,521 subboxes by excluding zero from the interval for \(v^2(U+C V M_E d)-C^2\), a positive multiple of the full residual. Another 4,915 subboxes certify the seven tests.
- The [long proof](../../results/conventions/stability-all.csv) omits this exclusion. All 501,406 terminal subboxes certify the tests. The smallest enclosed gap for degrees 7 through 2 is greater than .026. The smallest gap for the final upper test is greater than .0000063. These gaps are **not** distances of the eigenvalues from the unit circle.
- Regenerate both from the repository root with **python -m experiments.steady_proof --all**. The optional compiler check **--sanitize** enables undefined-behavior instrumentation. For the individual scaled subbox endpoints, status and bounds, compile the C++ file with a C++17 compiler supporting 128-bit integers, then run the binary with argument **trace**, optionally adding **all**. Summaries use stdout and the expanded trace goes to stderr. Dividing bounds by the column **scale** recovers the unscaled inequalities.
