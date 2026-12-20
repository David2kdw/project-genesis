# The allocation rule changes which states can persist

[F4 design](../../research/design/F-forks.md) · [Matched tickets](maintenance.md) · [Exact coefficients](../../experiments/offer_proof.py) · [Finite forks](../../results/handoff/README.md)

Keep the external stream, local thermodynamic operation, copying errors, viability, number of positions and reservation decisions as before. Replace the coordinated pairing of spare tickets to free positions with **independent offers**. Each spare draws one unreserved position uniformly. A position accepts one of its offers uniformly if there are any, and the others are lost. A sender gets no retry. Two viable tickets from the same operation are distinct.

Let K denote capacity. Given M unreserved positions and J spare tickets, the expected number of positions covered is \(M[1-(1-1/M)^J]\) for \(M>0\). Conditional on the number covered, the winning set of tickets, the set covered and the bijection between them are uniform by independent exchangeability of ticket and destination labels. This gives an exact count simulator. Draw the number of covered positions, sample winning tickets without replacement, and pair them uniformly to vacant places. For \(M=0\) discard every spare.

In the large-system limit write n for active mass and let \(H,N\) be the reservation and spare rates **per active operation**. Using the notation of the matched model,
\[
 H=h+jt,\quad N=m+lt,\quad t=E[rk\mid\text{active}],\quad
 q=\frac{n N}{1-nH},\qquad c(q)=\frac{1-e^{-q}}{q},\quad c(0)=1 .
\]
Replace the acceptance c in the signed moment map (2) in [the model](conventions.md) by this function. The census map similarly accepts fraction c of the tickets and spreads them in proportion to free places. The new mass is \(n'=n[H+c(q)N]\). The fixed-horizon law of large numbers follows by the previous conditioning argument. Given numbers of tickets and places, changing one target changes coverage by at most one, yielding exponential concentration on the K scale by bounded differences.

## Global transition in the deterministic limit

Fix the binary F1 parameters with \(0<\mu\le.02\) and \(0\le\lambda\le1\). Write \(\lambda_b\) for the threshold in (3) of [the binary model](conventions.md), and \(\rho\) for the Perron growth factor in the dilute system. **For every nonempty initial census**, as the number i of renewals goes to infinity,

| Reservation | Occupation under independent offers |
|---|---|
| \(\lambda<\lambda_b\) | \(n_i\sim C\rho^i\), with \(C>0,\rho<1\) |
| \(\lambda=\lambda_b\) | \(i n_i\to 1/B_2\), with \(B_2>0\) computed below |
| \(\lambda>\lambda_b\) | \(\liminf_i n_i>0\) |

In particular, the interval allowing a locally attracting full biased pair below \(\lambda_b\) under matching **disappears**. For example, at .003 copying error the value .60 is well above the matched threshold .013999, yet all fluid trajectories decay under independent offers. The threshold for perfectly balanced dilute growth has not moved. At the threshold the approach to zero can be very slow. Nothing here asserts that a finite system survives indefinitely or that a persistent system must develop a shared sign.

The result extends to any deterministic rule using the same moment map with positive acceptance c that is a continuous function of load q and satisfies
\[
 \frac{1}{1+q}\le c(q)\le\frac{1}{1+q/2},\qquad
 c(q)=1-\kappa q+o(q)\quad(q\downarrow0). \tag{1}
\]
The expansion is needed only for the critical constant. In particular \(1/2\le\kappa\le1\). Independent offers satisfy (1) with \(\kappa=1/2\). For the lower bound use \(e^q\ge1+q\). For the upper bound use \(e^{-q}\ge(2-q)/(2+q)\), immediate for \(q\ge2\), otherwise obtained from \(\log((2+q)/(2-q))\ge q\). A full matching violates the upper bound at every small positive q. This is a condition on a **given** allocation service, not a theorem that such a service arises spontaneously.

## Proof of decay through the threshold

### A score that changes with the allocation service

Take \(a,b,h_1,j_1,v\) as in [maintenance](maintenance.md). Define
\[
 s=(1-a)/h_1,\quad \alpha=b+s j_1,\quad g=1-v^2 a,\quad
 W=v^2 b h_1+g j_1,\quad R=v\lambda_b=\sqrt{s g/(\alpha W)} .
\]
The symbol R in this proof abbreviates a product, distinct from the thermal contact probability. Set
\[
 \beta=\alpha R h_1/g=s h_1/(RW),\qquad
 \delta=s/R,\qquad\theta=\lambda/\lambda_b\in[0,1].
\]
For the sign products \(x=wr,\ y=rk\), take \(y=0\) for blanks. Give a type the score
\[
 p(x,y)=1+\alpha y+\theta x(\beta+\delta y).
\]
Let \(P=E[p\mid\text{active}]\). The score per capacity \(L=nP\) is linear in the census. At \(\theta=1\) it is the positive left Perron functional of the dilute column map. The constants satisfy
\[
 R_0+5.6\mu < R < R_0+6.2\mu,\qquad
 R_0=s/\alpha,\quad \delta<\alpha,\quad
 (1-\alpha)(R_0+5.6\mu)W>s(h_1-W).
 \tag{2}
\]
For an exact verification square the first two bounds on R using \(R^2 W=s g/\alpha\). Divide out \(\mu\) from the two resulting differences and from the last inequality's difference. All three polynomials have strictly positive degree-three Bernstein coefficients on \([0,.02]\), as checked in [the auxiliary table](../../results/handoff/auxiliary.csv). The inequality \(\delta<\alpha\) follows immediately. Since \(h_1>W\), one also has \(\beta>\delta\). Hence p is positive. Its worst case is \(\theta=1,x=y=-1\), where strict positivity follows from (2).

Write \(H_y=\lambda(h_1+j_1 y)\) and \(N_y=a+by-H_y\). When every spare goes to a blank and none are lost, a type's expected total score after a single renewal is
\[
 (a+by)(1+v^2\theta\beta x) + vH_y(\alpha x+\theta\delta)
 =p(x,y)-s(1-\theta^2)(h_1+j_1 y).
\]
For a reserved child, its mark is the old writer's sign. Thus the contribution to the y term before copying is x and to the xy term is 1. Substitution proves the displayed identity and the Perron claim. A score held fixed at its critical value would not have given the same sign of the deficit on all types.

### The effect of finite density

Write \(D=s(1-\theta^2)(h_1+j_1t)\), and denote the mean mark available to the pool by \(\bar k\). Its absolute value is at most \(n(1-H)/(1-nH)\). Use conditional averages over the active types for the rest of the proof. Relative to the dilute map the exact difference gives
\[
 L'-L=-nD-n(1-c) E[N_y(1+v^2\theta\beta x)]
            +n c v\bar k E[N_y(\alpha r+\theta\delta w)] .
\]
In this formula w and r are the individual signs. Use \(1-c\ge c q/2\), \(1+v^2\theta\beta x>0\), and \(|\alpha r+\theta\delta w|=\alpha+\theta\delta x\) to get
\[
 L'-L\le -nD+\frac{n^2 c}{1-nH}\mathcal B,\qquad
 \mathcal B=E\left[N_y\left(v(\alpha+\theta\delta x)(1-H)-
                   (1+v^2\theta\beta x)\frac{N}{2}\right)\right].
 \tag{3}
\]
The correction in (3) need not be negative. In particular, the small proportion of successful users on an unfavorable substrate can acquire a compositional advantage as density falls.

The remaining inequality is a uniform polynomial bound with \(k_*=.23\),
\[
 \mathcal B < e\,[D+k_*(1-a-bt)P],
 \qquad e\in\{1,\ 1-H,\ 1+N-H\}. \tag{4}
\]
We give the finite verification below. By affinity (4) holds on the convex hull of the three values of e. By (1) this contains \((1-nH)/c\), which lies in \([1-nH,1+n(N-H)]\). Insert this e in (3), use \(D\ge0\) and \(n'\le n(a+bt)\), obtaining
\[
 L'-L<-n(1-n)D+k_*n^2(1-a-bt)P\le k_*(n-n')L .
\]
Consequently the positive function
\[
 \mathcal V=e^{k_* n} L
\]
strictly decreases wherever \(n>0\), by \(1+z\le e^z\). It is comparable to n. Continuity on the compact census simplex implies \(n_i\to0\). Otherwise a limit point with positive value would have to preserve that value in the next round. This handles arbitrary initial sign associations, including inconsistent settings and valid initial marks. The numerical choice .23 is a proof device, obtained by trying coefficients for which the one-step inequalities appeared feasible. It is not an inferred physical constant.

### Verification of (4)

For fixed t each side of (4) depends linearly on the fractions with given x and y and each integrand is affine in y at given x. Replace a blank by equal abstract fractions at \(y=1,-1\) keeping x unchanged. Both the mean t and the inequalities are preserved. Put \(Y=(1+t)/2\). It suffices to test all four choices of \(x_+,x_-\in\{\pm1\}\), with probabilities Y and \(1-Y\) for the two y values and deterministic x conditional on y.

For each choice and each e, multiply the difference of right and left sides of (4) by \(W R v^2>0\), using \(R W\beta=s h_1\) and \(R\delta=s\). The result is polynomial, of degree at most three in R. Multiply by W again and use \(R^2 W=s g/\alpha\) to reduce to an affine polynomial in R. By (2) check only its two endpoint values \(R_0+5.6\mu,\ R_0+6.2\mu\). Expand each in the tensor Bernstein basis of degree (8,3,10) in \(50\mu,\theta,Y\) on the unit cube. The [exact calculation](../../experiments/offer_proof.py) checks 9,504 rational coefficients. They are all nonnegative, and every coefficient with positive first index is strictly positive. Since \(\mu>0\), each polynomial is strictly positive. The [bounds](../../results/handoff/margins.csv) include the 78 zero coefficients at first index zero, outside the claimed positive-error conclusion. Degree elevation in Y prevents a few negative coefficients at the natural degree, without changing the polynomial it represents.

The proof can be rerun from the repository root with **python -m experiments.offer_proof**. All comparisons use rational arithmetic. The decimals in the table are for reading.

## Rates and the other side

With positive reservation the dilute operator M on column censuses is primitive, including at \(\lambda=1\) since all types have positive probability of two tickets. Marks and offsets all have positive paths in two steps. Around zero,
\[
 z'=M z+O(n^2).
\]
For \(\lambda<\lambda_b\) convergence to zero gives eventually geometric descent of the positive left Perron projection, whose ratios are \(\rho+O(n)\). The scaled projection thus has a positive finite limit by the summable error argument. The complementary components divided by \(\rho^i\) vanish by the primitive spectral gap. At \(\lambda=0\) the mixing proof of [equation (1)](maintenance.md) applies, with the additional factor \(1+O(n_i)\) in successive density ratios. These errors are also summable because the uncut limiting rate is \(a<1\) and \(c\le1\).

For \(\lambda>\lambda_b\), the same Perron projection grows uniformly by a factor exceeding one when sufficiently small. On the compact complement the next projection has a strictly positive minimum. Every nonempty trajectory thus has strictly positive limit inferior. This leaves open whether a persistent trajectory converges, oscillates or changes signs recurrently.

At equality \(L\) is the dilute Perron projection and \(n_i\to0\). Normalize by L. Then \(z'/L'=M(z/L)+O(n)\) and \(z/L\) stays bounded in the positive cone intersected by the unit projection plane. Its distance to the unique normalized Perron vector tends to zero since the restriction to zero projection is stable. In particular \(z/n\to\pi\), the balanced Perron vector of mass one. Thus \(\bar k=o(n)\) by sign symmetry and \(E[N_y(\alpha r+\delta w)]=o(1)\). Let
\[
 t_0=(1-a)/b,\quad f_0=v(h+jt_0),\quad d_0=v^2 b f_0/(1-v^2 a),\quad
 N_0=m+lt_0,\quad P_0=1+\alpha t_0+\beta d_0+\delta f_0 .
\]
The exact difference preceding (3) gives
\[
 L'-L=-\kappa n^2 N_0[N_0+v^2\beta(m d_0+l f_0)]+o(n^2).
\]
Using \(L/n\to P_0\), the increments of \(1/L\) tend to \(B_2/P_0\), with
\[
 B_2=\frac{\kappa N_0 [N_0+v^2\beta(m d_0+l f_0)]}{P_0}.
\]
Summing shows \(i n_i\to 1/B_2\). This rate is for the fluid limit taken **before** the long-time limit.
