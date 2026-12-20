# Transfer without a common offset

[Design](../../research/design/F-formation.md) · [Census and signed moments](../../genesis/conventions.py) · [Persistence result](convention-life.md)

The activity on a site lasts exactly one round. State can carry over via **two** routes, a copying rule that can move and a mark that cannot. Both routes can of course be present together. A controller can read a useful mark left by an unrelated one. A mark is not duplicated by the reader or broadcast to the entire population. We study a particular symmetry of an already supplied technology, without assigning any intrinsic advantage to offset zero.

## One use

There are K sites. At each, independent of the others, an externally supplied stream \(X_t\) starts uniformly on \(\mathbb Z_d\) and has independent additive increments, zero with probability \(p\), otherwise uniform over the nonzero values. A controller has writing and reading offsets \(w,r\). Each active operation permutes the old mark M and new input X as
\[
 (M,X)\longmapsto (X+w,\ Y=X-M+r).
\]
The inverse obtains X from the first component and M by subtraction. The new mark stays at this site until next time. If inactive, the site presents a uniform independent mark at the next encounter. These blanks are external randomizations, never flagged to a reader. At initialization all marks are blank. For a valid mark \(M=X_{t-1}+k\), the probability \(m\) of a high symbol \(Y=0\) is \(p\) if \(r=k\), otherwise \((1-p)/(d-1)\). For a blank \(m=q=1/d\). Conditional on the census, the high indicators are independent with these probabilities. Only fresh increments and, on blanks, independent fresh masks enter. No absolute input values are used in the allocation.

Quench the working symbol from the uniform reference to high mass \(x>q\) with equal remaining probabilities. A contact of duration \(-\ln(1-R)\) replaces it with a thermal draw with probability \(R\), then quench back. Endpoints of R mean no relaxation and complete relaxation in the limit. As in [E3](partial.md), if its group changes, the signed work in thermal units is the log ratio of the two biases relative to reference. Set
\[
 L=\operatorname{logit}x-\operatorname{logit}q>0,\qquad
 P(W/L=1)=Rm(1-x),\quad P(W/L=-1)=R(1-m)x .
\]
The remaining probability yields zero. The first jump cannot cost more than L, and the minimum final work is \(-L\). One **external** unit L per active site therefore suffices to fund even a complete failure and leaves \(A=1+W/L\in\{0,1,2\}\) attempts each costing L. This model can only increase its expected attempt count via the supplied correlations. Independent increments uniform on all symbols or randomized marks give \(E[A]=1+R(q-x)<1\) for \(R>0\). A bypass discards the working symbol for no gain and makes one attempt, writing as usual.

Each attempt generates a viable ticket with probability \(\gamma\) independently. Each site with at least one ticket reserves exactly one there with probability \(\lambda\). Match the other tickets to free sites uniformly without replacement until one side runs out. A pooled ticket might land on its own source. Each seated ticket copies both offsets of its source, independently changing each to a uniformly chosen different offset with probability \(\mu\). The new controller finds the mark at its **destination**. Marking takes place regardless of whether a ticket is produced. No other generation occurs. The census is measured before the round, indexed by previous completed rounds t. The empty census is absorbing. For \(0<\gamma<1\), every finite system empties almost surely since every round has a conditional probability at least \((1-\gamma)^{2K}\) of producing no tickets.

This is a work ledger at the operating interface. It excludes costs for the renewal machinery, thermalization after discarding a symbol, delivery, timing, preparing correlations, filling free sites and handling copies. Different x or d changes the size of an external unit. There is no conservation claim for a closed world and no explanation of how such a substrate would originate.

## Exact reduction and fluid map

Index the census **per unit of capacity** by \(z_{wrk}\), \(k\) the old writer offset or a blank. Denote its mass by \(n\). Let \(U_{wr,ij}\) give the copy probabilities. For each state, conditional expectations of all viable, local reserved, and remaining pooled tickets per operation are
\[
 a=\gamma[1+R(m-x)],\qquad h=\lambda[a-\gamma^2 Rm(1-x)],\qquad e=a-h .
\]
Indeed \(a-P(\text{two viable})=P(\text{at least one})\). In the sums below each state uses its own a, h and e. Define
\[
 B_{ij\ell}=\sum_{wrk} z_{wrk} h U_{wr,ij}\,\mathbf 1_{w=\ell},
 \qquad P_{ij}=\sum_{wrk} z_{wrk}e U_{wr,ij},
\]
\[
 V_\ell=\sum_{wrk}z_{wrk}(1-h)\mathbf 1_{w=\ell}\quad(\ell\ne *),
 \qquad V_*=1-n .
\]
Writing \(S=\sum P,\ H=\sum B,\ V=\sum V_\ell=1-H\), the one-round deterministic update is
\[
 F_{ij\ell}(z)=B_{ij\ell}+P_{ij} V_\ell/\max(S,V) . \tag{1}
\]
A zero denominator gives zero pooled contribution. Summing yields \(\min(1,\sum za)\).

Mutate tickets before assignment, which is distributionally equivalent since allocation ignores offsets. Realized B, P and free-place counts are sums of independent bounded outcomes across sites. Given these, the conditional expected pooled assignments are the second term of (1) with the **realized** counts inserted and total units handled consistently. To see this, pad the short side with dummies, permute uniformly and match in order. Individual cell counts have hypergeometric marginals. This argument does not replace a random ratio by the ratio of expectations at finite K.

With fixed d, for all censuses and fixed \(\epsilon>0\), the probability of a one-step error above \(\epsilon\) in any given fraction is at most \(C_\epsilon\exp(-c_\epsilon K)\). Apply Hoeffding bounds to the site totals, continuity on a compact set to (1) (the pooled term is bounded by \(\min(S,V)\)), then the sampling-without-replacement bound to the matching. This also gives exponential concentration around a deterministic history for **each fixed finite horizon** from iid founders or converging fixed counts. The constants need not be uniform as the horizon grows. A finite census simulator must retain the dependence of viable and reserved counts in each class.

## Binary reduction by symmetry

Represent the offsets by signs \(w,r,k=\pm1\) and set \(k=0\) on blanks. Use \(\langle y\rangle=\sum z_{wrk}y\) without conditioning on activity. Define
\[
 (n,T,D,F)=\langle(1,rk,wr,wk)\rangle,\qquad
 (W,J,U_3,K_1)=\langle(w,r,wrk,k)\rangle .
\]
Here the letter F denotes a moment, W a signed mass and \(K_1\) a mark mass. They are distinct from the update function, work, and capacity. Flipping all three signs negates the second set while preserving the first. All eight moments update without needing the other coordinates of the twelve-state census. Write \(v=1-2\mu\),
\[
 a=\gamma[1+R(1/2-x)],\quad b=\gamma R(p-1/2),\quad
 h=\lambda[a-\gamma^2 R(1-x)/2],\quad j=\lambda b[1-\gamma(1-x)] .
\]
The viable and reserved means are now \(a+b\,rk\) and \(h+j\,rk\). Let \(m=a-h,\ l=b-j,\ H=hn+jT,\ S=mn+lT\) and \(c=\min(1,(1-H)/S)\), taking \(c=1\) if S is zero. Put \(A=h+cm,\ B=j+cl\) and
\[
 y=\frac{(1-h)W-jU_3}{1-H}.
\]
This last expression is the mean sign in unreserved places, counting blanks. Take it as zero when all places are reserved. Each copied sign contributes a factor of v in expectation. A reserved copy gets its old writer's sign as k, so that \(k\,w=1\) using the **old** w. Pooled copies see the average y independently in the fluid limit. Thus (1) gives
\[
\begin{aligned}
 n'&=An+BT, & T'&=v[hD+jF+cy(mJ+lK_1)],\\
 D'&=v^2(AD+BF), & F'&=v[H+cy(mW+lU_3)],\\
 W'&=v(AW+BU_3), & J'&=v(AJ+BK_1),\\
 U_3'&=v^2[hJ+jK_1+cy(mD+lF)],&
 K_1'&=hW+jU_3+cyS .
\end{aligned} \tag{2}
\]
The independent-pair excess over chance of matching the reading offset to a previous writer is half the product of the two corresponding conditional sign means. It can vanish while \(T>0\). In a symmetric history the odd moments remain zero, and all positive T in the next round comes from reserved assignments. If there is no reservation and the initial offsets are symmetric, \(T=0\) throughout and \(n_t=a^t\) starting full. This is a statement about the symmetric limit only.

### Persistence of perfectly balanced mixtures

Assume \(1/2<x<p<1,\ 0<R,\gamma<1,\ 0<\mu<1/2,\ 0<\lambda\le1\). At any fixed c the even restriction of (2) is a primitive nonnegative matrix
\[
 E(c)=\begin{pmatrix}
 A&B&0&0\\
 0&0&vh&vj\\
 0&0&v^2A&v^2B\\
 vh&vj&0&0
 \end{pmatrix}.
\]
Its Perron root increases strictly in c. Put \(\rho=\rho(E(1))\). The unconstrained linear step at \(c=1\) applies until the first capacity cut. Starting with iid fair signs facing blanks in the fluid limit gives \((1,0,0,0)\). When \(\rho\le1\), this vector is componentwise bounded above by the Perron vector with \(n=1\). Hence every uncut iterate has \(n_t\le\rho^t\), no cut is needed, and
\(n_t\sim c_0\rho^t\) with \(c_0>0\). At equality a nonzero plateau remains. When \(\rho>1\), the history must reach full capacity infinitely often. Otherwise eventually iterating \(E(1)\) would violate capacity. There is a unique balanced **moment** fixed point with full occupancy in this case, obtained by choosing \(c\in(0,1)\) to give root one. Indeed \(E(0)\) has root below one. Its action is reservation alone, with a uniformly positive probability of no reservation, and the four even moments come from a linear projection of that positive population operator. Equivalently, powers acting on the initial vector have n decaying at least geometrically, and primitivity gives the conclusion. Iterating the positive linear map with this fixed pool acceptance probability c on the initial balanced census, then normalizing, realizes a nonnegative census eigenvector for the unit root. Its first mass equation ensures that the accepted fraction is exactly the one in (1). This argument does not assume convergence of all capped histories to that point.

Set \(h_1=h/\lambda,\ j_1=j/\lambda,\ t=(1-a)/b,\ d_0=v^2 b/(1-v^2a)\). Solving \(E(1)(1,T,D,F)^\top=(1,T,D,F)^\top\) gives \(T=t,\ D=d_0F,\ F=v\lambda(h_1+j_1t)\). The unit-root boundary is
\[
 \boxed{\lambda_*=
 \sqrt{\frac{t}{v^2(h_1+j_1t)(h_1d_0+j_1)}}}. \tag{3}
\]
All entries are positive. Strict Perron monotonicity in \(\lambda\) for \(E(1)\) gives the direction of the inequality, also when the algebraic boundary lies beyond 1. The same \(\rho\) is the dilute growth factor for **arbitrary** binary configurations. For the process that sends all pooled tickets to blanks without truncation the matrix over the twelve types is positive when \(0<\lambda<1\) only after accounting for accessibility. In fact every type can reach a blank with arbitrary daughter signs, then a reserved site with either old sign, so a finite power is positive. Its Perron vector is invariant under the sign flip by uniqueness, and the projected trajectory from a fair start has growth \(\rho\). This proves equality of roots even though the two matrices have different dimensions.

At the illustrative settings \(p=.95,\ x=.65,\ R=.8,\ \gamma=.95,\ \mu=.003\), (3) gives .6073238275. At \(\lambda=.60\), \(\rho\) is approximately .9980246003. These are rates for a specified rule. (3) is **not** a critical point for finite-system survival or for the evolution of a common convention.

### Growing imbalance

The four odd equations in (2), evaluated at the even trajectory, give its transverse derivative. Odd terms enter the evolution of the even part only in pairs. Hence the derivative can amplify tiny initial differences for many rounds before affecting n. In a saturated symmetric state \(K_1'=W\). At low density an individual pooled copy is unlikely to land on a marked place at all, so that this feedback weakens. Evaluating the derivative only at the empty state misses the transient. Full trajectories and finite sampling must be considered separately. See the [lifetime theorem](convention-life.md).
