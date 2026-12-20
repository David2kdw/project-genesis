# Exact finite storage control under a work constraint

[E2 plan](../../research/design/E-control.md) · [E1 comparison class](reserve.md) · [Numerical checks](../../results/control/README.md)

This is a survival benchmark. A high score need imply neither biological fitness nor selection for high mean work. Continued operation costs \(h>0\) each cycle. Starting at the upper limit \(H\), stop the first time the reserve after a cycle would be **strictly** negative. Count that cycle. As in E1, the next innovation has fixed conditional law \(P_i>0\) and \(u_i=1/d\). A causal work kernel commits before observing that innovation, subject to
\[
 \sum_i u_i E[T\mid i]\le1,\qquad T=\exp W\ge0.
\]
A zero \(T\) here means a formal work of \(-\infty\). We first relax the debt limit and then construct competitors with bounded debits.

## A continuous Bellman equation

Use \(x=e^r,A=e^H,c=e^{-h},\lambda=dc\). At store \(x\in[1,A]\), each outcome would next have stock \(c x T\), capped at \(A\) and set to 0 if below 1. Let \(V(x)\) be the supremum of expected duration from \(x\). Extend it between death and zero usable reserve by \(V(y)=yV(1)\) on \([0,1]\). This segment represents a lottery paying 1 or 0. Only \(x\ge1\) is physically active.

For fixed \(A\) every policy has a geometric block tail, uniformly in starting stock and history. Indeed \(\Pr_P(T\le e^{h/2})\ge d\min_iP_i(1-e^{-h/2})>0\) by the uniform moment bound. A block of \(\lfloor2H/h\rfloor+1\) consecutive such events forces failure. The finite-horizon optimal values converge uniformly and the infinite value is finite even for arbitrary causal choices.

**Claim.** The extended value is continuous, nondecreasing and concave, and on \([1,A]\)
\[
 V(x)=1+\max_{0\le y_i\le A,\ \sum_i y_i\le\lambda x}
          \sum_i P_i V(y_i). \tag{1}
\]
A maximizing allocation is feasible. Use \(T=y_i/(cx)\) if \(y_i\ge1\), otherwise use \(T=1/(cx)\) with probability \(y_i\) and 0 on the remaining branch.

**Proof.** Start the finite-horizon recursion with value 0. Given the induction properties, the conditional continuation of any kernel on innovation \(i\) is bounded by its value at the mean next stock by Jensen. Capping and killing reduce the stock cost. Conversely realize any allocation by the specified lottery. The maximum in (1) is continuous, nondecreasing and concave for all \(0\le x\le A\) by compactness, scaling and mixing allocations. It vanishes at zero. Its right derivative at 1 is therefore at most its value there. Adding 1 and joining to 0 by a line on the left preserves concavity. Induct, then use uniform convergence. A maximizing rule achieves the value by iterating (1) until death, since the bounded continuation vanishes in expectation. The same verification gives uniqueness among bounded solutions with this lottery extension. Greedy allocation of ordered marginal returns below gives a measurable maximizing rule. ∎

Write \(F=V/V(1)\). Its nonincreasing derivative \(S\), defined up to null sets, is 1 below 1 and at most \(1-1/V(1)<1\) above 1. Put \(G(x)=\max\sum_iP_iF(y_i)\) under the constraint in (1), for \(0\le x\le A\). Then
\[
 V(1)=\frac1{1-G(1)},\qquad F'(x)=G'(x)\quad (1<x<A\text{ a.e.}).
 \tag{2}
\]
Define \(a_i=\lambda P_i\). The derivative of \(G\) consists of the decreasing rearrangement of \(a_i S(y)\) with each length \(dy\) counted as \(dy/\lambda\), truncated to length \(A\). To see this, write each return as an integral of its marginal returns. Selecting the largest \(\lambda x\) units is optimal, and can be done using prefixes because each individual curve is nonincreasing. Break ties in a fixed order. The combined available length is \(dA/\lambda>A\).

For \(z>0\) set \(L(z)=|\{y\in[0,A]:S(y)\ge z\}|\). The slope on the first unit is pinned to one. The rest coincides almost everywhere with the sorted slopes on \((1,A)\). Thus
\[
 L(z)=
 \begin{cases}
 0 & z>1,\\
 \max\{1,\min\{A,\lambda^{-1}\sum_i L(z/a_i)\}\} & 0<z\le1 .
 \end{cases} \tag{3}
\]
Both truncations matter. If too few sorted slopes exceed a threshold, the first unit still contributes its full length. At every \(z\le1\) the same equation holds with strict superlevel lengths by taking a limit from above, except at \(z=1\) where the strict length is zero. The zero-slope set has measure zero. Indeed as \(z\downarrow0\), the nonzero length must equal its own clipping after multiplication by \(1/c>1\), hence is \(A\). Since the unclipped expression tends to \(A/c>A\), in fact the slope is bounded away from zero at finite capacity.

## Binary lattice, exact throughout the continuous interval

Suppose \(R>1,\ k\ge2\) integer for the loss size, and \(\lambda=R+R^{-k}<2\). Use \(p=P_+=R/\lambda\), \(P_-=1-p\), \(h=\ln(2/\lambda)>0\). Thus \(a_+=R,\ a_-=R^{-k}\). The mean-optimal setting \(q=P\) gives steps \(+1,-k\) in units of \(\log R\). The capacity need not be integral in these units.

For every \(\zeta\in(R^{-1},1]\), set \(L_j=L(\zeta R^{-j})\). Equation (3) gives
\[
 L_j=0\ (j<0),\qquad
 L_j=\left[(L_{j+1}+L_{j-k})/\lambda\right]_{1}^{A}\quad (j\ge0).
 \tag{4}
\]
Here brackets clip to the indicated interval. The solution is independent of \(\zeta\). For any two solutions divide their absolute difference at \(j\) by \(R^j\). These numbers tend to zero and are zero for negative indices. Each is bounded by the convex combination of its forward and backward neighbors with weights \(p,1-p\), by nonexpansion of clipping. A strictly positive maximum would propagate forward forever, which is impossible. Existence was supplied by (1). Consequently \(S=R^{-j}\) on intervals of length \(L_j-L_{j-1}\), including \(L_0=1\). The sequence reaches \(A\) after finitely many indices by the argument following (3).

Conversely, for audit purposes put \(C_{-2}=0,\ C_j=(L_{j+1}+L_{j-k})/\lambda\) for \(j\ge-1\). Then \(S_G=G'\) equals \(R^{-j}\) on \((C_{j-1},C_j)\) up to \(A\). Therefore
\[
 G(1)=\sum_{j\ge-1}R^{-j}[\min(1,C_j)-\min(1,C_{j-1})],\qquad
 V(A)=\frac{\sum_{j\ge0}R^{-j}(L_j-L_{j-1})}{1-G(1)}.
 \tag{5}
\]
For \(x\in[1,A]\) find \(j\) with \(C_{j-1}\le x\le C_j\). Choose \(y_+\in[L_j,L_{j+1}],\ y_-\in[L_{j-k-1},L_{j-k}]\) summing to \(\lambda x\). The code gives the first branch priority on a tie. Different ties can realize the same duration with different histories. An exact check can also maximize (1) directly at each breakpoint of \(F\) and \(G\) by testing all allocations putting at least one variable at a kink. Agreement there and affinity between adjacent breakpoints certify the whole interval.

### Constructive solution

If \(A=1\), all \(L_j=1\) for \(j\ge0\). Otherwise write \(m\) for the last index at 1 and \(n\) for the first at \(A\). Then \(0\le m<k\), because at \(m\ge k\) the right side of (4) would be strictly larger than one. Given \(m,n\), put \(L_{m+1}=z\) and propagate
\[
 L_{j+1}=\lambda L_j-L_{j-k}\qquad(m+1\le j<n).
\]
These are affine in \(z\) with positive coefficients of \(z\). Those coefficients divided by \(R^j\) increase from zero, since the harmonic identity with weights \(p,1-p\) gives the next value by extrapolation. Solve \(L_n=A\), then check (4), range and monotonicity exactly. Enumerating \(n=1,2,\ldots\) and the possible \(m<n\) terminates. For rational \(R,A\) all these operations can be done in integers and rationals, including cancellation at huge lifetimes where ordinary floating point would round \(G(1)\) to one.

## A fixed debit budget can approximate the relaxed optimum

This bound does not require binary or lattice innovations. Assume \(b=\max_i a_i>1\), so \(\lambda>1\). Choose any integer \(m\) with \(b^m>1/\min_i a_i\), for example \(m=k+1\) in (4). Let \(V^{B}\) be the supremum subject also to \(W\ge-B\) on every branch. With
\[
 \epsilon=e^{-B}\le \min\{1/2,1/(c\lambda^m)\}
\]
we have **uniformly over \(H\)**, starting full,
\[
 1-\frac{\epsilon}{d\min_iP_i(1-\epsilon)}
 \ \le\ \frac{V^B(A)}{V(A)}\ \le 1. \tag{6}
\]
The extra cushion to pay the worst net loss is \(B+h\). The bound concerns final work per cycle. An implementation must check intermediate deficits as well.

**Proof.** First use the maximizing sorted allocation in (1). Every *positive realized* return satisfies \(T\ge1/(c\lambda^m)\). For \(A=1\) this is immediate. Otherwise select the marginal threshold \(z\) in the sorted list at length \(x\), taking the right derivative at 1 and left derivative at \(A\). It lies in \((0,1)\) by (2). We have \(x\le L(z)\) by (3) and every allocation \(y_i\) includes all marginal units strictly better than this threshold. Thus \(y_i\ge|\{S>z/a_i\}|\). Equation (3) applied at \(bz\le1\) gives \(L(z)\le\lambda L(bz)\) using the branch with factor \(b\), including when clipped at \(A\). For \(bz>1\) and \(z\le1\) we have \(L(z)\le L(1/b)\le\lambda L(1)=\lambda\). Hence
\[
 x\le\lambda^m\max\{1,L(b^m z)\}\le\lambda^m\max\{1,y_i\}.
\]
The final inequality uses \(b^m z>z/a_i\). On a successful branch the realized stock is \(\max\{1,y_i\}\), proving the assertion.

At the given history let \(d_0\) be the probability of zero return under a uniform innovation, including the allocation lottery. Replacing zeros by \(\epsilon\) costs \(\epsilon d_0\) in uniform mean. With independent probability
\[
 \gamma=\frac{\epsilon d_0}{1-\epsilon+\epsilon d_0}
\]
instead force the return \(\epsilon\) regardless of input. The resulting mean is at most one. Couple to the relaxed process until its death or the first forced return. Each force can lose at most \(V(A)\) in conditional expected continuation, even if we abandon the bounded process at that point. Raising a zero cannot shorten the path. In the original process the conditional death probability is at least \(d\min_i P_i\,d_0\). Its expected sum up through the last attempted cycle is one. The probability of at least one force before or on that cycle is therefore bounded by \(\epsilon/[d\min_iP_i(1-\epsilon)]\) by a union bound. This proves (6). ∎

A fixed forcing probability every cycle would give a weak bound when duration is large. Charging only at histories with positive death risk avoids accumulating a cost over the long stretches of safe operation.

### Physical interpretation and equal energy accounting

Under the relaxed optimum the uniform mean equals one since the marginal returns are positive and \(c<1\). The bounded construction preserves equality. For rational probabilities at any given history one ideal realization of such a kernel uses a uniform ancillary variable with sufficiently many states. Split the work choices conditional on \(i\) among those equally likely states. The quench target has weights \(u_i T_{ij}/D\) on pairs \((i,j)\), with \(D\) equally likely auxiliary states. These weights sum to one. Return quasistatically to degeneracy as in E1. The auxiliary, initially in equilibrium and independent, ends in equilibrium in this idealization. A monotone return along the straight segment in probability space keeps the worst **total intermediate** loss bounded as well at the level of net quasistatic work, but finite fluctuating steps need a separate budget. Reading the reserve, knowing the conditional probabilities, preparing this protocol, arbitrary precision and feedback costs have been omitted. A single fixed finite ancillary alphabet is not guaranteed over all histories. Equation (6) is a bound within the work class. It does not prove that a passive finite machine realizes the control law.

To compare at total energy \(U\), the construction allows usable \(H=U-h-B\ge0\). The mean-optimal fixed quench needs only \(h-\log(d\min_iP_i)\) in worst-case debit for the ideal cycle, which equals \(k\log R\) in (4). Its corresponding usable stock can be larger. A comparison at equal \(H\) grants extra resources to the bounded competitor with the larger debit. An upper bound at equal \(U\) even allows all \(U\) to be usable and unlimited terminal debt. That generous upper bound and a guaranteed duration at a reduced \(H\) can leave a very wide interval.
