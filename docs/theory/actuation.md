# Is an extra fluctuating degree of freedom necessary?

[E2c design](../../research/design/E-random.md) · [Settled energy model](settled.md) · [Computations](../../results/control/README.md)

Keep all costs funded. Use the notation and binary assumptions of E2b. A **deterministic** response chooses a pair of factors before seeing the innovation and realizes exactly the selected component for that innovation. It may adapt to the current store. No extra conditional work lottery is used. An ideal quench on the two-state medium suffices, allowing discarded work if the uniform budget is slack. A finite number of reachable stock levels is a separate constraint. The thermal bath, external clock and control remain idealizations in every case.

## Three different results

1. Some small stores require an extra work lottery to attain the unrestricted optimum even on the first operation.
2. For **all sufficiently large stores** at any fixed \(R,k\) in E2b, a deterministic rule attains the exact optimum starting full. It can avoid the states at which an extra lottery would be useful.
3. At rational \(R\), for the usual capacity series \(A=R^N,\ N\ge1\), **no** deterministic controller with a finite set of reachable stock levels can attain that optimum when active. One can nevertheless approach it with finite precision in the regime of result 2. Alternatively one can attain it with finite stock levels and an auxiliary alphabet bounded independently of \(N\), at the cost of potentially very many stock levels.

These are mathematical distinctions about exactness and feedback. They do not show an evolutionary need for stochasticity or arbitrarily precise sensing.

### At small capacities

Write \(a\) for the first contact of the envelope with actual duration and \(K_j\) for its marginal endpoints. When \(n=k\), the optimum from full allocates \(A\) to \(+\) and \(y=(\lambda-1)A\in(1,K_0]\) to \(-\). This allocation of *means* is unique. The worst marginal of the \(+\) branch is \(p s R^{-k} > (1-p)s\), the best marginal of the other branch. If \(y<a\), a deterministic return at \(y\) gives strictly less than its upper envelope. Every other allocation is already suboptimal for the envelope. Compactness and upper semicontinuity imply a strictly positive loss even allowing an unrestricted future. If \(n=0\), the same argument uses the unique assignment \((\lambda A-1,1)\) with \(a=A\). It needs a lottery for \(x_0<A<A_0\). At \(A=x_0\) one operation is all that can be paid for, and at \(A=A_0\) full retention is possible on \(+\). For \(n>k\) both optimal full means are points of contact, but future decisions still matter. Direct maximization with the true continuation value, testing the kinks and jump on either branch, computes the sharp first-operation upper bound in every case.

### A sufficient condition from every contact point

Write \(\Delta_j=K_j-K_{j-1}\) for \(0\le j\le n\). For \(1\le j<n\), if \(x\in[K_{j-1},K_j]\), optimal means can use any
\[
 y_+\in[K_j,K_{j+1}],\qquad y_-\in[K_{j-k-1},K_{j-k}],\qquad y_++y_-=\lambda x .
 \tag{1}
\]
For \(j=n>0\) take \(K_{n+1}=A\). On \([a,K_0]\) use \((\lambda x-1,1)\) when \(n>0\). These claims follow by sorting the marginal slopes as in E2b. Only segment \(j=k\) can require a nonterminal mean between 1 and \(a\) on the low branch. If \(n>k\) and
\[
 \Delta_{k+1}\ge a-1,
\]
that gap can be avoided throughout segment \(k\). The admissible sums from \(y_-=1\) and \(y_-\in[a,K_0]\) form overlapping intervals. The code first tries 1, then \(a\) if the usual high-first allocation would land inside the gap. All realized stocks are then terminal or at contact, where the chosen means give the true expected value.

### A different sufficient condition from full

Suppose \(k\le J\le n-k\) and
\[
 \Delta_{j+1}\ge\Delta_{j-k},\qquad J\le j\le J+k-1 . \tag{2}
\]
Use just the high interval \([K_{J-1},A]\), all lower endpoints, and termination. At a lower endpoint (4) of E2b gives an optimal deterministic transition to other endpoints. On a segment with \(j\ge J+k\) both means in (1) are already in the high interval. On the remaining segments use only the two endpoints of the \(y_-\) interval. Their feasible sums with \(y_+\) overlap by (2), covering the required interval. Thus this set is closed under a deterministic maximizing rule. Iterate the verified Bellman equation to obtain the exact optimum, including at full stock. Testing (2) does not require the previous sufficient condition. An inconclusive test supplies no impossibility result.

**Why (2) eventually holds.** Let \(r\ge R\) be the limit of \(b_{j+1}/b_j\) in E2b. This limit exists by monotonicity and satisfies \(r=\lambda-r^{-k}\). As \(A\to\infty\), \(n\to\infty\), and the bounds around (6) of E2b squeeze \(t=K_0-1\) to \(t_\infty=g/(r-1)\). For every fixed \(j\), \(\Delta_j\) therefore converges to \(d_j\) with generating function
\[
 \sum_{j\ge0}d_j z^j
 =\frac{t_\infty(1-r z)}{1-\lambda z+z^{k+1}}
 =\frac{t_\infty}{1-\sum_{i=1}^k r^{i-1-k}z^i}.
\]
This follows from \(K_j=1+t b_j-g B_j\), \(\sum b_jz^j=(1-\lambda z+z^{k+1})^{-1}\) and cancellation of \(1-rz\). The denominator on the right is negative at 1 since \((2-\lambda)/(1-r)<0\). It has a unique positive root \(\rho\in(0,1)\) of smallest modulus. The coefficients of the subtracted polynomial are positive at consecutive powers, so equality in the triangle inequality on that circle requires positive real \(z\). The root is simple with negative derivative. Partial fractions yield \(d_j\sim C\rho^{-j}\) with \(C>0\), hence \(d_{j+1}/d_{j-k}\to\rho^{-(k+1)}>1\). Choose a fixed run of \(k\) strict inequalities far enough out. Convergence at those finitely many indices proves (2) for all sufficiently large \(A\). This also covers coalescing positive roots of the original denominator.

### Why exact finite deterministic stocks can fail

Assume \(\lambda=L/D\) in lowest terms, \(1<\lambda<2\). At every reachable active history of a policy attaining the unrestricted optimum there can be no slack, including spill. Otherwise the strictly increasing envelope would improve the allocation, since \(\lambda x<2A\). Both next stocks have to be contact points or terminal 1. Any other terminal stock would give strictly less than its envelope. Equality must hold at every reachable finite history, by positive probability and the optimal continuation bound.

If only finitely many active stocks \(v_1,\ldots,v_m\) are reachable with deterministic responses, select one pair of successors for each such stock. They satisfy
\[
 (L I-D M)v=D e,
\]
where \(M\) is an integer matrix counting active successors and \(e\) counts terminal successors. The determinant is relatively prime to \(D\), since it equals \(L^m\) modulo \(D\). In particular it is nonzero. Each stock must be rational in lowest terms with denominator coprime to \(D\) and numerator divisible by \(D\), by the adjugate identity. This also excludes every irrational initial \(A\) in this setting. Now put \(R=f/b\) in lowest terms. The assumption \(1<R<2\) forces \(b>1\), and \(\lambda=(f^{k+1}+b^{k+1})/(bf^k)\) is reduced. The denominator \(b^N\) of \(A=R^N\) shares a factor with \(D=bf^k\) for every integer \(N\ge1\). Hence attainment on this series is impossible with finitely many deterministic stocks. The impossibility concerns *exact* attainment and the number of stored levels. It need not apply to a finite symbolic instruction acting on a continuous register.

### Finite alternatives

Under (2) one can round every target on the high interval **down** to a mesh of maximum spacing \(\delta\) including its ends, leaving all lower endpoints intact. Discard the freed work. The continuation loss per cycle relative to the Bellman equation is at most \(s R^{-J}\delta\), by the largest slope on the high interval. Telescoping to death gives mean at least \(D(A)/(1+s R^{-J}\delta)\). This finite deterministic construction may require prohibitively many levels.

For rational \(R,A\), an exact alternative uses the common-denominator grid \(1/B\) containing all endpoints, as supplied by the integer recurrence. From any occupied grid stock, choose a deterministic maximizing pair under (2), always putting at least one target at an endpoint. The remaining target is a multiple of \(1/(BD)\). If off the grid, it lies on a high affine segment. Randomly round it to adjacent grid points with the same mean. Both points are viable, have exact mean continuation, and the probabilities are multiples of \(1/D\). The equilibrium auxiliary need have at most \(D\) states, independently of capacity, though the grid itself can be very large. This construction differs from the endpoint implementation in E2b that uses only the marginal endpoints and can require a very precise top lottery.

### Only the original endpoints and a bounded auxiliary alphabet

A different approximation keeps only the \(n+1\) active endpoints of E2b and requires no inequality (2). Let \(f\) be the probability of the upper alternative in its unique possible lottery at full. With \(m\) equal auxiliary states use \(f'=\lfloor m f\rfloor/m\), discarding any savings. Denote the mean duration of this rule by \(T(f')\). Uniformly in capacity and for \(q=1-p\),
\[
 \frac{T(f')}{T(f)}\ \ge\
 \frac{1}{(1+1/m)(1+p/(m q))}. \tag{3}
\]
For \(n=0\) this follows from \(T(f)=1/(1-p f)\). For \(n>0\), write \(u=n-k,\ l=u-1\). Let \(e_i\) be the mean number of **additional** cycles and \(d_i\) the probability of dying before the next return to full when starting at \(i<n\), counting only up to death or that return. Thus \(e_{-1}=0,\ d_{-1}=1\). Use \(e(f)=(1-f)e_l+f e_u\) and likewise for \(d\). Regeneration at full gives
\[
 T(f)=\frac{1+q e(f)}{q d(f)} .
\]
By monotone coupling, \(d_l\ge d_u\) and one immediate loss from \(u\) gives \(d_u\ge q d_l\). Hence \(d(f')/d(f)\le 1+(f-f')p/q\). When \(u>0\), one immediate gain from \(l\) gives \(e_l\ge p e_u\). If \(u=0\), then \(n=k\), and every negative step below the top kills, so \(e_u\le1/q\). In both cases \(1+q e_u\le2(1+q e_l)\). Thus \((1+q e(f))/(1+q e(f'))\le1+(f-f')\), which proves (3).

The constant is not optimized. At \(m=1\) a deterministic endpoint rule already obtains a positive capacity-independent fraction for fixed \(p\). In contrast, at a given capacity it may fall far short of a continuous deterministic optimum. The code computes exact \(T\) by an independent first-step recursion with the top row changed. The number of accessible stored values, the resolution of control probabilities, the accuracy of a stock measurement and the duration of a quasistatic cycle have different physical meanings. None can be inferred solely from mean lifetime.
