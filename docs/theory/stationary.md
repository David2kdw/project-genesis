# What is the value of reading the store?

[E2d design](../../research/design/E-fixed.md) · [Settled Bellman solution](settled.md) · [Tables](../../results/control/README.md)

The mean-work rule is a weak competitor. Here the apparatus gets a whole store of total energy \(U\), and every cycle must be funded on every branch. It may use any fixed work response with or without auxiliary fluctuations as long as it is affordable, and then spend what remains at zero work. An observer for this last safety decision is granted to the fixed rule. Full feedback allows the *response itself* to depend on the store. Neither the apparatus nor the observation is charged for complexity or time. This note separates a general qualitative threshold, a certified quantitative comparison against fixed binary quenches, and an especially efficient assessment of the large-store response.

## A threshold for the value of feedback

Write \(d\) for alphabet size, \(c=e^{-h}<1,\ \lambda=dc,\ a_i=\lambda P_i,\ A=e^U,\ x_0=1/c\). Use full support and suppose \(\max_i a_i>1\), so at least one mean-setting outcome has strictly positive net work. Define
\[
 m=|\{i:a_i\ge1\}|,\qquad A_*=\frac{d-m}{\lambda-m}.
\]
We have \(0<m<\lambda<d\), and \(A_*>x_0\). Let \(D\) be the full feedback optimum in E2b. A stationary kernel means the *same* conditional law of the work factor \(T\) given innovation \(i\) at every operation. Fresh randomness is permitted. Once it cannot fund all outcomes the holder may switch to zero work, or retire to zero work earlier. Responses with side information changing \(P\), a latent reserve of additional fuel, or a kernel that changes with history are outside this stationary class.

**Claim.** For \(x_0\le A\le A_*\), a stationary random kernel attains \(D(A)\). For \(A>A_*\), the supremum over stationary random kernels is **strictly smaller** than \(D(A)\). The latter conclusion still holds if, after the first operation, the second operation can use the same kernel or retire to zero work, with completely free admissible control after the second. A first choice of permanent retirement is included by taking the stationary zero-work kernel. The threshold is in total energy through \(U_*=\ln A_*\). For binary data with \(a_+>1\) it is \(A_*=1/(\lambda-1)\).

### Proof below and at threshold

Take a tentative envelope with slope \(s\) on the entire stock interval starting at \((1,0)\). At active stock \(x\) there are \(\lambda x-d\) extra stock units over the minimum 1 on every branch. The best additional return per unit \(s\) is
\[
 B(x)=\max\{\sum_i P_i z_i:\ 0\le z_i\le A-1,\ \sum_i z_i\le\lambda x-d\}.
\]
For \(A\le A_*\) the \(m\) largest probabilities absorb the entire budget throughout the active interval. Every slope of \(B\) there is at least one. Also \(B(A)<A-1\), by full support and \(\lambda<d\). Put \(s=1/(A-1-B(A))\). The active value \(1+s B(x)\) is below the tentative envelope until contact and equals it at \(A\). Extending by 0 below \(x_0\), its upper envelope is exactly the proposed chord. The Bellman equation verifies it. At full stock, use only outcomes 1 or \(A\) to realize each mean with the prescribed probabilities, keeping the kernel fixed on every live return. This includes the case of a single funded operation.

### A two-operation proof above threshold

Use actual duration units throughout and denote the upper concave envelope by \(F=\widehat D\). Its slope is positive, bounded and bounded away from zero by E2b. The first contact is strictly below \(A\). Otherwise the envelope would be the chord to \(A\) and the same function \(B\) would have final left slope strictly below one, since the last units now go to \(a_i<1\). The implied \(D\) would exceed its chord just below \(A\). Consequently the actual duration and envelope agree near \(A\).

Set \(w=F'_-(A)/\lambda>0\), and for each input let
\[
 b_i=\max_{1\le y\le A}\{P_i F(y)-w y\},\qquad
 L_i(y)=(b_i+w y)/P_i.
\]
Sorting the marginal returns at \(A\), \(w\) is the last included marginal per unit of common budget. Equivalently it is the left derivative of the allocation value as a function of \(\lambda x\) at \(\lambda A\). Taking complete prefixes before this marginal and splitting ties gives
\[
 D(A)=1+w\lambda A+\sum_i b_i. \tag{1}
\]
For \(i\) in the nonempty set \(J=\{i:a_i<1\}\), the line \(L_i\) strictly exceeds \(F\) at \(A\), since its slope \(w/P_i>F'_-(A)\). For a point of contact \(F(x)=D(x)\) with \(1<x<A\), any optimal allocation must send the high branch \(H\) with \(a_H>1\) to mean stock **strictly above** \(x\). Otherwise, increasing the budget by \(\lambda\,dx\) on that branch alone raises the right derivative of the active Bellman value to at least \(a_H F'_+(x)>F'_+(x)\). This is impossible since \(D\le F\) and the two agree at \(x\).

For a prospective second operation at \(x\ge x_0\), let \(y\) range over feasible conditional mean stocks as in E2b, and put \(R(x,y)=1+\sum_j P_j F(y_j)\). If \(1<x<x_0\), set \(R=0\) and assign zero penalty. For each \(i\in J\) consider
\[
 g_i=\inf_{1<x\le A,\ y\ \mathrm{feasible}}
 \frac{P_i[L_i(x)-R(x,y)]+\frac{w}{2|J|}(y_H-x)_+}{x-1}. \tag{2}
\]
This is positive. On the inactive interval the ratio is at least \(w\) since \(L_i(1)\ge0\). On the compact active domain every term in the numerator is nonnegative. For equality we would need \(L_i(x)=F(x)=D(x)=R(x,y)\), excluding \(A\), and \(y_H\le x\), which was just ruled out. The penalty at \(x=1\) can also be omitted in applying the resulting inequality.

For any stationary kernel let \(X_i\) be the capped stock after the first operation given \(i\), and \(s_0=\lambda A-\sum_i E X_i\) the budget slack. In particular \(s_0\ge A e\) with \(e=(c E[T\mid H]-1)_+\), since capping at \(A\) discards at least that much in the high branch. At a second funded operation from \(x\), reusing the kernel gives \((y_H-x)_+\le x e\le s_0\). Retirement at zero work also satisfies this inequality. These observations remain true for mixtures of the two choices.

Subtract the two-operation value from (1), allowing full optimal continuation thereafter. There is a slack term \(w s_0\) and nonnegative losses \(P_i E[L_i(X_i)-R(X_i,y)]\). Using (2) on branches in \(J\) costs at most half the slack term in total. The deficit relative to feedback is at least
\[
 \begin{split}
 \tfrac12 w s_0+\sum_{i\in J}g_i(E X_i-1)
 &\ \ge\ \min\{w/2,\min_{i\in J} g_i\}\,
             [(\lambda-m)A-(d-m)]>0 .
 \end{split} \tag{3}
\]
Here the other \(m\) branches cannot each use more than \(A\). The bound is uniform over stationary kernels. This proves separation of the suprema, even if an arbitrarily long auxiliary alphabet is allowed. ∎

The mechanism is that the response appropriate at full stock wastes the potential for replenishment at lower stores. A fixed device can buy a higher mean on the high branch only by creating slack at full, which (1) prices. The effect differs from that of changing the underlying input distribution. The proof is internal to a restricted ideal class, and arbitrarily small sensing or control costs can matter near the threshold.

### An exact weak bound for random devices on the binary ladder

There \(w=s R^{-n}/\lambda\) with \(s\) from E2b. For the low branch the support line in (1) touches the envelope at \(y_0=(\lambda-1)A\). Its slope is \(w/(1-p)\). Equation (2) for this branch is a two-dimensional piecewise linear-fractional minimization. Use \(x\) and the high target \(y\) as coordinates, with the other target \(\lambda x-y\). The whole resource can be spent in this auxiliary calculation. If slack remains, increase the low target up to \(A\), after which the high target would be below \(x\) while slack remains, so increasing it incurs no penalty. The linear pieces change at the bounds of the active interval, at \(y=x\), and at marginal endpoints of either target including 1 and \(A\). On each resulting polygon the denominator \(x-1\) stays positive. The ratio at a convex combination of vertices is a weighted average of vertex ratios. Thus checking all vertex intersections suffices. The inactive lower bound \(w\) can only be weaker than or equal in relevance to the cap \(w/2\) in (3). The rational implementation is in [feedback.py](../../experiments/feedback.py). This proof discards most of the subsequent history, giving much weaker numerical guarantees than the fixed deterministic calculation below.

## An interval certificate against any fixed deterministic pair

Consider a binary quench paying net factors \(\lambda z,\lambda(1-z)\) with \(1/2\le z<1\) and \(p=P_+>1/2\). It acts whenever the stock \(x\) can pay even on the low outcome, \(x\lambda(1-z)\ge1\). Once this fails, spend \(\lfloor \ln(x)/h\rfloor\) additional cycles at zero work. A larger initial setting than \(z_{\max}=1-1/(\lambda A)\) cannot operate even at full. For the closed search interval \([1/2,z_{\max}]\), split into finitely many closed cells \([l,u]\) and allow the optimistic net factors
\[
 H=\lambda u,\qquad L=\lambda(1-l).
\]
Allow permanent retirement to zero work at any time. The relaxed device can simulate every setting in that cell since both outcomes and affordability dominate. Reversing the assignment of the two works cannot help against this upper bound, by a common uniform draw giving the higher output with probability \(p\) instead of \(1-p\). The relaxed device can track retirement of the less favorable comparison process even if remaining stock is larger. A deterministic pair with slack can be enlarged by adding slack to the larger factor. This covers all fixed deterministic work laws within the stated class.

Start from full, stopping an excursion on the next return to full or at retirement. Give the value \(B\) to a return. At depth \(M\), assign \(B\) to any unfinished active excursion, effectively refilling the store for free. A nonactive stock receives its zero-work retirement value. Before then compare retirement to one more step followed by the best continuations. A path with \(j\) high outcomes in \(t\) draws before return has stock \(AH^jL^{t-j}\). Thus a polynomial number of count pairs suffices, and rational comparisons decide every boundary exactly. The excursion value at full \(F(B)\) is the maximum of finitely many affine functions \(r+qB\), one per possible decision tree. Their slopes are nonnegative and uniformly below 1. A run of \(M>\lfloor U/h\rfloor\) low outputs necessarily triggers termination since \(L\le c\). Starting at the retirement value, take an optimizing line at the current iterate and replace the iterate by \(r/(1-q)\). This increases strictly until the fixed point, using each line at most once before termination.

Any \(B\) with \(F(B)\le B\) is an upper bound by repeated use at return times, even on survivors of artificially truncated excursions. For a *lower* witness take a single rational \(z\), no voluntary retirement, and discard any continuation value of unfinished paths at \(M\), retaining actual returns. If the corresponding line at \(B\) is at least \(B\), the stationary rule achieves at least this value. The lower and upper computations need not agree even on a point interval. [stationary.py](../../experiments/stationary.py) bisects the cell with largest upper estimate. Independent [check_cover.py](../../experiments/check_cover.py) verifies all rational endpoints, depth and inequalities directly at the outward-rounded integer multiples of \(10^{-9}\) cycles. It uses exact fractions for stock and a separate single backwards pass at the archived bound, with no policy iteration. Finite depth leaves a **width**, never an assumption about negligible tails.

## The exponential-duration response is another ladder

At \(0<h<I\) put \(\alpha=1/(1+\theta)\) from E1. The normalizing identity for the Rényi divergence gives
\[
 \lambda q_i^*=(\lambda P_i)^\alpha.
\]
Thus the exponent optimizer has the same two integer jumps as the mean optimizer, measured in a smaller unit \(\ln s\) where \(s=R^\alpha\) solves \(s+s^{-k}=\lambda\) in \((1,R)\). Existence and uniqueness also follow by strict convexity of \(s+s^{-k}\) with \(R\) on its increasing branch. When \(h\ge I\) use \(s=R\). For \(M=\lfloor U/\ln s\rfloor\), integer states \(0,\ldots,M-k\) represent actual exponential stock \(A s^{j-(M-k)}\). After terminal loss from index \(j<k\), the remaining stock is \(A s^{j-M}\), sufficient for
\(\lfloor(\ln A-(M-j)\ln s)/h\rfloor\) additional cycles. With upper reflection at the original total capacity these formulas also retain the fractional part of \(U/\ln s\). [tilted.py](../../experiments/tilted.py) brackets \(s\) by rationals, checks the floors by exact power inequalities, and uses the ladder's exact expected occupation rewards for salvage. None of the results assumes the asymptotic optimizer maximizes finite duration among fixed actions.
