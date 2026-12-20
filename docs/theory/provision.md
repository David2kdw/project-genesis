# How much of a public effect is the assignment of marks?

[Question](../../research/design/H-shuffle.md) · [H1, coverage](traffic.md) · [H2, hidden symmetric rules](audience.md)

Consider complete carriers with fixed writing and reading offsets. No further acquisition or losses of circuits, no spatial privilege, and the blind placement of H1. These assumptions are imposed for the analysis. A provenance class can be an independently formed complete pair, a set of such origins, or an experimental label. Classification of the same population at a different resolution changes what an intervention does.

## Three distinct interventions

At the start of each step there are nK active carriers, mK sites with a mark from the previous step. The active carriers are injected uniformly into positions as in H2. A filter with entries \(V_{ij}\in[0,1]\) reveals an old mark written by j to a user in class i with that probability, independently for every occupied position with an available mark. All other inputs are fresh independent blanks. Marks are written irrespective of the success of the current operation. Compare the following services at the same preparation.

1. **Access restriction.** Alter the entries of V. For instance keep only readings from the same uninterrupted origin. Removing access does not give the user its work opportunity back.
2. **Uniform thinning.** Give all possible pairings the same probability of transmission, e.g. the expected fraction among old marks facing a user at the initial census. This can fix the *initial mean number* of readings. Their correlations under sampling without replacement need not match.
3. **Shuffle after filtering.** Apply the filter at the original pairing. Now permute the recipients among occupied positions with identical reading offset and operating law. Attach the filtering decision to the position. Keep that position's input there, including the environmental stream to which a stored symbol refers. Only then do the operation, write and renew. This is an ideal reassignment intervention. It has no modeled transport cost. Permuting stored symbols across unrelated streams would not implement it.

At a fixed input state the third service keeps the **entire one-step distribution of aggregate readings, viable tickets, first occupancy, retries and final occupancy**, jointly. Couple the old placement and all filtering decisions. The operation at each occupied site is then the same in law, so it can use the same randomness. All placement results can use the same ticket-level priorities and draws. The owners of these tickets and of the newly written marks may differ. Uniform seating conditional on winners again permits deferring positions. At later dates the exposed multiset is determined by the current state of that arm. Forcing the aggregate history to be the same in the two arms would defeat this comparison.

## Equations

Use x for the vector of current counts divided by capacity, w for previous writers in those units, p and q for shares conditional on activity, so \(x=n p,\ w=m q\). In this section all carriers have both circuits. Split classes as needed to fix writing and reading offsets within each. Write a and b for the two operation constants in H1. Define
\[
 B_{ij}=V_{ij}
 \begin{cases}1&\text{reading offset of i equals writing offset of j},\\
            -1/(d-1)&\text{otherwise}.\end{cases}
\]
A mismatch can give a lower return than a blank. This sign follows from the specific input law: given a stored mark, each wrong increment has probability \((1-p_{\rm same})/(d-1)\), compared with the blank probability \(1/d\).

With S the coverage function and \(c(z)=S(z)/z\), the large-K update is
\[
 z_i=x_i(a+b(Bw)_i),\quad
 P=\sum_i z_i=n(a+bm e),\quad e=p^\top Bq,\qquad
 x'_i=z_i c(P),\qquad n'=S(P).                              \tag{1}
\]
The conditional mean of the viable count by class is exactly \(Kz_i\) at every K before the shuffle. The deterministic occupancy limit is from H1–H2. If shuffling, replace every class's per-user expected return by the weighted average return within its exchangeable reading class, with weights proportional to current user counts, leaving the total in (1) intact. If everyone uses one common interpretation, the shuffled update keeps p unchanged. The same is true under any constant thinning when everyone is compatible. In the finite model their conditional *expected* counts given the number seated then have the original proportions by exchangeability. The realized proportions can change.

## Dependence on an inherited group boundary

For a single common interpretation, let \(0<n_-<n_+\) be the positive fixed points under full access. Both initial densities strictly above \(n_-\) guarantee convergence to \(n_+\) under full access by H1. Now partition the origins into disjoint groups. If the two initial densities **of every group**, each divided by the whole capacity, are strictly below \(n_-\), hiding all marks from outside the user's group causes convergence to zero. Indeed the load from group i is
\(z_i=x_i(a+b w_i)\). Its seats are at most \(S(z_i)\) because acceptance is nonincreasing with total load. Compare each group with its isolated scalar recursion and use the lower basin of H1. There are finitely many groups. The argument gives open regions of initial conditions, not just a construction at exact equal division.

For example with one visit, \(d=8,p_{\rm same}=.96,x_{\rm setting}=.15,R=.97,g=.99\), one has
\(a=.9659925,\ b=.8018505,\ n_-\simeq.135116,\ n_+\simeq.443894\).
Start four origins at both dates with equal counts summing to density .44. Full access sustains the collection. With access confined to the same origin all four densities start at .11 and die out. Group the four origins into one class by interpretation and applying the same textual restriction leaves full access in place. The two interventions answer different questions. A numerical count of cooperating civilizations is not identified by observing this effect. With nonidentical interpretations that last restriction can even increase viable output by shielding users from incompatible signals.

## A comparison with the shuffle under reciprocal access

Now assume all labels agree on one interpretation, and \(B=V\) is symmetric. Equal compositions \(p_{-1}=p_0\) are assumed at the two starting dates, with arbitrary strictly positive total densities at each. At a date t put \(e_t=p_t^\top Bp_{t-1}, Q_t=p_t^\top Bp_t\). The shuffled population therefore has constant \(e_0=Q_0\). We compare the population with directed assignment (the filter **without** shuffling) to this control, using the same B.

**Claim.** If \(a/b+e_0\ge3/4\) then \(e_t\ge e_0\) at every date without shuffling. Consequently its density is at least the shuffled density at every date. This condition always holds when the shuffle itself can persist: otherwise its per-user factor \(a+b e_0\) is strictly below one, using \(b<1\), and even at unit density coverage cannot exceed the viable load. Thus if the shuffled population can maintain positive activity under these hypotheses, so can the population with original assignments. This is a deterministic trajectory comparison. It is not a stochastic ordering of finite extinction times.

**Proof.** Write \(d_t=p_t-p_{t-1}\), \(u_t=\|d_t\|_1\), \(G_t=Q_t-u_t^2/2\). Restrict to the initially present labels, which remain positive for finite times. By (1),
\[
  d_{t+1,i}=p_{t,i}[(Bp_{t-1})_i-e_t]/\lambda_t,\qquad
  \lambda_t=a/(b n_{t-1})+e_t.
\]
Hence
\(d_{t+1}^\top Bp_{t-1}=\lambda_t\sum_i d_{t+1,i}^2/p_{t,i}
\ge\lambda_t u_{t+1}^2\).
For any two sum-zero vectors r,s one has
\(\left|r^\top B s\right|\le\|r\|_1\|s\|_1/2\)
by subtracting the constant matrix with every entry one half. By symmetry
\[
\begin{aligned}
 Q_{t+1}-Q_t
 &=2d_{t+1}^\top Bp_{t-1}+2d_{t+1}^\top B d_t+d_{t+1}^\top B d_{t+1}\\
 &\ge (2\lambda_t-1)u_{t+1}^2-u_t^2/2,\\
 G_{t+1}-G_t&\ge(2\lambda_t-3/2)u_{t+1}^2,\\
 e_{t+1} &= (Q_{t+1}+Q_t-d_{t+1}^\top B d_{t+1})/2
            \ \ge (G_{t+1}+G_t)/2 .
\end{aligned}                                                     \tag{2}
\]
Start at \(G_0=e_0\). Induction gives \(\lambda_t\ge a/b+e_0\), G nondecreasing and \(e_t\ge e_0\). Since \(e_0\ge0\), the scalar comparison follows by monotonicity of (1) in both aggregate inputs when e is fixed at \(e_0\). Note that (2) does **not** require \(e_{t+1}\ge e_t\). A monotone potential in the current shares alone would overlook the delay.

More generally at a later date with arbitrary past, if both \(G_t\) and \(e_t\) exceed a nonnegative h such that \(a/b+h\ge3/4\), the same argument gives a forward lower comparison with constant coefficient h. This is useful when the initial shuffle fails.

### Stabilizing two different compositions

Under the strict inequality in the claim, (2) implies \(\sum_{t>0} u_t^2<\infty\). If the active density comes arbitrarily close to zero then it tends to zero geometrically: \(n_{t+1}\le (a+b)n_t\) and two consecutive small values give a uniform per-capita factor below one. Otherwise it is bounded below, so the \(\lambda_t\) are bounded above. Every cluster point of the shares is then stationary for the update with identical shares on both dates. For access only to one's own label and for access only to other labels these stationary points are the uniform distributions on nonempty subsets. There are finitely many. Since \(u_t\to0\), the shares converge to one of them whenever density persists.

With access restricted to the same label, initial ordering of the shares is preserved and every initially larger share increases its ratio to a smaller one. The limit is uniform on the set tied for largest initial share. With access restricted to other labels, any missing label at the limit would have a strictly higher return than the average at that boundary. Its positive share would then eventually increase by a uniform factor above one. Thus the limit is uniform on **all** initially present labels. There is no assumption of deliberate coordination in either result.

[Constructive cases, a converse failure and finite experiments](provision-cases.md).
