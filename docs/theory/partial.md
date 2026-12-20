# Finite time with incomplete thermal contacts

[E3c plan](../../research/design/E-reset.md) · [Step equilibrations and the optimizing path](finite-work.md)

A fixed number of control actions need not be a measure of time. Consider a specified classical bath with a common relaxation rate, taken as one. At a fixed Gibbs law \(x\), the microstate is replaced by a fresh draw from \(x\) at independent unit-rate Poisson times. The off-diagonal transition rate from state \(i\) to \(j\) is \(x_j\), which obeys detailed balance. During a dwell of duration \(\tau_j\) at \(x_j\) there is at least one replacement with probability \(r_j=1-e^{-\tau_j}\), otherwise the microstate is unchanged. The controller cannot observe this event. Quenches are instantaneous. The total bath contact time is \(T=\sum\tau_j\), without a time price for acquiring a new input or moving the levels. These are conditional results for this bath.

## Missing nodes

Keep the notation \(\beta=1+z,\ \alpha=1/\beta,\ x_0\propto P^\alpha,\ x_M=u,\ M=J+1\). The independent set of successful contacts is \(\mathcal S\). Include 0 and \(M\) as always-visited endpoints. For a fixed subset the intervening work increments on the unchanged microstate telescope. Given \(\mathcal S\), the cycle is an ordinary E3 complete-equilibration protocol with just those internal nodes. Put
\[
 B(\mathcal S)=\sum_{i,j\text{ consecutive visits}}D_\beta(x_i\|x_j),\qquad
 f(z)=D_\alpha(P\|u)=D_\beta(x_0\|u).
\]
The risk-sensitive work and loss are
\[
 \Phi_z=f(z)-C,\qquad
 C=\frac1z\ln E_{\mathcal S} e^{zB(\mathcal S)}
   \quad\text{or } E_{\mathcal S} B(\mathcal S)\quad(z=0).
 \tag{1}
\]
If \(\mathcal S\) has no internal visits the work is exactly zero, even though the energetics at intermediate quenches can fluctuate. This event has probability \(e^{-T}\). The uniform-innovation moment normalization follows by conditioning on the same subsets.

A minimum in (1) is attained for any finite specified sequence of positive contact times. The all-success subset has positive probability, so bounded objective confines the nodes away from the boundary as in E3. Contacts with \(r_j=0\) can simply be removed. For fixed \(P,z\) all minimizers, uniformly over positive times and counts, stay in a **common** compact interior set. At an internal node, stationarity is a positive weighted sum of gradients for all subsequences visiting that node. At a largest value of some pairwise probability ratio, each incoming escort has ratio at most that value and each outgoing escort has ratio at least that value, by the formulas of E3. Divide each coordinate of the gradient by its central probability and subtract the two coordinates. All visiting terms have the same weak sign. Their sum vanishes only if the neighbors on the full path have equal ratios. At \(z=0\) the coordinatewise log-ratio formula of E3 gives the same sign conclusion. A maximum above both endpoint ratios thus propagates to contradiction. Apply the argument to reciprocals as well. Only boundedness between endpoints is needed here. No uniqueness of the partially equilibrating optimum is assumed.

## Effective number of steps

Define \(r_0=r_M=1,\ b_j=r_j/(2-r_j)\), including \(b_0=b_M=1\). Then
\[
 K=1+\sum_{j=1}^{M-1} b_j
 =1+\sum_{j=1}^{M-1}\tanh(\tau_j/2)
 \le 1+J\tanh(T/(2J))\le1+T/2. \tag{2}
\]
Let \(w_{ij}=r_i r_j\prod_{i<l<j}(1-r_l)\) for \(i<j\), the probability of consecutive visits. For boundary values \(t_0=0,t_M=1\), the scalar energy \(\sum_{i<j} w_{ij}(t_j-t_i)^2\) has minimum \(1/K\), attained by
\[
 t_j-t_{j-1}=\frac{b_{j-1}+b_j}{2K}. \tag{3}
\]
Indeed the increments sum to 1. Conditional on visiting node \(j\), the expected distance back in this coordinate to the previous visit is \(1/[K(2-r_j)]\), by the recursion \(u_j=t_j-t_{j-1}+(1-r_{j-1})u_{j-1}\) starting with \(u_1=t_1\). The expected distance forward to the next visit is the same at internal nodes by reversal. Thus (3) is harmonic at those nodes. The energy is the endpoint current \(u_M=1/K\) by summation by parts, and the positive quadratic form is minimized there.

Let \(L\) be the Fisher distance of the endpoints. By monotonicity of Rényi divergence, for Fisher distance \(l\)
\[
 D_\beta(a\|b)\ge D_{1/2}(a\|b)=-2\ln\cos(l/2)\ge l^2/4.
\]
Jensen in (1) and projection to scalar distance from the initial point (which cannot increase pairwise distances) give, for **every** schedule,
\[
 C\ge L^2/(4K),\qquad
 \Phi_z\le f(z)-\frac{L^2}{4(1+T/2)}. \tag{4}
\]
For a nonuniform source and fixed finite contact time the right side is strictly below the quasistatic ceiling no matter how many level changes are allowed. This need not be sharp at small times.

## A sharp long-time coefficient

At fixed positive \(P\) and finite \(z\), uniformly over all prescribed contact probabilities as \(K\to\infty\),
\[
 \min_{x_1,\ldots,x_J} C
 = \frac{\beta L^2}{2K}+O(K^{-2}). \tag{5}
\]
One attaining schedule to this precision is the shortest Fisher arc evaluated at (3), with larger jumps at the boundaries than in the interior for equal partial resets.

**Moment estimate.** On that arc define \(q_{ij}=L(t_j-t_i)\). Conditional on a visit at \(i\), let \(j\) be the next one. Then \(K(t_j-t_i)\le 1+\sum_{i<l<j}r_l\), since \(b_l\le r_l\). The probability that the sum exceeds \(v\ge0\) is at most \(e^{-v}\). Indeed every site through the first partial sum above \(v\) would have to be missed. The third moment of \(K(t_j-t_i)\) is thus bounded by an absolute constant. The expected number of edges is \(1+\sum_{j=1}^{M-1}r_j\le2K\). Hence
\(\sum_{i<j}w_{ij} q_{ij}^3=O(K^{-2})\).

**Upper bound.** On the reference arc each divergence is \(\beta q_{ij}^2/2+O(q_{ij}^3)\), uniformly by compactness and the edge expansion. The expected quadratic sum is \(L^2/K\) by (3). Also \(B\le c_1\sum_{\rm visited}q_{ij}^2\) is uniformly bounded because the lengths sum to \(L\). Cauchy gives \(B^2\le c_1^2 L\sum_{\rm visited}q_{ij}^3\). Therefore \(E B^2=O(K^{-2})\), and expanding the logarithm and exponential in (1) adds at most that order to \(E B\).

**Lower bound.** At any minimizing path let \(l\) be the distance of a pair of nodes, \(q=q_{ij}\). Uniform compactness gives
\[
 D_\beta(x_i\|x_j)\ge \beta q l-\beta q^2/2-c_2 q^3.
\]
If \(l\ge4\beta q\), use \(l^2/4\) from (4). Otherwise use the local quadratic expansion with a uniform cubic remainder, extended on the compact set, and \(l^2/2\ge q l-q^2/2\). Project \(l\) to the signed difference of distances \(d_j-d_i\) from \(x_0\). Harmonicity in (3) and the matching endpoints \(d_0=0,\ d_M=L\) give \(\sum w_{ij} q_{ij}(d_j-d_i)=\sum w_{ij}q_{ij}^2=L^2/K\). Sum the lower bounds, apply the moment estimate, and use \(C\ge E B\). This proves (5).

It follows that with arbitrarily many instantaneous controls, the infimum loss at large \(T\) is \(\beta L^2/T+O(T^{-2})\). Equal waits with \(J\ge T^{3/2}\) give \(K=1+T/2-O(1)\) by expanding (2). For the converse, (4) forces \(K\) of order at least \(T\) on a near-minimizing family when \(L>0\), and (5) and (2) apply. An additional overhead per control would invalidate this choice of a diverging number of controls at a given time.

## A short-time ceiling

Write \(G_1(z;P)\) for the optimal work with one *complete* contact. For every \(T>0\),
\[
 \Phi_z\le \kappa_z T,\qquad
 \kappa_z=\begin{cases}
 (1-e^{-zG_1(z;P)})/z & z>0,\\
 G_1(0;P)&z=0.
 \end{cases} \tag{6}
\]
This constant is sharp as \(T\downarrow0\). One contact lasting \(T\) with the one-contact optimal setting attains \(\kappa_z T+O(T^2)\) by conditioning on a replacement.

To prove the bound, first \(G_j(z;P)\le j G_1(z;P)\) for \(j\) complete contacts. At the optimal path in E3 telescope the work in (1) of that note as the sum, for each internal edge \(a\to b\), of
\[
 D_\beta(a\|u)-D_\beta(a\|b)-D_\beta(b\|u).
\]
This is at most the one-contact value for the law \(Q_i=a_i^\beta/\sum a_l^\beta\). Ratio monotonicity of the complete optimal path implies \(P\) majorizes each such \(Q\). In decreasing order of \(P\), \(Q\) is also decreasing and \(P_i/Q_i\) is nonincreasing, giving all the partial-sum bounds. The one-contact value is Schur-convex. At zero it is a symmetric supremum of functions linear in input law. At positive \(z\) the minimized exponential moment is a symmetric *infimum* of linear functions, hence Schur-concave, followed by a decreasing negative logarithm. Thus no term exceeds \(G_1(z;P)\). The number of successful contacts is at most the total number \(N\) of Poisson events of mean \(T\). Condition on the observed subset in the analysis only, apply the complete-contact result, and use \(E e^{-zN G_1}=\exp[T(e^{-zG_1}-1)]\), or \(EN=T\), to conclude (6).

This optimal short-time slope grants an unlimited supply of fresh usable innovations and ignores all per-input load and transit time. It bounds average net power only after specifying those costs. It is not an estimate for a natural material. If a sole load is proportional to contact time, a strictly positive optimized risk-adjusted net becomes possible at some duration exactly when its coefficient lies below \(\kappa_z\). With any fixed overhead this test is only necessary.
