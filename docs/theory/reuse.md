# C3e–g · First reuse on a network

How much of the [two-site return penalty](alternating.md) is peculiar to one route? Here is a conditional result that applies to arbitrary finite, connected undirected graphs in a critical regime, followed by failures of that independence. All statements are about abstract relays. In particular, repeated service of a location is not an identity test for a civilization.

## 1. A reduction to two times on each link

A finite directed graph has n vertices reachable from one root o at time 0. Each newly active vertex j blocks its site for a known \(B_j>0\), including any refractory period. While active, i can create offers that arrive at j at relative ages in
\([h_e,h_e+w_e)\), \(h_e,w_e>0\), for edge \(e=(i,j)\). The minimum \(h_e\) includes travel and any initial launch delay. Offers on each edge of a first episode are an independent Poisson process of rate \(\beta p_e\), \(\beta,p_e>0\). Launches are unaffected by later events. One physical interpretation is Poisson launches split independently by choice of a receiver. With physically moving sites, adaptive target selection or shared causes of failure, these assumptions must be reconsidered.

Offer at a free site means immediate activation. Else it is discarded. Define R to be acceptance of **any** repeat activation. Consider an auxiliary run in which only first episodes can launch and each site is activated at most once. Its activation times \(T_j\) are directed shortest-path distances from o with lengths \(h_e+F_e\) where \(F_e\) is the time from opening to the first arrival on edge e, or infinity if there is none. This is a finite first-passage problem, an established class of models ([sources](../../literature/notes/transport.md)). In fact each first activation must follow a path of offers. Conversely, processing a minimal-length path from the root ensures that every vertex is reached no later than its shortest-path time.

Write \(U_e\) for the difference between closing time and last offer on a nonempty edge. Then
\[
 R\quad\Longleftrightarrow\quad
 \exists (i,j)=e:\ T_i<\infty,\ F_e<\infty,\quad
 T_i+h_e+w_e-U_e\ge T_j+B_j . \tag{1}
\]
The earliest such offer gives the first repeat (the last offers suffice for testing existence). Couple the two runs. Until the first repeat, all activations in the full process are first activations and coincide with the auxiliary ones. If there is any qualifying auxiliary offer, choose the earliest. Either the full system has already repeated or it accepts that one. If none exists, there can be no first repeat. This argument makes **no** independence claim for first and last offers. It makes no prediction of the number of successful reuses.

For exact sampling draw independent \(X_e,Z_e\sim \operatorname{Exp}(p_e)\) on every directed edge, independently across edges. If \(X_e/\beta\ge w_e\), the edge is empty. Otherwise \(F_e=X_e/\beta\) and \(U_e=\min(Z_e/\beta,w_e-F_e)\) exactly in joint law. Conditional on the first arrival, the remaining interval has its own Poisson process. The truncation allows a single event to be both first and last. This saves work at large rates. [Code](../../genesis/fronts.py).

## 2. A timing test on any fixed network

Let \(d_j\) be the shortest time using \(h_e\) alone. Define the signed margin
\[
 \Delta_e=d_i+h_e+w_e-d_j-B_j,\qquad e=(i,j).
\]
The earliest paths matter for the start and the latest offers matter for reopening. As \(\beta\to\infty\),

- If every margin is negative, \(P(R)\to0\).
- If any is positive, \(P(R)\to1\).
- At a maximum of zero let \(\mathcal C=\{e:\Delta_e=0\}\). Let \(Y_j\) be the shortest sum of \(X_e\) **among paths attaining \(d_j\)**, with \(Y_o=0\). Then
\[
 P(R)\longrightarrow 1-
 E\exp\left\{-\sum_{e=(i,j)\in\mathcal C}p_e(Y_i-Y_j)_+\right\}. \tag{2}
\]

In all three cases the probability all sites are reached at least once tends to one. Even a network reaching every site may run down after just one use of each. These conclusions specify neither the time to final disappearance nor coverage in a subsequent wave.

**Proof with an error estimate.** Use the endpoint coupling above for every rate. Choose \(\epsilon>0\) with \(2\epsilon<\min_e w_e\), \(n\epsilon\) smaller than the least positive excess of any nonminimal simple path over the minimum to the same destination, and \((n+1)\epsilon<\min_{\Delta_e\ne0}|\Delta_e|\). Ignore missing constraints. On the event \(\max_e(X_e,Z_e)<\beta\epsilon\), first and last times are given by the separate exponential draws, no edge is empty, and
\[
 T_j=d_j+Y_j/\beta .
\]
Indeed no longer path can overtake the additional delay of at most \(n-1\) edges on a shortest simple path. For (1), the sign of any nonzero \(\Delta_e\) is unchanged on this event. For a zero margin it is the sign of \(Y_i-Y_j-Z_e\). Integrating independent \(Z_e\) gives (2) for the limiting indicators. The probability of a coupling failure is at most \(2\sum_e e^{-\beta p_e\epsilon}\). Compare the indicators on the full probability space, without conditioning the exponential draws on the good event. This proves exponential convergence at fixed positive gaps. No uniform estimate as the graph grows is implied.

One useful sufficient condition in a bidirectional network is \(B_j>h_{ji}+h_{ij}+w_{ij}\) for all incoming edges. Indeed \(d_i\le d_j+h_{ji}\). A similar upper bound uses a return path when a reverse edge is absent. Strict inequalities can be difficult to satisfy for a long return path.

## 3. Topology independence under matched clocks

Suppose the zero-margin edges reverse **exactly** the nominal shortest-path edges, other margins are negative, and each nonroot j has \(p_{ji}=c_jp_{ij}\) for every predecessor \(i\in A_j=\{i:d_i+h_{ij}=d_j\}\). Predecessor edges form an acyclic graph since delays are strictly positive. Define
\[
 H_j(t)=\sum_{i\in A_j}p_{ij}(t-Y_i)_+.
\]
Visit vertices in increasing \(d_j\), breaking ties arbitrarily. Conditional on all earlier perturbations, \(Y_j=\min_{i\in A_j}(Y_i+X_{ij})\) has survival function \(\exp[-H_j(t)]\). Thus \(E_j=H_j(Y_j)\) are independent, unit-rate exponentials. Conditional laws of the transformed variables do not depend on any past perturbation. The exponent in (2) is exactly \(-\sum_{j\ne o}c_j E_j\). Consequently
\[
 \boxed{\lim_{\beta\to\infty}P(R)=1-\prod_{j\ne o}(1+c_j)^{-1}} .
\]
More strongly, in the auxiliary process the indicators of a sender j having any offer late enough for reuse converge jointly to independent Bernoulli indicators of parameters \(c_j/(1+c_j)\). Conditional on all Y their individual limiting failure probabilities are \(e^{-c_jE_j}\) by independent last waits on disjoint outgoing edges. Marginalizing gives the claim. These are **candidate senders**, not successful repetitions.

In a finite connected undirected graph with common h, w, \(B=2h+w\), all conditions hold if bidirectional weights match, even if different pairs have different weights. Reverse predecessors are precisely the critical edges. For n reachable vertices the probability tends to \(1-2^{-(n-1)}\) and the candidate-sender count tends to a binomial distribution with \(n-1\) trials and probability \(1/2\). The same conclusion covers some nonuniform calendars whenever the stated margin conditions hold. A shared total launch rate divided by degree **breaks** pairwise symmetry on many graphs. A star with k leaves rooted at its center has \(c_j=k\), giving \(1-(1+k)^{-k}\). A four-vertex path rooted at an end has successive ratios 2, 1, 1/2, giving \(8/9\).

Criticality is exact in this statement. Finite timing noise, independent unseen omissions of connectivity, or a different objective can destroy the invariance. For large n the probability of at least one repeat saturates. Counting the eligible senders or conditioning on the origin can then be more discriminating.

## 4. The derivative remembers topology

Remain in the common-delay bidirectional model with symmetric edge rates. Move the busy period to \(B=2h+w+v/\beta\) for fixed real v. The coupling proof works with any fixed v by decreasing the tolerance for noncritical edges. The limiting probability is
\[
 R(v)=1-E\exp\{-\textstyle\sum_{j\ne o} H_j(Y_j-v)\}.
\]
It usually depends on alternative routes. With positive continuous exponential increments, the probability of \(Y_j=Y_i\) for any predecessor is zero. The derivative exists at zero by dominated convergence using a bound by the sum of the edge weights. It is
\[
 R'(0)=-2^{-(n-1)}
 \sum_{j\ne o}\sum_{i\in A_j}p_{ij}P(Y_j>Y_i). \tag{3}
\]
To see this, differentiating gives the same weighted comparison indicators inside an expectation with factor \(e^{-\sum E_j}\). After normalization by \(2^{-(n-1)}\), the \(E_j\) are now independent exponentials of rate two. The inverse recursion \(Y_j=H_j^{-1}(E_j)\) on the increasing branch is jointly homogeneous of degree one in these inputs. Halving all \(E_j\) halves all Y and leaves the comparisons unchanged. This gives the **original** probabilities in (3).

Consider the triangular prism and complete bipartite graph \(K_{3,3}\). Both have six vertices with three neighbors each and layer populations 1,3,2. Set \(p=1/3\) on each directed edge. Each of the two second-layer vertices has m predecessors with m=2 in the prism and m=3 in \(K_{3,3}\). In units with p absorbed, the first-layer Y are iid unit exponentials. One contributes to the derivative if it is less than the shortest of the other \(m-1\) two-edge noise sums. Its own edge to layer two always adds positive time. By linearity the expected number contributing per second-layer vertex is
\[
 m\int_0^\infty e^{-mt}(1+t)^{m-1}\,dt
 =\begin{cases}3/2&m=2,\\17/9&m=3.\end{cases}
\]
All three first-layer vertices contribute. Thus \(R(0)=31/32\) for both, but \(R'(0)=-1/16\) for the prism and \(-61/864\) for \(K_{3,3}\). The functions differ for every sufficiently small positive v. This isolates a sensitivity to paths even when degrees and layer populations agree. These are abstract links, with no assertion of matching three-dimensional embeddings.

## 5. Unequal occupied times

Let the first busy times be iid from a continuous CDF F, independent of all proposals. Set \(C_j=\max_{i\to j}(d_i+h_{ij}+w_{ij}-d_j)\), taking the maximum of an empty set to be \(-\infty\). Almost surely no timing margin is exactly zero. Therefore
\[
 P_\infty(R)=1-\prod_j[1-F(C_j)] .
\]
For finite rate, condition on all first and last offers and integrate the busy times exactly using the same product with realized thresholds \(\widehat C_j=\max(T_i+h_{ij}+w_{ij}-U_{ij}-T_j)\) over nonempty edges from reached sites. If j is not reached its threshold is minus infinity. Only the auxiliary process is used. This reduces variance, especially when a field value is close to one.

For independent uniform B on \([l,r]\) with no \(C_j\) at an endpoint, write \(Q_j=1-F(C_j)\) and let
\(M_j=\max(Y_i-Y_j-Z_{ij})\)
over the nominal maximizing edges at j. Restrict sums to vertices with a finite maximum. The same exponential coupling, this time preserving the maximizer set against strictly smaller candidates, gives
\[
 P(R)=P_\infty(R)+
 \frac1{\beta(r-l)}
 \sum_{l<C_j<r} E M_j \prod_{k\ne j}Q_k
 +O(\beta^{-2}).
\]
Indeed, outside an event of exponentially small probability all thresholds remain on the same linear pieces of F and are \(C_j+M_j/\beta\). Expand the product. All M have exponential tails on the fixed graph, so terms of higher degree are integrable and contributions of the removed event are exponentially small even with polynomial factors. The first correction may be positive, negative or zero. It explains why comparing finite and infinite rates at many Monte Carlo standard errors may be testing the wrong quantity.

In the 3-leaf star and tetrahedron with h=2, w=5, \(l=8.5,r=10.5\), only the root has interior \(C_j=9\). Its M is the maximum of three independent differences \(\operatorname{Exp}(s)-\operatorname{Exp}(t)\), \(s=1/3\), \(t=1\) on the star and \(1/3\) on the tetrahedron. For k such differences let \(p=t/(s+t)\). Integrating their two tails gives
\[
 E\max D_i=\sum_{j=1}^k(-1)^{j+1}\binom{k}j\frac{p^j}{sj}
 -\frac{(1-p)^k}{tk}.
\]
Thus \(P_\infty=1/4\) and the \(1/\beta\) coefficients are 2.31770833… and 1.6875 respectively. On the four-vertex path, the three relevant M have means −1, 0 and +1, giving zero linear coefficient for the same uniform input.

## 6. Many alternatives, noncommuting limits

In a centered star with k leaves take common earliest delay h, width w and \(B=2h+w+a\) with \(0<a<w\), \(b=w-a\). Split the total rate \(\beta\) equally at the center. A spoke sends back at rate \(\tau\) and let \(s=\beta/k\). No leaf can be reused by its center's first episode because \(B>w\). A branch gives the center a qualifying late offer with probability
\[
 p=e^{-sa}\int_0^b s e^{-sx}(1-e^{-\tau x})dx
  =e^{-sa}\left[(1-e^{-sb})-\frac{s}{s+\tau}(1-e^{-(s+\tau)b})\right].
\]
All branches are independent for this auxiliary event. \(P(R)=1-(1-p)^k\). With \(\tau=\beta\), for fixed k this vanishes as \(\beta\to\infty\). Taking k to infinity first at fixed \(\beta\) gives \(kp\to\beta b-1+e^{-\beta b}\), so the subsequent large-rate limit is one. This is a change of order of limits for specified normalization of outbound rates.

At \(\beta=k(\log k+c)/a\) the first star probability converges to \(1-\exp(-e^{-c})\). All leaves are directly reached with probability \((1-e^{-s w})^k\to1\). Now allow each leaf to target every other vertex uniformly on a complete graph, with \(a<h\). If all initial outward waits are smaller than \(\min(h,w)\), every leaf is activated directly before any lateral offer arrives. The latest lateral first-episode arrival is before \(2h+\min(h,w)+w\), less than the earliest leaf reopening \(h+B\). Only the root can be the first repeated site. On this event the same root-return test works with \(\tau=s\). Hence the absolute error of this direct surrogate is at most
\[
 1-(1-e^{-s\min(h,w)})^k\to0 .
\]
The clique limit at the same scaling is \(1-\exp(-e^{-c}/2)\). These growing objects are graph models. Keeping all links at a fixed transit duration does not represent an unlimited set of equidistant Euclidean stars.

The same coupling gives a check for the uniform-busy experiment. With \(h=2,w=5,\min B=8.5\), demand that all direct outward waits be below 1.5. This prevents both lateral preemption and early leaf reuse. For three leaves the error is bounded by \(1-(1-e^{-1.5\beta/3})^3\) or the looser \(3e^{-1.5\beta/3}\). The interval integral for a given root B uses an available return duration \(\min(w,(x-a)_+)\) for first offset x, including negative a.

[Results](../../results/network/README.md) · [design](../../research/design/C-graph.md) · [continuous-time follow-up](../../research/design/C-jitter.md) · [degree control](../../research/design/C-topology.md).
