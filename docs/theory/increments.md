# C4d–e · How much can one extra link change reach?

Follow the assumptions of [C4c](dilution.md). A simple undirected candidate graph induces independent directed usability with probabilities \(1-e^{-m/d_i}\) for each exit from i. W counts ordered pairs reachable in expectation, including self. For a single undirected addition, \(\Delta W=W_{after}-W_{before}\). Divide by the **whole scene** size squared to get the change in expected fraction. Results below address either exact finite networks or explicitly limited regimes. They are independent of any interpretation of the senders. [Data](../../results/micro/README.md).

## 1. A finite calculation that keeps the denominators fixed

Take an isolated component S of the enlarged graph, possibly a union of previous components. Vertices outside S have the same outcomes. When probing induced subsets of a graph use the intensities of the **full graph under analysis**, even at vertices with some targets excluded from the subset. Replacing degrees when doing the recursion would change the model.

Let \(L=\operatorname{lcm}(1,\ldots,|S|-1)\), \(z=e^{-m/L}\). For disjoint sets T and U define \(C(T,U)=\sum_{i\in T} (L/d_i)|N_i\cap U|\), ignoring terms with zero degree. For a nonempty subset A of S, let \(F(A)\) be the sum over roots in A of the probability of reaching every point of A via internal paths. Then
\[
 F(A)=|A|-\sum_{\emptyset\ne T\subsetneq A}
 F(T)z^{C(T,A\setminus T)},\qquad
 W_S=\sum_{\emptyset\ne T\subseteq S}|T| F(T) z^{C(T,S\setminus T)}.
\]
For a fixed root, obtaining exactly T in A requires reaching all of T internally and no usable arc leaving T for A minus T. These events depend on disjoint arcs. Partitioning by T gives both formulas. They also hold with an arbitrary positive row divisor and corresponding L. [Sparse integer polynomials](../../genesis/smallreach.py) are checked by summation over directed arc states using a separate closure algorithm.

In particular a path on four vertices becoming a triangle with a pendant vertex gives
\[
 \Delta W=-z^2(z-1)^2(2z^9+2z^8+2z^7-6z^4-16z^3-15z^2-8z+3),\quad L=6 .
\]
There is just one interior sign change, at \(m\simeq8.59699614\). Adding a diagonal to a four-cycle gives
\[
 \Delta W=-2z^4(z-1)^2(2z^7+z^6-10z^4-8z^3-5z^2+6z+3)
\]
with change at \(m\simeq2.18104608\). Both are positive below, negative above. For either parenthesis the value at 0 is positive, at 1 negative and at infinity positive. Descartes' rule of signs allows only two positive roots, counting multiplicity. Thus there is exactly one between 0 and 1. Rational root intervals and all other additions through n=4 are in [motifs.csv](../../results/micro/motifs.csv), with no other negative cases. These two configurations are geometrically possible. A non-square rhombus near a square allows one diagonal to appear first. Four points at 0, .85, 1.75 and 2.69 on a line yield the other transition.

## 2. Low-budget criterion and a sharp factor

For a fixed graph with N vertices and h nonisolated vertices,
\[
 W=N+mh+m^2\left(h-\frac12\sum_{i:d_i>0}\frac1{d_i}
 -2\sum_{\{i,j\}\text{ edge}}\frac1{d_i d_j}\right)+O(m^3).
\]
A direct link contributes \(m/d_i-m^2/(2d_i^2)+O(m^3)\). Two-edge paths contribute \(m^2/(d_i d_j)\) each except immediate returns to the root, already counted. All overlaps between distinct such paths to the same destination require at least three usable arcs. Summing through all intermediate points j gives the formula.

Suppose endpoints u,v had positive degrees d,e. Set
\(A=\sum_{j\sim u}1/d_j,\ B=\sum_{j\sim v}1/d_j\)
on the old graph. Only the incident terms and the new edge change. Hence \(\Delta W=\alpha m+c m^2+O(m^3)\) where \(\alpha=0\) and
\[
 c=\frac{1/2+2A}{d(d+1)}+\frac{1/2+2B}{e(e+1)}
   -\frac{2}{(d+1)(e+1)} .
\]
An endpoint originally isolated contributes +1 to \(\alpha\) and its own positive fraction in c is replaced by \(1/2\), directly from h and its degree-one term. Thus \(\alpha>0\) guarantees improvement at sufficiently small positive m.

**Proposition.** Suppose the endpoints of every old edge incident on u or v have degree ratio at most four in either direction. Then a single new candidate edge strictly improves mean reach for all sufficiently small positive m. The constant 4 cannot be increased uniformly in this criterion, even on a line and even if the new edge joins two distinct components.

For d,e positive the hypothesis implies \(A,B\ge1/4\). Thus
\[
 c(d+1)(e+1)\ge(e+1)/d+(d+1)/e-2\ge 1/d+1/e>0.
\]
For sharpness take two mirror groups of k mutually adjacent points, each with one extra point whose only neighbors are l members of its own clique. Join the two extra points. Here d=e=l, each of their current neighbors has degree k and
\[
 c=-\frac{l-1}{l(l+1)^2}+\frac4{k(l+1)}.
\]
It is negative for \(l>1\) and \(k>4l(l+1)/(l-1)\). For any C>4 choose l large and an integer k strictly between this threshold and Cl. The other degree ratio, \(k/(k-1)\), also satisfies C. For a geometric realization put the two extra points at ±.55, the l nearest points of their respective cliques within .01 of ±1.4 and the others within .01 of ±1.9, with the signs matching each side. Increasing range from 1 to 1.2 adds exactly the specified link. The result concerns degrees as a sufficient condition for all such graphs. Failure of this condition does not force a decline.

## 3. From a sign at zero to a positive interval

Let \(c_*=\min(1,\min c)\) over tested additions with both old degrees positive, where an empty inner minimum is ignored. Assume \(c_*>0\). Each addition can have a different base graph. Two conservative uniform bounds follow. Both onsets are sufficient only.

**Path bound.** For an individual graph, upper-bound W by the sum of simple path probabilities. The excess over the second-order approximation is at most
\(N m^3(1/6+1/(1-m))\)
for \(0<m<1\). The direct exponential remainder gives 1/6, simple paths of length ≥3 are bounded by the total mass of walks with factor \(m/d_i\) per step. For a lower bound keep only direct and two-step paths and subtract pairwise overlaps for each ordered pair. Direct probabilities are at least their quadratic approximations. The two-step loss from replacing exact probabilities by linear factors is at most \(Nm^3\). Direct and two-step events for the same pair have disjoint edge sets, with intersection sum at most \(Nm^3\). Distinct two-step paths with the same endpoints also have disjoint edges. Summing these intersections gives at most \(Nm^4/2\). Thus the negative remainder is bounded by \(Nm^3(2+m/2)\). For a difference of two graphs with \(m\le1/2\) the combined remainder is less than \(5Nm^3\). Additions involving an isolated vertex have \(\alpha\ge1,\ c\ge-1\). Therefore \(0<m\le c_* /(5N)\) suffices for positivity in every case.

**A bound independent of N at fixed \(c_*\).** Before assigning locations generate a Poisson(m) branching tree. With m<1 its size T is finite almost surely. Give each tree edge a potential receiver by one uniform step from the parent in the candidate graph. At an isolated location take a self-step. In breadth-first order, attend only to children of previously retained vertices and discard a child and its descendants at any already retained location. This generates the reach law because unused subtrees are independent and the first activation is the only one used. It is convenient to assign even the never-used choices in advance.

Couple old and new trees by using the same offspring and, at an old endpoint of degree d, redirecting a choice to the new neighbor with probability \(1/(d+1)\). At all other locations use unchanged choices. The old labels down a potential path are a simple random walk P, with self-loops for isolates. Write \(D_i=\max(1,d_i)\). By reversibility with respect to these weights,
\[
 \sum_{x}(P^k)_{xi}=\sum_x(D_i/D_x)(P^k)_{ix}\le D_i.
\]
Conditional on the tree, starting at a uniform root, each potential edge has probability at most \(2/N\) of causing a first divergence. Apply the bound at the two endpoints and use \(D_i/(d_i+1)\le1\). If no potential choice differs, pruning is identical. Under any change the number reached can differ by at most T−1. Multiplying by N converts the average rooted count to W. Thus the absolute contribution of trees of size at least four to the **difference** is bounded by \(2 E[(T-1)^2;T\ge4]\), without a factor N.

The size generating function satisfies \(H=z e^{m(H-1)}\) by branching. Lagrange inversion gives the Borel probabilities
\[
 P(T=t)=\frac1t [u^{t-1}] e^{tm(u-1)}
       =e^{-tm}(tm)^{t-1}/t!.
\]
The tree-shape law given size is independent of m because every probability has the same factor \(m^{t-1}e^{-tm}\). Size 1 contributes zero to the change. Comparing the size 2 and 3 terms with the Taylor coefficients above determines both constants exactly. For \(m<1/6\) this gives
\[
 \Delta W=\alpha m e^{-2m}+(c+2\alpha)m^2 e^{-3m}+R,
 \qquad |R|\le \frac{48m^3 e^{-4m}}{1-6m}.
\]
Indeed the first tail term for the bound is \(2\cdot9P(T=4)\). Subsequent ratios are \((t/(t-1))^2m e^{-m}(1+1/t)^{t-1}\le16em/9<6m\). Therefore it suffices to take
\[
 \boxed{0<m\le c_* /(48+6c_*)}.
\]
The bound applies also to isolated endpoints since \(c+2\alpha\ge1\) there. Strictness at the upper endpoint follows from \(e^{-4m}<e^{-3m}\). For a family satisfying the degree-ratio hypothesis with old maximum degree D≥1 one may use \(\min(1,2/[D(D+1)^2])\) for \(c_*\), regardless of N. This interval may be extremely narrow.

## 4. Finite-budget merger tests

For the two mirrored cliques, collapse by symmetry into three types within one side, the extra gateway, the l satellites and the remaining \(k-l\) ordinary points. In §1 replace A,T by three counts. A term T appears \(\prod_i {A_i\choose T_i}\) times. The exponent divided by L is
\[
 T_g (A_s-T_s)/d + T_s |A-T|/k
 + T_o(A_s-T_s+A_o-T_o)/(k-1)
\]
using subscripts g,s,o for these types, \(|A-T|\) for the sum of the three differences, and d equal to l before or l+1 after. The same recursion with initial term \(A_g\) instead of \(|A|\) counts only roots at the gateway. Obtain \(W_d\) within one side without allowing paths through the new bridge. Let \(I_d\) be the expected number reaching its gateway (restrict the final reachable set to contain g, drop the multiplier for its size), and \(O_d\) the expected number reachable from the gateway (use only roots at g). Include the gateway itself. Inter-side paths must use the bridge, and returning across it cannot improve any within-side reach. Independent edges on distinct sides give
\[
 \Delta W=2[W_{l+1}-W_l+(1-e^{-m/(l+1)}) I_{l+1} O_{l+1}].
\]
In fact \(I_l=I_{l+1}\), a useful independent check. [Fixed-point interval code](../../genesis/gates.py) handles subtraction by interchanging bounds on the subtrahend. Probabilities multiplied are nonnegative. Rounding outwards includes cancellation in the recurrence. The final signs, rather than the nearest printed decimals, are certified.

A second example attaches a single isolated vertex to the center of a path with \(2h+1\) vertices. This can be realized with unit spacing in a plane and the new vertex at perpendicular distance 1.1, increasing range 1 to 1.2. Write \(t=e^{-m/6}\), \(p=1-t^3,\ q=1-t^2,\ r=1-t^6\), and \(A=(1-p^h)/(1-p)\). From one existing side the expected number able to reach the center is \(I=pA+p^{h-1}(r-p)\), where the endpoint has degree one. Going outward into one side gives pA before and qA after. The two sides use disjoint directions. Counting paths lost across the center and gained to or from the leaf gives
\[
 \Delta W=-2(1+I)(p-q)A+q(1+2I)+r(1+2qA).
\]
At \(t=1/4\) this is exact rational arithmetic. It yields a negative value at h=62. The low-degree criterion controls the **small m** limit only. The newly merged graph is connected, so as m tends to infinity its advantage must become positive again for any fixed finite h.

[Reproduction and full results](../../results/micro/README.md) · [C4d design](../../research/design/C-micro.md) · [C4e design](../../research/design/C-weak.md).
