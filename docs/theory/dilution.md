# C4c · Expanding range under a finite sending budget

**Scope.** These results concern independent, blind routing to nearby locations. They are statements about specified rules. A sender able to favor rare gateways, retain its older candidate list, use many generations or coordinate choices need not obey the examples.

## 1. Activation exactly once

On a finite static point set choose a root uniformly. At first activation a vertex i sends a Poisson number of attempts of mean m, splitting uniformly over its \(d_i\) neighbors in an undirected range graph. Self-links are excluded. At an isolated vertex every attempt fails. Each flight succeeds at activating a site only if nobody has used it before. Subsequent deactivation cannot lead to a new activation here. A permanently refractory site implements this in the calendar model. Every chosen flight eventually arrives and there is no deadline. Count the fraction ever reached, including the root.

By Poisson splitting, each *directed* link leaving i is usable with independent probability
\[
 p_i=1-e^{-m/d_i}.
\]
Conditional on the directed graph of usable links, the reachable set is exactly the set activated. A path in that graph suffices by induction because every used vertex has a first activation. Conversely every activation has a path of accepted proposals. This is the independent-cascade construction, a [known live-edge representation](../../literature/notes/transport.md#directed-reach-and-a-fixed-outgoing-budget). The process can be sampled using one iid unit exponential mark on each potential directed edge, usable when the mark is below \(m/d_i\). Reusing these marks couples changes in range, with no change to the marginal laws. At fixed range increasing m cannot reduce reach. At fixed per-link means preserving old links, adding new ones cannot reduce reach either. Neither implication covers a fixed total m divided among more neighbors. Non-Poisson attempt counts can also invalidate independence of different edges.

Write \(W=\sum_{s,t}P(s\leadsto t)\). This is an expected number of ordered pairs. The desired mean fraction is \(W/N^2\). Conditional on a sampled directed graph we integrate over all roots exactly, decomposing into strongly connected components, processing the resulting acyclic graph from sinks, and taking unions of reachable sets. [Source](../../experiments/reach.cpp) and [independent checks](../../tests/test_dilution.py). The mean fraction that would be accessible with every link available is the [geometric upper bound](sky.md).

## 2. Loss can approach the full range of the observable

**Proposition.** For every fixed \(0<\epsilon\le.2\), there is a sequence of finite point sets *on a line* with budgets \(m_s\) for which mean reach at range 1 tends to 1 and at range \(1+\epsilon\) tends to 0. For each pair we keep the same budget per sender. The budget and local packing density increase along the sequence. This is not a statement at fixed density or one fixed budget for the entire sequence.

For integer s≥2 take \(b=s\) blocks. In each, \(k=s^4\) points constitute a core. Put \(l=s^2\) of them in each of the intervals centered at \(\pm1.5\epsilon\) of half-width \(\epsilon/8\), and the rest within \(\epsilon/8\) of zero. All points can be distinct. Place two gateways at \(\pm(1+\epsilon/2)\). Translate successive blocks by \(2(1+\epsilon/2)+.9\). The only connection between blocks at either range is a pair of nearest facing gateways. Core points form a clique. Each gateway can reach l of them at the smaller range and \(k-l\) at the larger. Take \(m=s^3\).

A core fails to be strongly connected only if some subset of j≤k/2 vertices has no usable arc out of it into its complement in the core, or none entering it. Every internal directed link has Poisson intensity at least \(m/(k+1)\). A union bound over cores gives
\[
 \delta\ \le\ 2b\sum_{j=1}^{\lfloor k/2\rfloor}
 {k\choose j}\exp[-mj(k-j)/(k+1)]
 \ \le\ 2b\,\frac{r}{1-r},\qquad
 r=k e^{-mk/(2(k+1))}
\]
where the last inequality needs r<1 and uses \({k\choose j}\le k^j\). The bound tends to zero. At unit range the probabilities of no core-to-gateway connection and no gateway-to-core connection for one side are respectively \(e^{-ml/k}\) and at most \(e^{-ml/(l+1)}\). Lack of one particular interblock directed link has probability \(e^{-m/(l+1)}\). A union bound on at most \(6b\) such events together with the core bound suffices. All vertices are mutually reachable with probability tending to one.

At the longer range an individual interblock directed link works with probability \(p=1-e^{-m/(k-l+1)}\sim1/s\). Reaching a block at distance j requires all j such links in that direction. Even giving full access inside every encountered block, the expected share is at most
\[
 b^{-1}\left(1+2\sum_{j\ge1}p^j\right)=\frac{1+p}{b(1-p)}\longrightarrow0.
\]
The argument applies to every starting point. Increasing range can make the critical routes less frequently used even as every vertex has more or equal options.

## 3. Nonasymptotic numerical bound

Replace each core by a single fully connected node of mass k. Its gateways still each have mass 1. Direct edges of this contracted chain arise from disjoint sets of Poisson lanes, hence independently, and are independent of all intra-core arcs. The contracted expectation U is an upper bound, and conditioning on all cores being strongly connected gives the lower bound \(U(1-\delta)\) with \(\delta\) capped at 1. This does not assume the gateways themselves always work.

For short, long, and preserve (long with unchanged per-link means), let t be reachable core count from a gateway, a its original or new budget divisor excluding its interblock neighbor, and d the divisor for the middle points of its own block.

| policy | t | a | d |
|---|---:|---:|---:|
| short | l | l | k−1 |
| long | k−l | k−l | k+1 |
| preserve | k−l | l | k−1 |

At a gateway with an interblock neighbor the intensity across the bridge is \(m/(a+1)\) and to the core \(mt/(a+1)\). At an outer end the intensity to the core is \(mt/a\). From core to adjacent gateway the total is \(m[l/k+(t-l)/d]\). Under preserve the actual expected number of attempts at a sender can exceed m. A separate ignore control simply keeps using the short candidate list.

In left-to-right order let \(w_i\) be the contracted masses and \(p_i\) the probability of usable link i to i+1. The expected incoming mass from the left, including self, is \(A_1=w_1\), \(A_{i+1}=w_{i+1}+p_i A_i\). Reflection gives the same total contribution for the reverse direction. Thus
\[
 U=N^{-2}\sum_i w_i(2A_i-w_i),\qquad N=b(k+2).
\]

[Code](../../genesis/dilution.py) encloses nonnegative rational x in the formula for \(e^{-x}\) using a denominator \(10^{120}\). For x≥400 use [0,10⁻¹²⁰] since \(e^{400}>2^{400}>10^{120}\). Otherwise bracket the alternating series at \(x/4096<.1\) by truncations at degree 71 and 70, then square 12 times, rounding outwards. Keep both bounds through all nonnegative products. Core failure uses the binomial sum through k=256 and its geometric bound for larger k. Only the final lower and upper columns in the [results](../../results/dilution/README.md) carry **directed rounding**, with twelve places after the decimal point. Other columns are nearest formatting for interpretation. The formulas allow evaluation at sizes much larger than any network we generated. A prior floating calculation slightly exceeded 1 at s=100 and 1000. The interval method replaced it.

## 4. Limits of the comparison

Full-engine checks use lifetime 1, speed .5, range r, horizon \((N+1)(1+r/.5)\), refractory period equal to that horizon, and no new roots. There can be at most N−1 activations on any ancestral path after the root. A last proposal from the last such activation also arrives within this interval. Earlier arrival at an already used site can change the observed genealogy but not the reach set for the coupled marks. The engine normally allows later reuse, movement, nonuniform launch windows, varying availability and censoring, in which case this equivalence can fail.

[Single-edge signs and local guarantees](increments.md) · [Catalogue experiment](../../results/budget/README.md) · [design and replications](../../research/design/C-dilution.md).
