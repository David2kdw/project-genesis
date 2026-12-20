# C3b · Infinite fresh targets, finite renewal and what lies between

Suppose episodes independently draw a lifetime \(L\) and nonnegative age-specific opportunity profile \(w(a)\) on \([0,L)\), zero elsewhere, with a finite uniform upper bound. Launch attempts follow a Poisson process with intensity \(\beta w(a)\) given this profile. Profiles are independent of the destination choice and prior occupants. The library is fixed for this analysis. Independent sampling from it makes identical profiles possible.

## Domination

On a tree with unlimited always available destinations and certain transport, a parent produces a conditionally Poisson number of children with mean \(X=\beta\int w(a)\,da\). The offspring generating function is \(F(s)=E\exp[-X(1-s)]\), with mean m = EX and variance \(m+\operatorname{Var}X\). For one root the probability of reaching generation g is
\[
 q_0=1,\qquad q_{g+1}=1-E\exp(-X q_g).
\]
This decreasing sequence converges to the largest fixed point. For finite X and m ≤ 1 it is zero by strict concavity unless X vanishes identically, in which case it is also zero. For m > 1 there is exactly one positive fixed point. Survival here means arbitrarily many generations in the tree. With bounded rates, comparison to a pure birth process at rate \(\beta\sup w\) per individual rules out infinitely many births in finite time.

Each spatial family can be coupled to such a tree by assigning independent latent profiles and launches to **all** potential children, discarding those with no target, blocked arrivals or missed deadlines, and all of their descendants. A newly assigned site's next independent profile can be drawn at arrival. In particular, despite possible returns to earlier sites, one family's probability of reaching g cannot exceed \(q_g\). Its expected generation size is at most \(m^g\). If m < 1, the expected total including the root is at most \(1/(1-m)\). For finitely many immigrants use linearity of expectation or a union bound. Distinct families fighting over a site are not independent.

There is a weak converse for a single origin with no other initiations. Suppose each launch has at least k possible distinct targets and chooses uniformly, with no site-specific failure, and all flights and lifetimes are bounded by D and L* respectively. Let \(S_g\) count all vertices through generation g in the potential tree, including the root. If no site label is repeated, the whole truncated tree can be embedded without exclusion before the **first** birth at depth g. Extra births from descendants at depth g or deeper cannot occur before this milestone. Conditional on the tree of opportunity times, reveal its site labels in ancestral order. For a new child, the probability of selecting any previously assigned site is at most the number assigned divided by k. A union bound gives, for \(T\ge g(D+L_*)\),
\[
  q_g - E\min(1,S_g(S_g-1)/(2k)) \;\le\;
  P(\text{reach g by T})\;\le\; q_g .
\]
Use the lower bound only when informative. This proves convergence at fixed depth for a sequence of sufficiently connected target sets with bounded flight times. It gives no uniform infinite-generation approximation. A return to an empty site need not cause blocking, so the bound can be loose.

## Timing, heterogeneity and censoring

A more dispersed X in **convex order** at fixed m can only *reduce* tree depth and survival probabilities. This follows by applying convexity to \(\exp(-qX)\) for each q and inducting. Variance ordering alone does not prove convex order. At fixed m, constant X is the most favorable case on this criterion. Strong heterogeneity can make survival arbitrarily rare even with large m, e.g. \(X=m/\epsilon\) with probability \(\epsilon\), zero otherwise. In spatial models, attempts can also be redundant.

With deterministic flight D on an unlimited tree the mean reproduction transform is
\[
 H(s)=\beta e^{-sD}E\!\int e^{-sa} w(a)\, da .
\]
At \(s=0\) it is m. For \(m>1\) it decreases to zero with a unique positive Euler–Lotka root \(H(s_*)=1\). For any \(s\ge0\), the expected number born by time T at depth g is at most \(e^{sT}H(s)^g\), by weighting every generation-g birth by \(e^{-st}\), factoring the transforms down paths and using Markov's inequality. In the real geometry this remains an upper bound when all flight times are **at least** D. Moving identical amounts of opportunity to earlier ages increases \(H(s)\) for \(s>0\), with no effect on m or the eventual tree survival. The code returns zero as a convention for the positive-root diagnostic when \(m\le1\). More general delays or dependence between a child's opportunities and the parent require a different reproduction kernel.

A history alive at the local cap has an unknown continuation. In C3 the implementation forcibly ends that episode at the cap. A continuation retaining all prior attempts can only increase X on an unlimited tree. In a finite interacting system, longer persistence can also exclude a later arrival with many more attempts, and this is **not** a one-sided correction to the spatial result.

## No immortal finite system under these rules

For finite N, bounded launch rates at most b per site, bounded lifetime \(L_*\), and bounded flight time D, suppose no further spontaneous roots can appear. Construct all possible launches by thinning N independent rate-b clocks on calendar time. Over a block of length \(B=D+L_*\), the chance of no potential launch is \(p=\exp(-NbB)\). In such a block every older flight has arrived and every activated episode has ended by its right endpoint. In consecutive disjoint blocks the clock gaps are independent. Thus the time to no more activity or flights has \(P(T>jB)\le(1-p)^j\), and finite mean at most \(B/p\) starting from an allowed state. This argument uses the filtration before revealing future clock rings, even if a simulator has sampled future events early. The bound can be astronomically loose. It distinguishes a long transient, infinite-tree survival, and the stationary process with positive immigration. Unlimited relic visibility, repopulation without further launches, unbounded rates or lifetimes and infinite space require their own analysis.

These are conditional statements about stochastic processes. Infinite growth, technological progress, common ancestry and finite extinction are not assumed consequences for the real Galaxy. [Implementation](../../genesis/branching.py) and [analysis](../../results/bridge/README.md).
