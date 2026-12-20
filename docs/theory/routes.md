# C4f–g · How many origins does one observer sample?

**Question.** Two mechanisms agree on every origin's probability of reaching a particular receiver. They even agree on the expected number of arrivals at every mark probability. Can they give very different upper limits from an ideal record of zero arrivals?

Yes. This result concerns a specified observational experiment. Humanity has no demonstrated, perfectly efficient record of interstellar visits. A present lack of recognized evidence does not supply that experiment.

[Pre-calculation plan](../../research/design/C-nullroutes.md) · [precision follow-up](../../research/design/C-scarce.md) · [numbers and context](../../results/observer/README.md) · [code](../../genesis/routes.py)

## 1. Hypothetical experiment

Condition on the receiver being open, omit it as a source and fix the potential sites. A candidate i has an independent origin mark with probability f, independent of accessibility. In a realized map let \(R_i\) indicate a path from i to the receiver. A marked and accessible source certainly leaves recognizable evidence, regardless of any other sources. There is no competition, clock, mortality, erasure or motion in this model. All positions capable of relaying can themselves be marked. A closed vertex cannot be a successful donor in site percolation.

Write \(K=\sum_i R_i,\ \phi_i=E R_i,\ \mu=E K\). Use V as the largest possible number of accessible candidates, here the number in the undiluted geometric root component, excluding the receiver. Ignore other candidates with zero probability.

| Choice | Probability of no evidence \(S(f)\) | Mean successful count |
|---|---|---|
| One shared random map | \(E(1-f)^K\) | \(f\mu\) |
| An independent redraw of the map for each potential origin | \(\prod_i (1-f\phi_i)\) | \(f\mu\) |

Condition on the map(s) to obtain the first column. Linearity gives the second. An independent Bernoulli field on clusters is a standard device in percolation [H19](../../literature/notes/sky.md). This comparison is deliberately conditional on the same single-origin reach probabilities, including for sites that are hard to reach. No physical claim that either idealization applies to putative extraterrestrial systems follows.

For reach increasing in independent availability bits, sharing preserves or increases the probability of no evidence. Each factor \(1-fR_i\) is nonnegative and nonincreasing. With all other bits fixed, replacing independent copies of one bit by a common bit makes the product expectation at least as large. For two factors the difference is the product of their changes times the bit variance. Induct by combining nonnegative nonincreasing factors. Apply to each bit successively. In particular sharing only the final incoming links gives an intermediate null probability. This is the product-measure positive association argument. Fully shared paths can give equality, e.g. an independent star when each source uses a different edge. If a scheduler selects exactly one of two otherwise eligible routes uniformly, shared null \(1-f\) is *smaller* than the private \((1-f/2)^2\). The monotonicity premise matters.

An independent receiver gate of success probability g shared by all routes changes the null to \(1-g+gS(f)\). Independently resampling the gate for each private map multiplies each \(\phi_i\) by g. The mean in both cases becomes \(gf\mu\). Conditioning on an existing receiver, conditioning on a randomly open one and treating it as an untested trial can have different meanings.

## 2. Inversion of an ideal zero

For a specified significance level \(\alpha\in(0,1)\), issue the upper bound 1 after any positive record. After zero issue

\[
 U=\sup\{f\in[0,1]\colon S(f)\ge\alpha\}.
\]

Under the fixed model the chance of a bound below the true f is at most α. Such failure requires observing zero at \(f>U\), whose probability is then below α. This is a conservative one-observation frequentist procedure. It is not a posterior, nor does it give coverage over unknown model choice. In the shared experiment \(S(1)=a=P(K=0)\), with empty products equal to one. Thus \(U=1\) if and only if \(a\ge\alpha\). The same obstruction holds when only the independent bits controlling the last step are shared and can block every arrival together with probability at least α.

For a single shared gate open with probability \(1-a\) leading to M candidates we have
\[
 S_s=a+(1-a)(1-f)^M,\qquad S_p=[1-(1-a)f]^M .
\]
For \(a<\alpha\), \(U_s=1-[(\alpha-a)/(1-a)]^{1/M}\). At fixed a below α this is of order \(1/M\). If \(\alpha-a=\exp(-\lambda M+o(M))\), \(\lambda>0\), it tends to \(1-e^{-\lambda}\). For all \(a<1\), \(U_p=\min(1,(1-\alpha^{1/M})/(1-a))\). The private limit at fixed \(a=\alpha\) still vanishes.

## 3. Sharp bounds from limited summaries

Put \(b=1-a\). If \(b=0\) both nulls are one. Otherwise set \(x=\mu/b\in[1,V]\), \(j=\lfloor x\rfloor\), \(w=(x-1)/(V-1)\) when \(V>1\). Convexity on integers of \(k\mapsto (1-f)^k\) gives, conditional on positive K,

\[
 a+b(1-f)^j[1-f(x-j)] \le S_s(f) \le
 a+b[(1-w)(1-f)+w(1-f)^V].
\]
The lower law mixes the two adjacent integers bracketing x, the upper mixes 1 and V. For V=1 use \(1-bf\). The bounds are attained over count laws with the stated constraints.

Each marginal is at most b, since exposure requires \(K>0\). Log concavity of the factors' logarithms as functions of the marginal, or pairwise averaging, gives

\[
 (1-fb)^j[1-fb(x-j)]\le S_p(f)\le(1-f\mu/V)^V\le e^{-f\mu}.
\]
For the lower end, move mass between two interior marginals keeping their sum fixed until one reaches zero or b. Each such move away from equality reduces their product. A common event with probability b, on which the same j candidates are available and one extra candidate is available with probability \(x-j\), realizes the marginals. A uniform relabeling realizes the equal marginal upper end. Use limits when a factor vanishes. These are sharp over unrestricted activation laws. The extremizers need not belong to a particular percolation family or geometry. Knowing only V and μ, the private bounds also hold with \(b=1\), allowing \(j=0\) in the formula. Both endpoints are nonincreasing in μ. These inequalities avoid estimating thousands of small marginals individually.

## 4. Local calculation

The receiver is vertex 0 of an undirected distance graph. Independent sites or independent undirected bonds with probability p give \(a=(1-p)^{d_0}\). For a Poisson(m) number of attempts split uniformly across each sender i's \(d_i>0\) neighbors, independent thinning makes the directed arrows independent with probabilities \(p_i=1-e^{-m/d_i}\). Search **backwards** from the receiver. Isolation has probability

\[
 a=\exp\left(-m\sum_{i\sim 0}1/d_i\right).
\]

Replacing the senders' degrees by \(d_0\) would change the model. For homogeneous independent bonds, revealing an edge only on its first crossing into an unexplored region gives exactly the same set law as searching incoming independent arrows of probability p. This equivalence is for a single reachable set, without a claim of equivalence for all roots jointly.

For a proposed set A containing vertex 0, its probability of being exactly the set of vertices with a path to 0 is the product of

1. the chance all vertices in A reach 0 using only A,
2. the chance no outside vertex has an available arrow into A.

For independent sites, item 1 requires geometric connectivity and all non-root sites in A open, and item 2 requires all **distinct** outside neighbors closed. For directed links item 2 is the product of \(1-p_i\) **over crossing arrows** \(i\to j\), \(i\notin A,\ j\in A\). The bits checked are disjoint between items 1 and 2. For \(A=\{0,i,j\}\), let \(u,v\) be the probabilities of the direct links from i,j to 0 (zero if absent), and \(w_{ij},w_{ji}\) the two cross-link probabilities. The inner probability is
\[
 uv+u(1-v)w_{ji}+(1-u)v w_{ij}.
\]
Either both direct links work, or exactly one works and the other sender uses it. For an undirected bond the same partition works with equal cross-link probabilities. Sum over distinct connected A. [Implementation](../../genesis/near.py). The directed model uses the *full* degrees even for exterior senders. To compute \(P(K\le L)\), the geometric ball of \(L+1\) hops with the requisite bit probabilities suffices. Inferring degree-normalized probabilities from geometry alone may require one further hop.

Knowing \(a_k=P(K=k)\) through L and \(R=1-\sum_{k=0}^L a_k\) brackets the shared null with no simulation. For \(y=1-f\),
\[
 \sum_{k=0}^L a_k y^k+R y^V \le S_s(f) \le
 \sum_{k=0}^L a_k y^k+R y^{L+1}
\]
when \(V>L\). At large f the unresolved mass can have little effect. At small f the bound can be nearly useless. No claim that L=2 is a generally sufficient truncation.

## 5. Simulation error

The predeclared primary analysis uses the exact atom a and the histogram conditional on \(K>0\). Given the number n of positive observations, their values are iid from the conditional law. We include 98 stochastic settings, each with 16,384 maps. For per-setting error \(e=.01/98\), set
\[
 \epsilon=\min(1,\sqrt{\log(2/e)/(2n)}).
\]
Use 1 for no tail draws. The Dvoretzky–Kiefer–Wolfowitz–Massart bound [M90 via R24](../../literature/notes/sky.md) and a union bound give 99% simultaneous simulation coverage under the iid sampling model. Specifically, the empirical conditional CDF plus or minus ε, clipped to [0,1] with support endpoints enforced, gives two ordered count distributions. Apply the exact atom separately. Stochastic order bounds every decreasing null expectation, simultaneously at **all f**, and in reverse order bounds the mean. Then invert the null bounds, or use the mean interval in §3 and invert. The same event suffices for these operations. Deterministic cases are solved directly. Pseudorandom streams and floating-point arithmetic implement the idealization. The 99% statement concerns Monte Carlo sampling only.

The follow-up fixes \(a_0,a_1,a_2\) instead. Conditional on the number of remaining observations, use either DKW as above or two-sided binomial tail inversion at selected conditional CDF thresholds (every integer from 3 through 16 then 24, 32, 48, 64 etc below V). Allocate e equally to the thresholds and each threshold's error equally to both tails. For x successes of n the lower bound is the \(e'/2\) quantile of Beta\((x,n-x+1)\); the upper is the reflected quantile with failures in place of successes. Set missing extreme endpoints to 0 or 1. Between tests the smallest feasible CDF steps at each threshold and the largest can jump immediately after the previous threshold. Monotonicity and the support give the completion. Retain the deterministic lowest and highest support values for the entire unresolved tail when n=0.

The primary and each follow-up have **separate** nominal simulation coverage. No averaging, intersection or post-selection of narrower bands with a joint 99% claim. The .05 observation rule is a different probability statement again. With a simulated bound, a further allowance is needed for failure of the simulation coverage if combining errors. A valid model for the observations remains essential.

[What changes as more sites are included?](treezero.md)
