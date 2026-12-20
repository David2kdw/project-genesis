# C4h · Growing the horizon at fixed confidence

20 December 2026 UTC. Motivated by [C4g](C-scarce.md). The local exercise suggests a sharp effect of the probability of being *isolated*. But many large networks can keep the observer in a small finite component with appreciable probability even when it has an open neighbor. In C4g the infinite-horizon question remains open. This calculation studies a solvable family rather than extrapolating the nearby catalogue.

## Analysis before numerics

Consider increasing numbers of eligible donors, an open root, no deadlines, and shared incoming paths. Each donor independently marked with probability f. Suppose the limiting count K can be infinite. Let q denote the probability of finite reach, a its probability of zero. With a < α, I expect the upper endpoint from a null at level α to stay positive if q > α, and to vanish if q ≤ α. At q = α the scaling need not be the reciprocal of mean exposure.

On a regular b-ary rooted tree every edge available with probability p, the null through depth n is the nth iterate starting at 1 of

\[
 H_f(s)=(1-p+p(1-f)s)^b .
\]

Fix α=.05. Compare with the private-map limit at the same per-depth success probabilities. Test b=2,3,8. In the supercritical regime m=bp>1, q is the smaller fixed point of H_0. Three relevant p values are 1/b, \(p_0=1-\alpha^{1/b}\), and \(p_*=(1-\alpha^{1/b})/(1-\alpha)\). I expect a vacuous endpoint until p exceeds p0, a constant positive limit until p reaches p*, and a decay exponent log(m) above p*. At p=p*, I predict the sum of two delay times

\[
 n=\left(\frac1{\log m}+\frac1{|\log H'_0(q)|}\right)\log(1/U_n)+O(1).
\]

This is a hypothesis about the root of a probability law, not the ordinary extinction threshold. It comes from leaving the unstable upper fixed point and approaching the lower one. Quantify the effect of treating a rounded p as exact at this special point. Compare with a simple gate whose failed state still exposes k fixed sites. A finite-depth calculation must use enough precision that the comparison is meaningful. Check small trees by enumeration or matching an independent recurrence. Do not identify a tree with an embedding of a galaxy at fixed spatial density.

Check precedents on marked clusters, supercritical branching and lower deviations. All novelty claims withheld.

## Extension before running the grid

The two time scales appear to apply to *any* nondegenerate Galton–Watson offspring generating function of finite second moment at extinction q=α in (0,1). In the notation of [Fleischmann & Wachtel, Eq. 8](https://arxiv.org/abs/math/0505683v1) the predicted exponent is \(a \log m/(1+a)\), where \(a\) here is the Schröder exponent. Their lower-deviation study is about counts in one generation. The present problem uses counts accumulated over generations and an inverse probability. Avoid claiming novelty of the dynamical argument.

For the binomial tree, set \(A=\log m_*\), \(B=|\log H'_{0,*}(\alpha)|\), \(c=AB/(A+B)\). If \(p_n=p_*\pm\exp[-\eta n+o(n)]\to p_*\), I predict \(-\log U_n/n\to\min(\eta,c)\) from below, and \(A(1-\eta/B)\) for \(\eta<c\) or c otherwise from above. At \(\eta<c\) from below, compare U to its limit with p fixed at the current value. Numerically check half the crossover speed and twice the crossover speed. Compare b=2,3,8 and depths up to at least 256 using high precision with computed endpoint brackets. Simpler illustrative cases can be evaluated directly. These are checks of formulas and numerical stability, not a fit to observational data.
