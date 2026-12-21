# I4a · Finite numerical comparison at equal exposure

21 December 2026, 00:26 UTC. Extension of the [I4 trial plan](I-visit-trials.md). No numerical experiments in this component yet.

Take n in 100, 10,000, 1,000,000 and 10,000,000,000 and m in 4,8,16,32,64,128,256,512,1024,2048,4096 with e in .01, .001 and .0001. Archive exact rational bounds with outward decimal summaries. Compare the finite-sample difficulty with the ambiguity from a population count distribution, which assumes infinitely many fields. The experiment measures eligibility of an exogenous distribution of detectable probabilities.

For lower bounds use (a) the pure zero-versus-one submodel, (b) exact population ambiguity and (c) moment matching on reduced intervals. Try degrees k≤64, b up to \(k/m\) on a rational grid of constant factors. For the lower bound on overlap use the first nonzero binomial term times a geometric tail bound. Look for improvements on the crude analytic choice \(k=\lceil2\log(2n)\rceil, b=k/(32m)\). Include high-precision reconstruction of a few pairs and their actual count laws, with a second precision check. Distinguish mathematical agreement of moments, numerical roundoff, distance upper bounds and measured numerical discrepancies.

For upper bounds try the polynomial
\[
 (1-u)^{m-k}\,T_k((b+e-2u)/(b-e))/(1+T_k((b+e)/(b-e)))
\]
as a conditional mean for a zero-mass statistic. Convert to a count score by a homogeneous recurrence using integers. With \(k\le m/2,\ b\ge k/m\), the tail \(u>b\) should be controlled using \(T_k(x)\le(2x)^k\). For full intervals also include k=m. Compare variance bounds using the range of coefficients. Include a shrinkage to 1/2, a constant, and a rule based only on the fraction ever detected. Check whether the degree giving best population error has disastrous variance under realistic sample sizes. Evaluate the variance itself under eligible uniform U on [e,1] or another stated reference if convenient, without claiming that a loose upper bound alone implies a poor estimator. No random parameter priors or new empirical data.
