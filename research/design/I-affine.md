# I4m · Can finite certificates be made informative?

21 December 2026, 00:31 UTC, after the [I4a grid](../../results/visit_equal/limits.csv). At \(e=10^{-4},m=512,n=10^6\), exact population ambiguity gives risk \(5.1\times10^{-9}\), the explicit reduced pair \(2.15\times10^{-5}\), and our polynomial upper bound .138. This is too wide a bracket. Most cells in the experiment need stronger finite tools. The basic minimax-affine comparison has a clear precedent in [PW](../../literature/notes/intervals.md). Use a tailored quadratic upper objective with computational certificates.

Take \(P_u\) the m-bit count distribution, \(f(u)={\bf1}_{u=0}\), and affine zero-mass score \(a+g(Y)\). Let
\[
                 V=\min_{a,g}\max_{u\in\{0\}\cup[e,1]}
                    \big[(f(u)-a-P_u g)^2+P_u(g^2)/n\big].
\]
The worst population risk of the average is bounded by V. For an optimal distribution w over active points, the residual r has w mean zero by the free intercept. Also \(\sum w_i r_i P_i\) is the marginal count law multiplied elementwise by g/n. Tilting w by \(1\pm c r/\sqrt V\) puts the target values \(2c\sqrt V\) apart and the count laws have affinity at least \(1-(1-\sqrt{1-c^2})/n\). A two-point Bayes squared risk is bounded below by squared half-separation times squared affinity by Cauchy–Schwarz. Try \(c^2=1/2\) to get \(R\ge V/4\) uniformly. Check antecedents before attributing any part of this construction.

Use the grid in I4a. Optimizer need only propose numbers. A lower bound can always be verified for any pair of explicit finite laws at allowed probabilities, via their count-law affinity. Use integer arithmetic or safe interval enclosures at the endpoints. An upper bound requires controlling the whole continuous interval: after positive counts in a short prefix the zero-mass statistic may be set to zero so that its bias and second moment reduce to a polynomial in odds times a binomial factor. Try exact Bernstein subdivision or monotone interval bounds with a certified tail. Validate against small unconstrained optimizations, include any lower/upper crossings as failures. Archive enough information for an independent verifier.

Design after looking at the previous grid, before computing this optimum. Keep full and reduced Chebyshev reconstructions as independent controls even if confidence in their finite utility is poor.
