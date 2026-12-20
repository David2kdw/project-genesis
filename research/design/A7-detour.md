# A7 · Can any fixed sample of successful worlds suffice?

Exploratory extension after A6. The trigger is the bias at d=0.11. Distinguish pointwise identification under a known exponential closure rate from a uniform finite-sample guarantee over unknown dynamics.

1. Construct two continuous-time networks on the **same** four states with a common closure hazard of 1 and no intrinsic permanent traps. Conditional paths should differ only on a branch of probability ε, while eventual success differs by a factor approaching ten. Use ε between 0.1 and 10⁻⁸. Verify analytically and against reconstructed rates. Give an upper bound on any equal-prior classifier with N successes and a lower bound for estimation error.
2. Challenge the bound with the best full-path test for these two simple models. The observable sufficient statistics should be the number of branch visits and their total duration. Evaluate exact accuracy by conditioning on a binomial count and using gamma distributions. Check with an independent Monte Carlo sample. Compare to an external population sampled without success filtering.
3. State explicitly what would have to be known in addition. Construct a confidence interval for the success fraction given an upper bound on the no-closure tail. Check coverage against the original phase-type example for different clipping times and evaluate misspecified bounds. No data-driven choice of clipping time without multiplicity correction.

Numbers chosen to illustrate the theorem are artificial, not parameter estimates.

### A7b · analytical extension before numerical checks

While designing the clipping test I obtained a candidate minimax rate for an entire **nonparametric** class. Suppose U is an intrinsic hitting time, C is independent exponential closure at known rate d, and P(U>t) ≤ B exp(−γt). The clipped inverse at horizon log(n)/(d+γ) should have worst-case expected absolute error of order n^(−γ/(γ+d)) for γ<d, sqrt(log(n)/n) at equality, and n^(−1/2) for γ>d. For the lower bounds, compare a rare late mass with an immediate arrival, a truncated linear perturbation of a Pareto selected weight at the boundary, and a regular two-mass submodel above it. These are proof ideas, not simulated observations. Check the boundary calculation independently by integration. Look for precedent in biased sampling and heavy-tail estimation. Do not assert priority.
