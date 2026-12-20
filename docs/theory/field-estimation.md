# I3 · Distinguishing candidates, likelihood bounds and coverage

[Field examples and code](../../results/field/README.md) · [Exact moment bounds](field-moments.md) · [Reading notes](../../literature/notes/intervals.md)

Each histogram \(h_0,\ldots,h_m\) records how many of n sites had k positive visits. For the likelihood and uncertainty analysis, model each site as an independent draw from the same population with its own \(U\sim G\). Visits are independent given U with probability U of a hit. The data lack dates, so these assumptions cannot be checked by reconstructing site sequences. The *observations* here are real summaries. The *laws* evaluated on them are hypothetical.

## 1. A positive-series likelihood and a global upper bound

Write \(f_k(u)=\binom mk u^k(1-u)^{m-k}\). For any G the per-site count probabilities are \(p_k=\int f_k\,dG\). Use \(\ell=\sum_k h_k\log p_k\) in nats. We omit only the multiplier counting permutations of the n sites, retaining the binomial coefficients within each site. The four-parameter model has a mass \(1-\psi\) at zero and a remaining probability \(\psi\) distributed as \(U=1-\exp(-a)(1-q)^J\), \(J\sim\operatorname{Pois}(b)\), \(a=q\mu(1-c),\ b=\mu c\). We sum nonnegative contributions over J in search. Differentiate with respect to b by the forward Poisson difference, with respect to a by differentiating the binomial term, and with respect to q at fixed a by multiplying the a derivative for count j by \(j/(1-q)\). At \(q=1\) only the j=1 boundary term contributes to this one-sided q derivative.

The search box, starts and termination diagnostics are in [field_fit](../../experiments/field_fit.py). Positive series truncated at J=84 are used only to locate candidates. With \(b\le12\) the omitted probability is at most \(e^{-12}12^{85}/85!\,/\, (1-12/86)\), by stochastic ordering and the bound on successive terms. The proof of the reported likelihood gaps does not require truncation, a global optimizer, a Hessian approximation or even parameter stationarity.

For **any strictly positive vector** v of the right length the tangent inequality for log gives
\[
 \ell(G)\le \sum_k h_k\log v_k-n+
        \sup_{0\le u\le1}\sum_k (h_k/v_k) f_k(u).                    \tag{1}
\]
For each series we seek a useful v by optimizing finite mixtures with free locations and weights. The resulting decimals need not even sum to one for (1). The final sum is a Bernstein polynomial with coefficients \(h_k/v_k\). Its value is bounded above by the largest coefficient on each subinterval. To subdivide at a midpoint, take successive pairwise averages, collecting the left and right edges of the coefficient triangle. The identity follows by considering m independent Bernoulli draws whose common success probability is halfway between two endpoints, or by repeated linear interpolation. The [verifier](../../experiments/field_bounds.py) rounds each mean up on an integer lattice. It keeps a maximum over all final subintervals including any closed early, so the stopping rule can affect tightness but cannot invalidate the bound.

Separately evaluate the likelihood of each **decimal candidate** by outward intervals. Compute \(V_i=1-\psi+\psi\exp[-ia-b(1-(1-q)^i)]\), then each \(p_k=\binom mk\sum_{j=0}^k(-1)^j\binom kj V_{m-k+j}\). The large alternating terms would require care in ordinary floating arithmetic. Here [I2's interval construction](zero-visits.md) with one extra square for the exponential suffices. Logs are checked after positive probability bounds. Subtract the lower log likelihood from (1) to bound the possible improvement uniformly over every G, including unsearched parameters. An upper gap at most 2 certifies relative likelihood at least \(\exp(-2)\) compared to the best mixture. A larger reported upper gap is inconclusive. This is a descriptive fit criterion. The reference likelihood, empirical sampling model and uncertainty guarantees are distinct.

## 2. Finite-sample bounds simultaneously over floors

Let \(K=\#\{Y>0\}\), \(A=\sum Y\), \(p=P(Y>0)\), \(s_j=P(Y=j\mid Y>0)\). Define \(\pi=P(U>0)\). Assume nonzero U are at least e. For \(m\ge2\),
\[
 p\left(1+\frac{m-1}{2m}\frac{s_1^2}{s_2}\right)
 \le \pi \le
 p\min\left\{\frac{1}{1-(1-e)^m},
              1+\frac{1-e}{me}s_1\right\}.                        \tag{2}
\]
Cap the upper bound at 1, using 1 without a floor. If \(p=0\) then \(\pi=0\). If \(s_2=0\), \(s_1=0\) and use zero for that ratio. To prove the lower bound apply Cauchy–Schwarz on \(U>0\) to \((1-U)^{m/2}\) and \(U(1-U)^{(m-2)/2}\), obtaining the usual singleton-to-doubleton correction to the positive fraction. For the upper bounds use \(P(Y>0\mid U=u)\ge1-(1-e)^m\) when \(u\ge e\), and
\(P(Y=0\mid u)\le (1-e)P(Y=1\mid u)/(me)\) on this same set. The first upper uses total positive sites. The second can improve it when few are singletons.

To obtain a finite-sample simultaneous region, allocate \(\alpha=.05/36\) to each of six one-sided limits in each of six series. Use exact binomial tail inversion (Clopper–Pearson) for p in each direction from K out of n, for \(s_1\) in each direction and for \(s_2\) above from \(h_1,h_2\) out of K conditional on K. If \(K=0\), use trivial conditional limits. Substitute in (2) in the conservative directions. These bounds cover *all* compatible floors simultaneously since the random bounds on p and the two s values are independent of the choice of e. This refers to simultaneous confidence, not statistical independence of the estimated quantities. The candidate table also contains a simpler separate one-sided bound on p at \(.05/6\), not part of this joint region.

An initial five-limit construction gave no formal exclusion of large floors, even where these would predict many hits per positive site. The final sixth limit uses \(A\mid K\). Among positive sites, under the model the count at each site is a mixture of binomials conditioned to be nonzero, with the mixing law tilted by the chance of positivity. The positive binomial laws are stochastically increasing in u by monotone likelihood ratio. Thus conditional on K the total A stochastically dominates the sum of K independent positive binomials at e. This holds by first conditioning on which K sites were positive. Invert the lower-tail test
\[
 P_e\!\left(\sum_{i=1}^K Y_i^+\le A_{\rm obs}\right)\le\alpha
\]
to exclude implausibly high floors. The tail is decreasing in e, so the inverted rule gives one upper confidence limit for the largest lower bound on nonzero U (the essential infimum among positive sites). With no positive sites or all possible hits, report 1. We [convolve](../../experiments/field_floor.py) the positive conditional law and use scalar root finding. A joint region at a given e is empty when e exceeds this ceiling or when the lower mass bound exceeds its upper. A floor that passes has not been validated as true.

A union bound gives at least 95% coverage of all six series and their true pairs in the stated sampling experiment, allowing dependence **between** series. Within each series iid sites are required. Numerical beta quantiles and the polynomial tail root use ordinary floating arithmetic. A region based on these nominal probabilities can fail under spatial dependence, effort imbalance or a change of sampling unit. Neither the empirical bands nor the parametric likelihood fits establish that any of the source studies satisfy this working model.
