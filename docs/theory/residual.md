# H4i · Decomposing finite passage errors with predictable controls

[Question](../../research/design/H-parts-residual.md) · [Growing diversity](growing-parts.md) · [Homogeneous mean](saddle-mean.md) · [Later analysis of a changing schedule](scheduled-mean.md)

## The comparison

At balanced shares in a complete multipartite read graph, \(1-1/h\) of the old marks are readable to a user, with h parts. The source is chosen so the product of this fraction and the gain from a readable mark equals the critical reinforcement \(B_*\). Departures of current and previous part shares from uniformity are \(z_t,z_{t-1}\). Their inner product subtracts from the readable fraction.

Let \(K=m^3,\ h/m=\gamma\), a fixed positive ratio. H4g gives a deterministic approximation to the inner product, \(m^{-2}m_\gamma(s)\), at \(s=t/(D m)\). The single-label **scheduled chain** at update t instead uses
\[
                 B_t=B_*[1-m^{-2}m_\gamma(t/(D m))].
\]
It retains the one-step delay, stochastic tickets and placement, physical low threshold and subsequent extinction. It has no evolution of relative shares. Even the coefficient multiplying the approximated departure differs from the full chain's \(B_*/(1-1/h)\). This reproduces the leading drift without incorporating a partial finite correction.

If F and S are the mean low times of the full and scheduled process and P the H4g prediction in updates, then
\[
                            F-P=(F-S)+(S-P).
\]
The first difference includes all effects of approximating composition, including differences in lagged-share moments, correlation with passage and changes in variance. The second includes discrete delays compared with diffusion exit and the choice of terminal density. The decomposition is an identity. The signs, magnitudes and capacity dependence require calculation.

## A centered measurement

Before a step let X and Y be total current and previous counts and \(X_i,Y_i\) their totals by part. Write V for viable tickets, H for distinct seats filled at first and J for additional seats obtained through retries. In H4g the expected number of useful assignments is
\(A=(XY-\sum_i X_iY_i)/K\). In the schedule use the equivalent \(A=(XY/K)B_t/B_*\) with the critical marked law. If a is the blank mean and b is the excess marked mean (full graph's chosen gain or the schedule's \(B_*\)), then \(\bar V=a X+b A\) is the conditional expectation given the past.

Three centered variables are
\[
 R_1=V-\bar V,\qquad
 R_2=H-K[1-(1-1/K)^V],\qquad
 R_3=J-(K-H)[1-(1-\eta/K)^{V-H}].
\]
For the third term a remaining seat is missed by all \(V-H\) potential retries with the indicated probability conditional on V and H, **before** drawing the retry count. The occupancy increments need not be independent. All three residuals have conditional mean zero given the pre-update state.

Let \(u=\bar V/K,\ d=e^{-u},\ f=\exp[-\eta(u-1+d)]\). Linearizing the occupancy maps gives the innovation proxy
\[
                     Z=d f[1+\eta(1-d)] R_1+
                           f(1-\eta d)R_2+R_3.
\]
For zero retries this reduces to \(dR_1+R_2\). Since the coefficients are predictable, the mean identity does not depend on the accuracy of linearization. Use expected remaining time U of the angular limiting problem in scaled units. Set
\[
  x=\frac{m[(X-K\theta)+\beta(Y-K\theta)]}{K(1+\beta)L},\qquad
  w_t=\frac{D m^2}{K(1+\beta)L}\frac{U_z(s,\arctan x)}{1+x^2}.
\]
This derivative with respect to one site's contribution to X is evaluated before the update. For hitting time T include the crossing step, so \(t<T\) is known before drawing update t in zero-based numbering. For the ideal chain
\[
                       E \left[T-\sum_{t<T}w_t Z_t\right]=E T .
\]
At fixed K the lookup weights and all counts are bounded per step. The mean lifetime is finite because the probability of all attempts failing has a positive lower bound for fixed K. Thus the sum is integrable and conditioning term by term suffices. Safety limits in the programs cause failure and do not truncate histories for analysis.

## Numerical checks

The backward solver uses the [angular generator](parts-numerics.md). At time 20 set the value to the constant-penalty mean for the eventual penalty. Step toward zero with the same midpoint-frozen, two-stage implicit rule with unit source, using 768 angular intervals and 96 steps per unit. Tabulate finite differences with respect to angle, including one-sided endpoints, and interpolate bilinearly in angle and time with the last time slice held constant beyond 20. This approximation may affect gain. It cannot change the zero conditional mean in ideal arithmetic. The forward forecast grid was separately refined.

[Tests](../../tests/test_parts_residual.py) compare to forward integration, check that recording controls leaves all recorded observations unchanged, and reuse identical draws against the homogeneous sampler when the schedule vanishes. In that comparison hitting times and first-step counts must agree exactly. Control values may differ because the angular lookup differs. The H4g remeasurement checks all archived first draws, crossing times and share summaries including dates after extinction. Floating-point log1p and expm1 reduce cancellation in stage expectations. Numerical centering and the accuracy of all random variate generators remain limitations.

## Analysis

Report raw and adjusted sample means with standard errors at the level of independent histories. Gain is the square of the standard-error ratio. Combine SEs for F−S in quadrature because the simulations use independent streams. For an unweighted slope including a fitted intercept, take \(x_i=\log K_i\), \(w_i=(x_i-\bar x)/\sum_j(x_j-\bar x)^2\). The slope is \(\sum w_i y_i\) and its simulation SE is \((\sum w_i^2 SE_i^2)^{1/2}\). Slopes between components are dependent because they share terms. An error in the diffusion mean contributes a deterministic term proportional to m and does not enter these SEs. Tables include the effect of changing the finest forward grid to its predecessor. The later spatial series [H4j](scheduled-mean.md) provides a separate comparison.
