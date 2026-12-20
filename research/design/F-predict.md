# F5d · Holdout across finite capacities on the joint scale

20 Dec 2026 16:12 UTC. [F5a](F-time.md) finite results were used in selecting the question and interpreting the [joint limit](../../docs/theory/joint-limit.md). [A separate numerical study](F-numerics.md) concerns a correction in that limit. Here use new streams and **new** combinations of size and copying error. Freeze analytical and numerical forecasts before generating finite draws. The aim is predictive accuracy inside a stipulated synthetic mechanistic family, not astrophysical inference.

## Cases

Use powers of two 14,18,22,26 and \(h=\mu K^{1/4}\) equal to 1/16,3/16,7/16. Drop only cases violating the established .02 limit. At each retained point use these starts.

* All K occupied with both settings positive at every position.
* All K occupied with independent fair pairs.
* Exactly \(H=\sqrt K\) occupied with a three-to-one mixture of matching positive and matching negative pairs. For each component assign the nearest integer to \(t_0\) times its count a valid matching mark. Other marks are blank. This third start deliberately prepares two components, not an iid population.

The first two starts use blank marks. In each of 33 cells use the [schedule](../../configs/crossover.json). Set reservation to the analytic critical value at the actual error. Record every extinction time and counts by type at the scheduled checkpoints.

## Competing forecasts

1. **Scalar.** Use the fixed-error approximation of F5a including its exact finite-error variance, capacity-independent limit from full occupation, and projected size for the third start.
2. **Joint.** Use the two-type SDE with \(\eta=d h^2\) and zero-error coefficients as stated in the joint theorem. For the third start use the limiting initial pair (.75,.25). Predictions are shared across capacities at a particular h and start.
3. **Adjusted joint.** Project the actual finite-error quadratic drift on the even and odd linear modes. In the normalization with even coordinate A for unit mass and odd coordinate B for unit writer moment the quadratic truncation is
\[
 A'=A-c_\mu A^2+b_\mu B^2,\qquad
 B'=(1-g)B-a_\mu AB .
\]
Use the scale \(r_\mu=\sqrt{(c_\mu-a_\mu)/b_\mu}\) so that the drift for \((A\pm B/r_\mu)/2\) has the symmetric competitive form of the SDE. In the notation of [the exchange proof](../../docs/theory/exchange.md) substitute \(c=c_\mu,\ b=c_\mu-a_\mu,\ v=\sigma^2(\mu),\ \eta=gH\). If \(c_\mu>a_\mu>0,\ b_\mu>0\) fails, report absence of this approximation. For dense cases use the corresponding common or fair entrance. For the third case project the actual launch into these coordinates and report failure if any amplitude is negative. Reconstruct the predicted normalized writer difference by multiplying the SDE difference by \(r_\mu\). This is a **heuristic finite-error correction**. In particular the projected stochastic covariance need not equal the independent square-root ansatz away from zero error. The quadratic formulas were inspected at .0005,.001,.003,.005,.01,.015,.02 before this decision. No lifetime coefficients will be fitted.

For both two-type forecasts estimate the mean by the scalar potential plus the occupation excess from equation (2) of the exchange proof. Record the direct mean and its standard error as a check. Nominal time step and entrance controls are in the configuration. Use an independent stream for each distinct SDE forecast. Use the exact split critical noise law, no fixed stopping horizon. Archive the predictions and marginal Monte Carlo errors, not the SDE paths. The process-level raw archive of finite draws is the main outcome.

## Scoring

The primary outcome is mean lifetime divided by H. Compare models by mean and maximum absolute error, weighting each cell equally, and by error within each capacity and opening. Also report mean absolute relative error (divide by the finite observed mean), differences in excess of 1.96 combined Monte Carlo standard errors and individual residuals. The repeated joint predictions induce correlations across capacities. These error measures describe the finite design and no independent-sample test across cells will be used. Expect a large advantage for joint over scalar prediction in the common launch at the lowest h, and a smaller one for fair settings. The fixed-error correction may help at higher error, with no guarantee in the third start.

Compare two-type predictions for survival probability, mean activity in H units, mean absolute writer bias and mean signed writer bias at time \(10H\) and all other checkpoints. Bias is the writer difference divided by current activity and is assigned zero after extinction. Also give live-only estimates as descriptive columns. For each of these four primary checkpoint observables compute unweighted mean absolute error across the same cells, with individual Monte Carlo errors. No selection on surviving histories for quantitative scoring.
