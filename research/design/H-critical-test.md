# H4b · Two pairs of matched graphs at tangency

20 Dec 2026 20:56 UTC. [Proposed general result](../../docs/theory/critical-graphs.md) and [initial question](H-critical-graphs.md). The [H4 homogeneous samples](H-saddle-test.md) are running, including three larger-K settings partially inspected for control behavior. None of the four critical graph scenarios has yet been simulated. The 36-label pair was previously tested at a fixed source setting strictly below the balanced threshold. A linear estimate for its largest capacity here places the median crossing of .1 imbalance near 699 updates and of .25 near 884.

## Tests

Use **the same source and operations within each pair**. Tune to exactly \(B_*=b\rho\) independently of K. Prepare equal counts per label at the rounded tangency on both dates. The eight-symbol rule has setting .15, reset .97 and delivery probability .99.

* 36 labels, degree 33, one visit. Use triples and squares from H3d, with largest contrast eigenvalue zero and +1 respectively. Squares have nine growing directions.
* Six labels, degree three, all losers retry once. Use the complete bipartite graph with two equal parts and the triangular prism with two triangles and a perfect matching between them. Both are connected with diameter two. The prism has one growing direction, the difference of the two triangles.

Use K = 8,000, 64,000, 512,000, 4,096,000, 32,768,000 and 125,000,000. Draw **512** independent histories per graph and capacity (12,288 total). The scaled time unit is \(D K^{1/3}\) updates. Observe all arms at rounded multiples 1, 2, 4 and 8. Record first time at or below half tangency density ("low") and at zero. For positive contrast graphs stop at the last observation and explicitly censor both outcomes there if not reached. Continue the others until extinction, extending any safety bound if needed. A preserved positive count does not by itself establish exponential survival.

Primary comparisons are the **unconditional probabilities not yet low at 8 units** for the two graphs within each pair, by K, with pointwise uncertainty. For the nonpositive cases compare the mean, variance and Laplace transforms of the scaled low time and full lifetime to the scalar center predictions at \(\lambda=0\). Also compare rates not yet low at the four observation horizons with deterministic numerical inversions of the diffusion transform. Compare fitted absolute deviations of mean low time relative to the leading clock with the growth scale of the mean only descriptively. No claim here that the scalar additive expansion is proved for graphs.

## Mechanism

In each positive-mode graph, define amplitude \(s=\sqrt k\|\Pi_E(p-\boldsymbol{1}/k)\|\) for the leading space E. Time the first **live** observation after an update with amplitude at least .1, .25, or \(.20(K/512000)^{-1/8}\) respectively. Also record first entry into \(n,m\ge\theta\), \(e,G\ge \rho+(1-1/\omega-\rho)/8\) where \(\omega\) is graph clique number. These latter conditions are sufficient for deterministic persistence in these scenarios. They do not guarantee stochastic persistence. Examine ordering of events, competing low crossings, failures after entry and actual exposures and densities at crossings. The event can occur after the low crossing. No mechanism estimate will condition solely on endpoint survival.

The early prediction for any of these amplitude cutoffs d is
\[
 \Pr(\tau_d\le t)\ \simeq\
 \Pr\left(\chi_{\dim E}\ge
   d \sqrt K/(r^t\sqrt{k H_\mu r^2/((2r-1)^2(r^2-1))})\right)
\]
using (7) in H4b with one-step share variance \(H_\mu\). This omits density shifts, nonlinear saturation and losses. Only the shrinking cutoff controls the small-radius error asymptotically and its convergence may be slow. Compare empirical **unconditional**, censored-by-horizon incidence at the predicted median rounded upward and at the 10th and 90th percentile dates, also rounded up. If the predicted date is negative, score the forecast CDF at date zero instead. Check mean slopes versus log capacity for the largest three sizes only if all corresponding hitting times are observed, using \(1/(2\log r)\) for a fixed cutoff and \(3/(8\log r)\) for the moving cutoff. Keep the tiny and large K failures. Use [the H3d](../../experiments/regular.cpp) grouping rule or a direct mark table, with independent small-law and grouping checks before using a new kernel.
