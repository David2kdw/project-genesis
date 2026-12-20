# H4d · Can we get a probability in the transition region?

20 Dec 2026 21:08 UTC. After the [moving-gap bounds](../../docs/theory/moving-gap.md) and [interval calculations](../../results/moving/certificate.csv). No new subcritical prism simulations, though the independently designed critical graph study with a prism at tangency is under way. The net coefficient on log-log capacity changes sign with the setting in each graph. Even when nonzero its magnitude in the examples is too small for the sign alone to be a useful finite-size forecast.

Restrict to a triangular prism, six labels in two triangles linked by a matching. Assume a single common interpretation. All nonuniform modes except the signed shift in mass between the two triangles are neutral or stable. There is a deterministic invariant slice with equal shares within each triangle. Starting with uniform marks but signed imbalance s on the current layer, look for the smallest s separating positive limiting activity from collapse. Call it \(s_c(\Delta)\). Determine whether it is of order \(1/l_N\) in [the notation of H4c](../../docs/theory/moving-gap.md).

Proposed transfer. The signed imbalance has leading stochastic amplitude approximately \(\sigma Z/\sqrt K\) in units of the deterministic initial perturbation, for \(\sigma^2=6 H_\mu/(r^2-1)\) and standard normal Z. Perhaps the probability of long persistence on the graph is
\[
                   2\Phi(-s_c(\Delta)\sqrt K/\sigma)+o(1).
\]
This would cover the bounded transition region even if additional constant-order terms in the deterministic log gain fail to converge. The formula relies on the full deterministic separating value. Simply evaluating an amplitude at the low density threshold could misstate the outcome when feedback on density matters.

Try to compare the full stochastic process at an earlier date near half of N with a deterministic curve from a random initial signed tilt, propagating their difference in units of the exact gain until a fixed number of steps before the low edge. Use monotonicity within the invariant slice to control limiting states whose initial amplitudes stay separated from the exact cut. The time needed after separation and the risk of large late noise require proof. Design a finite test only after analyzing the cut and attainable values. The proposal is specific to a single growing direction with an invariant two-class subspace. There is no reason to persist with it if the comparison fails.
