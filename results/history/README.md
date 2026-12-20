# Experiment A · selected histories

Run `OPENBLAS_NUM_THREADS=1 python -m experiments.history` at the repository root. The [plan](../../research/design/A-history.md), [parameters](../../configs/history.json), [network](../../configs/world.json) and [derivations](../../docs/theory/selection.md) specify this experiment. All probabilities refer to hypothetical sites starting empty unless otherwise noted. “Timely” means first reaching joint at or before model time 12. Eventual means before permanent closure even if after time 12.

## Checks of the exact ambiguity

| Relative eventual odds | Timely | Eventual | Timely among eventual | Mean time among timely |
|---:|---:|---:|---:|---:|
| 0.1 | 0.02555 | 0.03763 | 0.67902 | 6.17959 |
| 1 | 0.19086 | 0.28108 | 0.67902 | 6.17959 |
| 10 | 0.54072 | 0.79633 | 0.67902 | 6.17959 |
| All rates × 1.8, unaltered odds | 0.25326 | 0.28108 | 0.90101 | 4.76114 |

- [Passage](passage.csv) compares augmented matrix exponentials to integration of flux into the mark. [CDF](cdf.csv) reports joint and conditional probabilities. [Likelihood](likelihood.csv) checks a path-density identity over 2,500 directly simulated paths per row of the above table. The maximum log residual for the three odds examples, including censored endpoints, was below \(8.1\times10^{-15}\). The control leaves eventual success unchanged but changes the successful trajectory law. Its likelihood ratio varies even for the same endpoint.
- [Simulation](simulation.csv) covers 200,000 unselected and 50,000 conditioned worlds per model, generated independently by uniformization. The largest absolute discrepancy from a reference probability was 1.67 Monte Carlo standard errors. The largest conditional mean discrepancy was 0.91 such errors. Reported z scores are diagnostics of code, not tests of an astronomical hypothesis. The proof, rather than these small residuals, establishes equality.
- [Routes](routes.csv) shows that among timely hits the predicted fraction immediately following the response-only state is 0.51346 for all three odds settings. The remainder enter from a shared-store state. Conditioning on success is not the same as forcing one route.
- [Mixture](mixture.csv) starts half the worlds empty and half in commons. Among timely arrivals the empty-origin fraction changes from 0.2084 to 0.3926 across the extreme tilts. The fixed-start theorem cannot be applied to an unstratified mixture without reweighting.

## Nearly indistinguishable chronology

[Serial](serial.csv) gives exact single-sample equal-prior classification accuracy, its upper bound for 100 iid histories, and the distance and its KL counterpart for equal serial rates versus uniform ordered opportunities. Distances are for the **selected** sample. For n=4 and z=0.1, timely completion probabilities in the two populations are about 0.00000385 and 1. Even given exact dates of all four changes, the best possible one-history accuracy for this pair is about 0.5033. At z=10 it is about 0.8641.

[Gaps](gaps.csv) checks 100,000 uniform histories per n. The simplex of n+1 gaps with each gap at least half its mean has side lengths rescaled by 1/2 after translation, hence volume fraction \(2^{-n}\). For four events, 93.75% of such histories should have a gap shorter than half the mean, and 93.858% did. Includes the gaps from the start and to the end of the window. This regularity argument applies only to the limiting clock model.

## The price of using a known external hazard

[Closure](closure.csv) reconstructs networks with the same successful process but **independent, state-invariant** closure rates d. Its decay exponent is 0.1226104 per time unit. The column `raw_inverse_if_truncated` is what an infinite sample would return if success after time 12 were missing but one nevertheless took the inverse exponential moment. For d=0.08 it gives 0.5933, despite a true timely probability of 0.1909 and eventual probability of 0.2811.

[Inverse](inverse.csv) uses 1,000 independent samples at each size, each containing only successful times without a deadline. A single sample is reused across candidate d values and estimators since their successful laws coincide. Random draws use a mixture of Erlang distributions from the uniformized transient operator. The unresolved probability in the tick-count CDF is below \(10^{-15}\) and any draw beyond it raises an error. A separate test checks the mixture CDF against the matrix solution. Quantiles are percentiles across simulated estimates, not posterior intervals. The MCSE is the standard error of the simulated mean over the 1,000 repetitions.

| d | Truth | Mean empirical inverse at n=30 | At n=30,000 | At n=30,000, known shape | At n=30,000, forced exponential |
|---:|---:|---:|---:|---:|---:|
| 0.03 | 0.69945 | 0.70154 | 0.69943 | 0.69945 | 0.67998 |
| 0.08 | 0.28108 | 0.32237 | 0.28227 | 0.28108 | 0.14662 |
| 0.11 | 0.07633 | 0.18326 | 0.10226 | 0.07632 | 0.00000 |

The strong comparator assumes the entire **correct** conditional time distribution up to one multiplier. It fits scale by the sample mean and uses the corresponding phase-type moment. The misspecified comparator fits an exponential waiting time with the same mean, giving \(\max(0,1-d\bar\tau)\). A boundary value of zero is recorded when a fitted distribution has no finite required exponential moment. It means an incompatibility with the inverse model, not an inference that the successful sample came from a world with exactly zero success probability. At d=0.11 even 30,000 histories per dataset left a mean error of +0.02594 (MCSE 0.00065) in the empirical inverse. This does not contradict pointwise consistency. In the light-tail case the tiny negative measured bias at the largest size is compatible with Monte Carlo error.
