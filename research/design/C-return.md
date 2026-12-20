# C3c · A transmission maximum on two sites

2026-12-20 UTC, after C3b and an analytical derivation, before numerical tests. Question arose from finite-site exclusion. No biological contagion mechanisms are modeled. A sender is an activated site capable of emitting a procedural relay to one other service location. No queue. Every accepted relay creates an independent new interval of service. The target refuses a relay if already busy. Flights outlive the initiating interval.

**Specific prediction.** Initially only site A is active. Two sites 1 ly apart, static, speed 0.5, lifetime 10, no cooldown, launch age 0–5 years at rate β per year. A competing late window is 3–8 years at the same rate. No exogenous starts. Define depth G as number of successful transfers until silence, excluding the original root. All intervals are half-open.

For early starts a first interarrival 2–7 is possible, but it must exceed 3 for any return. Let a=1 be that extra wait and b=4 the useful window. Conditioning on the first acceptable arrival gives a killed integral operator. Predictions to test are

- \(P(G\ge2)=e^{-a\beta}(1-e^{-b\beta})^2/2\), maximal at \(\log(1+2b/a)/b\).
- \(EG=1+(b\beta-1)e^{-a\beta}\), maximal at \((a+b)/(ab)\).
- For \(g\ge2\), a symmetric integral kernel with eigenvalues \(-\cos\omega_j\), \(\omega_j\cot\omega_j=-b\beta\). Write \(\alpha=a/b\), \(y=(\pi^2(g-1)/\alpha)^{1/3}\). The most favorable constant-rate probability at large g is predicted to be asymptotic to \((4e^\alpha/y)\exp(-3\alpha y/2)\), with optimal \(\beta b/y\to1\). Check rates in log probability for g up to \(10^9\).
- Outside this geometry, sufficiently late starts give \(P(G\ge g)=(1-e^{-5\beta})^g\) for the late window, and sufficiently early narrow windows preclude any return. Changing the clock can thus reverse the ordering.
- Stress-test at least three geometric ratios, including a=0 as a boundary. Document sensitivity to the initially empty second site, synchronized service times, one partner and refusal rule. Follow up on violations of these assumptions if useful.

**Checks.** First, use the full `genesis.space` event simulator, no special-casing of pairs. Use 32,768 worlds for each early β in {0.1, 0.3, log(9)/4, 1, 1.25, 2, 4, 6} and 8,192 for late β in {0.1, 0.3, log(9)/4, 1.25}, with disjoint seeds from 9400000 onwards. H ≥ 200 ensures all paths to depth 20 are followed. Compare indicators for g=1,2,5,10,20. Report largest standardized error for cells with expected counts of hits and misses ≥10. Investigate errors above five and preserve all cells. Compare the unrestricted mean using a separate, exact event-by-event recursion through extinction without a horizon. Second, compare eigenfunction sums to independent discretization with refinement. Include cap, endpoints, physical replay, and bounds for truncation of the series. Keep analytic proof, numerical consistency and empirical evidence separate.
