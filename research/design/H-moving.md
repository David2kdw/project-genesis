# H4c · A moving boundary and a potentially misleading expectation

20 Dec 2026 21:02 UTC. Before any stochastic moving-gap tests. The H4 and H4b trials concern the scalar window and critical graphs. They are in progress. The earlier H3d examples have a **fixed** gap and a different initial density. This is a continuation of [the competing clocks question](H-contact-limits.md).

For a fixed regular graph with a growing contrast consider a gap \(\Delta=B_*-b_K\rho>0\) tending to zero, starting at exactly the rounded critical density in each layer. Let \(j=\log r\), and \(A=1-\gamma/\kappa^2\), using the notation of [the cubic expansion](../../docs/theory/saddle-mean.md). Differentiate log r at the balanced critical point with respect to the old density in the contrast gain and call the derivative \(\nu\). Following the **exact deterministic balanced trajectory** until it leaves a fixed small neighborhood on the lower side, conjecture a logarithmic amplification of
\[
 \frac{\pi j}{2\sqrt{\alpha\kappa\Delta}}
          +(A j-\nu/\kappa)\log(1/\sqrt\Delta)+O(1).
\]
Subtract half log K to compare with the magnitude of intrinsic fluctuations. Above a diverging positive difference expect exponentially long persistence with high probability, below a diverging negative one expect loss near the deterministic time plus \(\log K/|\log a|\). Try to prove both directions by bounding deviations from the time-varying balanced solution in units of exact linear contrast gain. Do not assume anything at bounded difference.

In particular when \(\Delta=\pi^2 j^2/(\alpha\kappa\log^2 K)\), two logarithmic terms could nearly cancel. The squares and prism numerical coefficients \(A j-\nu/\kappa\) appear small and positive, .00359 and .01488, respectively. Check signs with an interval calculation and look for examples of the opposite sign before drawing a more general conclusion. Leading asymptotic signs with such small coefficients could be of little use at actual simulated capacities.

Potential surprise. Even on the side where typical times are logarithmic, the **expectation** may still be exponential. A tiny fixed early deviation toward an increasing direction costs an arbitrarily small positive exponential rate as its size tends to zero, by a hypergeometric sample of the winning labels near balance. The deterministic critical dynamics from such a deviation could reach a fixed protected region in finite time depending on the perturbation but not K. If so, compare this cost with the uniform exponential residence time in that region. A sample with no such trajectories would not contradict an exponential mean. Investigate this separate question analytically even if it is beyond the reach of ordinary simulation.
