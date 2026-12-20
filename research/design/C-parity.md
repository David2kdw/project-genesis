# C3d · Post-hoc parity and independent replication

2026-12-20 UTC. Trigger was inspection of the capped histograms in [C3c](../../results/return/events.csv). In cases 6 and 7 the actual event simulator had very few terminations at depths 2,4,…,18, despite many odd terminations. This observation and the following hypothesis came **after** seeing the simulation. They are not prior predictions of the C3c plan.

Write z=βb and u=βa for the two-site geometry. Reflect the remaining viable wait after each success. In scaled units the process alternates independent exponential flights in [0,z] until it hits a wall. Predict a parity rule for the *complete*, uncapped history, including depth zero,
\[
 P(G\ {\rm even})=\frac{e^{-u}}{1+z}.
\]
Subtract \(e^{-(u+z)}\) for positive even depth. Predict a PGF
\[
 E s^G=(1-e^{-u})s+e^{-u}\frac{1+s\sinh(kz)/k}{\cosh(kz)+\sinh(kz)/k},\qquad k=\sqrt{1-s^2},
\]
interpreted continuously at ±1. Independent of the C3c grids, sample the original next-accepted-time recursion, no horizon and **no reflection or parity rule** in the sampler. Use seeds 10500100+i and 500,000 histories per cell. Cross \(a/b=0,0.25,1,3\) with z in {0.4,1.8,4.4,8,16}, plus \(a/b=0,z=40\). Recreate physical examples with b=4, flight=2, w=a+b, lifetime=4+w+a. For z=40 compare small fixed depth probabilities with the symmetric half-line survival formula. Compare parity, unrestricted mean, PGF at s = −0.5 and 0.75, and selected low even and odd depth frequencies. Report the largest standardized parity discrepancy (including cells only if expected successes and failures ≥10), with five as a diagnostic flag. Preserve rare cells exactly. Validate by direct coefficient expansion and by comparison with the original event counts, keeping the cap. Seek previous solutions from exponential flights and telegraph processes before evaluating novelty.
