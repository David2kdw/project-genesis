# H4i · Recovering the finite-size error of the time-varying clock

20 Dec 2026 around 23:14 UTC. The signs came **before** this question. In all eight main [H4g](H-parts-test.md) conditions the unadjusted mean low time was above the time-varying forecast (average gap .02001 units). At m=20 it is below it for all four corresponding cases. Individual discrepancies at m=160,320 are 0.06–2.76 raw SE. The leading law does not quantify this gap. In the [homogeneous calculation](../../docs/theory/saddle-mean.md), a center start and observation at a fixed low level introduced a positive log K term in *steps*, with an unknown bounded offset. A corresponding term would be about .048–.050 units at m=320 before including offsets. Neither the coefficient nor the bounded error in that calculation has been established here.

## Partitioning the discrepancy

Split the difference in mean steps by introducing a new stochastic comparison. Replace the effects of changing shares by their deterministic limiting departure at the actual update date. Use a single label with fully readable marks, but with gain
\[
        B_t=B_*[1-m_\gamma(t/(Dm))/m^2],\qquad t=0,1,\ldots
\]
for the update from date t to t+1. All other variables and the stochastic placement follow the [homogeneous chain](../../docs/theory/saddle.md). Call this the scheduled chain. It still has one step of memory and the actual discrete low threshold. It discards share fluctuations, their finite-size effects on mean readability and possible effects on variance or higher moments. Thus the difference from the complete graph with many parts cannot isolate any one of these errors. The schedule has the same limiting scaled dynamics as H4g for fixed positive finite gamma. Terminology here refers to the graph complete **between** parts.

1. Original minus scheduled compares the two implementations of an evolving readability cost.
2. Scheduled minus leading prediction includes the effects of a discrete delayed chain, noisy placement and a fixed low target instead of explosion.
3. Test slopes of unscaled mean errors against log K for all five growing series, using unweighted least squares with an intercept over m=40,80,160,320. Report all m including 20. Use a finer grid for the slope calculation, retaining original leading comparisons for H4g. Compare to zero for (1), and to the start coefficient in the homogeneous calculation for (2) and the sum. A bounded remainder alone does not force measured slopes over a fixed ratio to approach these coefficients. Look at changes over adjacent sizes, numerical error and the separate sign at each m. Do not estimate an offset on some or all of the histories and call the resulting fitted curve an independent test.

## Precision

Use the previously recorded random streams for 512 histories in each of the 25 growing conditions. Replay the chain including the first low crossing, require **every** crossing time to agree, and measure predictable controls with zero expectation for the mean. The archived H4g results have been seen. Reuse of these histories is a post hoc remeasurement. For the scheduled chain use 4,096 fresh independent histories per condition in blocks of 32, stream seed 9370551609. Never remove histories with large residuals. Stop the job if a date limit or mathematical validity check fails.

For both implementations the control is a sum of centered ticket and seating draws weighted by the derivative of expected remaining time in a backward discretization of the limiting angular problem. Compute both the original and reduced-noise estimates and their Monte Carlo standard errors. Compare the initial backward expectations to forward forecasts, and compare first draws and hitting times with existing code where the scheduling vanishes. A numerical weighting error generally harms precision but does not itself change the conditional mean of the centered operations. Inspect the control means as a check. Do not treat the 25 arms as 25 independent tests of the same physical law.
