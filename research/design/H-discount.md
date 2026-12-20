# H4e · Distinguishing sampling outliers from finite-size errors

20 Dec 2026 about 21:18 UTC. This is a **follow-up selected after inspection** of the [original 126 cells](H-saddle-test.md). Eight control means were beyond 1.96 estimated standard errors from zero. The largest such departure (−3.07) was for partial retry at K = 512,000, critical, high start. Among the 18 largest-capacity cells, the largest departure from the limiting Laplace transform at argument 0.5 for the low passage was −3.38 SE for full retry, critical, high. A limit need not be exact at that size. The earlier data and primary analysis stand.

## New question

The transform measures the chance of crossing before an independent exponentially distributed deadline. Can we calculate a logarithmic displacement for that observable as well? A possible extension of [the mean proof](../../docs/theory/saddle-mean.md) is to multiply the diffusion transform by an exponential of the same correction using J. Compute the coefficient before running new trajectories. In effective time units use
\[
       -(D K^{1/3}/s)\log E[\exp(-sT/(D K^{1/3}))] .
\]
This approaches the mean as s goes to zero at fixed K. A constant addition to T increases this quantity by that same constant for every s. In the stochastic experiment estimate the **transform first**, without taking logarithms of individual adjusted values. Report errors using the delta method. Finite-ensemble bias from the logarithm is to be assessed. A time discount on a single model trajectory does not define any actual survey.

## Independent run and diagnostic commitments

Use fresh named streams with seed 11536796907. Run 1,024 histories in each of the 42 critical cells and the following three previously flagged noncritical controls (once at 8,000 and again at 8,000, both high with λ = −1, and again at 4,096,000 from center with λ = −1). Also include partial 512,000 λ = .5 high, the fourth flagged noncritical control. Total 46 cells, 47,104 histories. Use the original physical parameters, rounding, batch size 16, full extinction histories and two transform arguments .1 and .5. No re-use of initial samples. Recheck all eight selected mean controls against zero and the selected high-start transform against the original limit, with signed discrepancies and SE on fresh data.

Add two zero-mean controls. At each step up to first low hit use the derivative of the scaled diffusion transform at the slow projection, multiply by the centered effective noise of the earlier control and discount through the current update. For the extinction transform, reuse the control multiplied by the deterministic terminal discount for \(C_{\rm end}\log K\). Test on tiny exact cases, by comparison between adjusted and unadjusted estimates and by checking unaltered random state consumption. Use the controls in assessing effective-time log slopes on the four largest critical capacities, independent of the older regression. Also report all seven and the top two. Evaluate the low and extinction observables separately. No new hypothesis of a constant intercept, exact finite slope, correct transfer for all graphs or negligible discount effects at finite K is implied.
