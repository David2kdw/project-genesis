# H4 · Homogeneous delayed passages

[Plan](../../research/design/H-saddle-test.md) (05d9e5f) · [Theory](../../docs/theory/saddle.md) · [Mean corrections](../../docs/theory/saddle-mean.md) · [Numerical methods](../../docs/theory/passage-numerics.md) · [Follow-up design](../../research/design/H-discount.md)

![Passage distributions, mean errors and times](../../figures/png/saddle.png)

**A** Empirical first low crossings at exact tangency, 125 million sites. Each curve pools three equally sized samples of 2,048 after division by their own \(D K^{1/3}\), using the real, unadjusted durations. Diamonds are four independently calculated scalar predictions from [H4b](../critical_graphs/survival.csv). **B** Mean absolute percentage errors against the leading term only, denominator the corresponding forecast. Each point averages over 3 rules, 3 offsets and 2 starts. Both diagnostic alternatives predict the low crossing. The other two use the full delay projection to predict a low crossing and extinction respectively. **C–D** Center starts, exact tangency, measured versus theoretical logarithmic slopes. Lines have one vertical offset from the average residual over the largest four K per series. Bars show ±1.96 simulation SE, often smaller than markers. The estimate in C uses a stopped noise control. D is a raw within-path difference. Labels distinguish scenarios that differ in several parameters. This is not a causal comparison of retry probabilities.

## Recompute

Run in the repository root. Set `OPENBLAS_NUM_THREADS=1` for parallel runs. A C++17 compiler and the project Python environment are required.

```bash
python -m experiments.saddle_plan
python -m experiments.saddle_exact
python -m experiments.saddle_sample --workers 4
python -m experiments.saddle_score
python -m figures.saddle
```

Use the last two commands only to reanalyze the included draws. The figure also reads the H4b survival forecasts. The sampler optionally accepts `--resume` for intact completed cells from a run of the same implementation. Omit it for a clean rebuild. The analytical predictions were saved at e537d24 and the first results at 7754cdc. The seed, block size, cases, offsets, starts, events and K are in [the configuration](../../configs/saddle.json) and [design builder](../../experiments/saddle_plan.py).

## Archive guide

- [Constants](constants.csv) describe the delayed tangency and variance. [Scalar calculations](scalar.csv) compare formulas, ODE and independent chain approximations.
- [Forecasts](forecast.csv) record the same physical B and source under three calculations. “Projection” includes the delay and the covariance from assigning old sites without replacement. “Instant” removes the projection divisor. “Independent” omits the negative assignment covariance. In each case the effective offset and time scale in that approximation are recomputed at the same physical B. Laplace arguments correspond to the same physical times across methods. The log terms in this table are in steps, including the factor \(\log K\). The columns low and extinct are leading term plus logarithms with no estimated intercept.
- [Tiny checks](tiny.csv) compare each of three 65,536-sample runs to the joint first-step law and the complete transient transition matrix at K = 5. The largest absolute simulation-standardized discrepancy among the listed moment and control checks is 1.76. First-update total variations of 0.0082–0.0193 include sampling noise.
- [Paths](paths.npz) stores outcomes from all 172,032 trajectories. It contains the two stopping dates, the pair of current and past counts at low crossing, the first-step vector and one stopped control per draw, **not every update**. Read with NumPy and allow_pickle=False. For each cell name from the design, append _events, _first or _control. The arrays named events and first list the column order. All paths reached extinction. The longest took 669,878 updates. The sum of all extinction dates is 1,429,915,603. No cut-off times were substituted. The finite process is simulated in counts, without allocating K objects.
- [Census](census.csv) reports unadjusted moments, transforms, quantiles and SE. [Scores](scores.csv) gives forecast, observed minus predicted, estimated standard error, its standardized discrepancy and relative gap. [Quality](quality.csv) reduces by K, outcome and method. Variance SE uses a plug-in influence function and can be noisy.
- [Corrections](corrections.csv) gives the control, adjusted mean low time, and within-draw duration from that crossing to extinction. “Start delay” subtracts only the leading term. “Start gap” and “tail gap” subtract the relevant logarithms as well. [Ratios](ratios.csv) compare center and high starts with independent samples and delta-method SE. [Slopes](slopes.csv) uses equal weights over the indicated largest cells and an intercept. Propagated uncertainties quantify Monte Carlo variation, not the bounded analytical remainder, spatial discretization error or model validity. The primary rows use the four largest sizes at exact tangency.

## Findings and limitations

At K = 125,000,000, the mean absolute relative error across the 18 low-crossing means is 1.23% with projection, 26.89% ignoring the delay projection, and 3.58% ignoring overlap covariance. For variances these errors are 8.14%, 64.62% and 12.66%. The full calculation's mean absolute transform differences at 0.1 and 0.5 are 0.00306 and 0.00257. Errors need not decrease monotonically with K at fixed simulation size. In particular, the leading term misses the final decline. For the smallest K, mean errors are 6.68% for the low crossing and 23.32% for extinction with projection.

At \(\lambda=0\), the adjusted center to high low-time ratios for the three scenarios at the largest K are 0.67103, 0.67003 and 0.66921, with SE 0.00013, 0.00016 and 0.00018. The limiting ratio 2/3 is **outside** each pointwise interval. The first correction to the center-start mean grows as \(\log K\) while the high start has bounded remainder. At that same K, the unadjusted ratios 0.6676, 0.6794 and 0.6527 have SE about 0.015 each. They hide the displacement. Across the full experiment, empirical variance ratios of raw to adjusted low durations range from 17.5 to over 22,000.

The twelve primary log slopes for the adjusted low residual and additional terminal time lie within 1.46 simulation SE of the targets. A two-capacity comparison gives a deviation just beyond 2 SE. The bounded terms matter. In the first scenario, center start, the log correction predicts +190.5 updates to low at the largest K. The adjusted excess is +112.4. At K = 1,000 the sign even differs. Over the four largest K the slope is 10.61 ± 0.65 updates per natural log capacity compared to 10.22 predicted (the uncertainty is one SE). The terminal slope there is 29.19 ± 0.20 versus 28.90.

Eight of 126 stopped control means have absolute standardized values above 1.96, maximum 3.07. The largest high-K low-time transform discrepancy at 0.5, in the full-retry critical high-start scenario, is −3.38 simulation SE. These are post-selection diagnostics across multiple noisy and correlated quantities. A [separate sample](../discount/) examines both kinds of flag. A small finite-size error can be real even when a selected outlier fails to replicate.
