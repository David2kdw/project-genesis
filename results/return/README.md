# C3c–d · When a faster start preempts a return

[C3c design](../../research/design/C-return.md) · [C3d follow-up after seeing parity](../../research/design/C-parity.md) · [full theory](../../docs/theory/alternating.md) · [mathematical sources](../../literature/notes/transport.md).

```sh
OPENBLAS_NUM_THREADS=1 python -m experiments.return_paths --workers 4
OPENBLAS_NUM_THREADS=1 python -m experiments.parity_paths
OPENBLAS_NUM_THREADS=1 python -m experiments.return_check
```

Only two sites, one active at first. Each activation lasts 10 years, the flight takes 2 and each sender is enabled for its first 5 years. Nothing waits in a queue. G counts accepted transfers. The late control instead sends during ages 3–8. The year is a scenario unit. Poisson rate \(\beta\) is per enabled year.

| Rate | Exact P(G≥2) | Uncapped simulation | Exact mean G | Simulated mean | Exact mean G−1 if G≥2 |
|---:|---:|---:|---:|---:|---:|
| 0.1 | 0.04917 | 0.04936 | 0.457 | 0.458 | 1.29 |
| 0.5493 | 0.22809 | 0.22844 | 1.691 | 1.692 | 3.31 |
| 1.25 | 0.14133 | 0.14112 | 2.146 | 2.144 | 8.12 |
| 4 | 0.00916 | 0.00906 | 1.275 | 1.270 | 30.00 |
| 6 | 0.00124 | 0.00124 | 1.057 | 1.054 | 46.00 |

The optimal rates for one return, the mean and depth 20 are about 0.5493, 1.25 and 1.7207, respectively. The unusually close optimum for depth ten, 1.2516, need not equal that for the mean. At rate 1.25, in the full event simulator 476/32,768 early-window histories reached depth 20. In the late control 7,859/8,192 did. Moving just the window can restore monotonicity. Raising the rate under either clock increases the expected number of attempted outward transfers per episode.

## Checks and limitations

1. [Raw event histograms](events.csv) are from 294,912 runs of the actual spatial engine. The last bin is ≥20. All paths to that depth complete within the 200-year horizon. The simulator audits one full path per tile of 1,024. [Comparisons](depth.csv) include each requested depth with exact two-sided binomial test values as diagnostics. Of 60 cells, 51 had expected counts of successes and failures ≥10. Maximum absolute z there was 1.856. The checks share runs. [Independent reduced paths](unbounded.csv) used a new million uncapped histories per early rate. The largest absolute mean residual against the analytic standard error was 1.345 in [mean.csv](mean.csv).
2. [Uncapped replication histograms](histogram.csv) include nonzero bins for 10.5 million new histories in 21 different cells. [Replicate descriptors](replicates.csv) specify each dimensionless geometry, seed and count. The [even-depth law](parity.csv) counts zero. The largest absolute parity residual was 2.593 in 17 sufficiently populated cells. For example at \(\alpha=0,z=40\), 12,262/500,000 ended at even depth, vs \(1/41\). Other summaries use analytic binomial or empirical standard errors as marked in the script. A zero empirical error does not establish a constant. [Depths 0–9](short.csv) test PGF coefficients. The odd/even effect was *not* a preplanned discovery in the first event runs. [Walk comparison](walk.csv) gives the finite and half-line tails at \(z=40\), differing by at most \(5.2\times10^{-11}\) through depth 21, smaller than Monte Carlo precision.
3. The [spectral, PGF and integral checks](spectrum.csv) compare the law conditional on the first wait clearing the preemption interval. At the 24 pairs of z and depth, spectral and PGF predictions agreed to within \(1.7\times10^{-15}\) relative in the recorded run. Series bounds exclude roundoff. The maximum relative discrepancy of a separate cumulative trapezoid integration fell from 0.0781 on 256 cells to 0.0000184 on 16,384. [Precision failure](../../research/failures/pgf-precision.md) documents how very small masses can be lost in series division.
4. [Optimal-rate calculations](optima.csv) compare exact-law numerical maxima with the leading large-depth expression for \(\alpha=a/b\in\{0.05,0.25,1,3\}\). At \(g=10^9\) the ratios \(z_*/y\) were between 0.9986 and 0.9994 and absolute errors in log probabilities were under 0.0051. No billion-step paths were simulated. The equivalent can be poor at small g. For \(\alpha=0.25,g=2\) the leading log probability differs by 0.61.

The conditions force exactly one possible partner, an initially clear receiver, a fixed busy interval and no queue. Conditional selection, a changed clock, or a different network may substantially change the result.
