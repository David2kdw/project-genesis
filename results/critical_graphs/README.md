# H4b · Regular access graphs at tangency

[Design](../../research/design/H-critical-test.md) · [Model, proof and domain](../../docs/theory/critical-graphs.md) · [Scalar numerics](../../docs/theory/passage-numerics.md) · [中文记录](../../research/journal/35-critical-graphs.md) · [Parameters](../../configs/critical_graphs.json)

The comparison uses two ways of wiring the same number of permitted readers per label. Each pair shares the same source, update probabilities and initial counts. At exact balance, both its deterministic density trajectory and its leading total noise agree. One graph in each pair has a self-amplifying contrast in label frequencies. The opposite graph permits reading across all distinct parts, suppressing deviations of part totals. A part has three labels here.

![Four graphs, time to low density and imbalance](../../figures/png/critical_graphs.png)

## Primary outcome

A start is clear if **every** observation up to and including the endpoint remains above half the critical density, checked every update. There are 512 independent starts per arm per capacity, including paths that hit low and later recover. Units are \(D K^{1/3}\) updates. At 8 units the homogeneous diffusion gives a limiting clear probability of 0.12146 from the center. The positive-mode prediction at these endpoints is convergence to 1. The table gives counts and pointwise 95% Newcombe intervals for the difference in proportions from independent arms (Wilson components). K is the capacity, unrelated to the number of labels.

|K|Squares vs triples|Difference [interval]|Prism vs bipartite|Difference [interval]|
|---:|---:|---:|---:|---:|
|8,000|227 vs 0|.443 [.400, .487]|487 vs 44|.865 [.830, .892]|
|64,000|495 vs 1|.965 [.944, .977]|512 vs 51|.900 [.870, .924]|
|512,000|512 vs 13|.975 [.956, .985]|512 vs 59|.885 [.853, .910]|
|4,096,000|512 vs 27|.947 [.923, .964]|512 vs 61|.881 [.849, .906]|
|32,768,000|512 vs 46|.910 [.882, .932]|512 vs 65|.873 [.841, .899]|
|125,000,000|512 vs 63|.877 [.845, .903]|512 vs 67|.869 [.836, .896]|

The last dates in the last row are 46,384 and 42,652 updates. In the squares and prism arms 18 and 3 labels respectively remained on average (from 36 and 6). The corresponding mean exposures among live paths were .94444 and .66667, compared with balanced values .91667 and .5. A late count and an uninterrupted history are different endpoints. For instance, 64 triples paths were alive on the last date, of which 63 were clear. Censoring of the positive arms at 8 units limits direct evidence to these time scales. The much longer persistence bound comes from the argument in the theory note.

## Secondary predictions and failures

* A leading contrast amplitude of .1 was first reached at unconditional median dates 702 and 274 for squares and prism at the largest K, versus linear forecasts of 699 and 275. The fitted slopes of mean date on natural log capacity for the largest three K were 100.35 ± 0.90 and 23.70 ± 0.98, versus 101.33 and 23.56. For the shrinking cutoff the corresponding values were 75.08 ± 0.92 and 17.74 ± 0.98, versus 76.00 and 17.67. Errors following ± are one Monte Carlo standard error (MCSE).
* For squares at K = 8,000 the linear forecast gives probability .99996 of a .1 crossing already at date zero, when all starts are balanced. The actual median was 7. Even at the largest K, for a fixed cutoff of .25 the forecast at date 885 is .506 and the observed proportion is .422 [.380, .465]. The late-time Gaussian amplitude extrapolated backward or to a fixed nonlinear radius can fail badly.
* At K = 8,000 all 512 squares paths reached .25, but 285 subsequently went low. Even after passing both density and exposure tests for deterministic persistence, 10 of 237 went low and 9 emptied within the window. For the prism, 488 entered, one of them **after** going low, and none died after entry during observation. Entry criteria, first passage and censoring are distinct.
* For the graphs with no growing mode, time to low in scaled units has predicted limiting mean 4.17962 and variance 12.00145. Triples gave 1.563 ± .035 at K = 8,000 and 4.119 ± .145 at the largest K. Bipartite gave 3.754 ± .134 and 4.226 ± .161. At the largest K, the full lifetimes instead averaged 4.207 and 4.322. At the smallest K, triples' mean transform at rate .5 was .487 versus the limiting .249. Slow approach in the twelve-part case prompted [a growing-parts test](../../research/design/H-parts-test.md).
* Descriptive unweighted regressions of log mean low time in updates on log K over the six sizes give slopes .430 (triples) and .341 (bipartite). Replacing the mean by the absolute difference from the leading prediction gives −.008 and .195 respectively. With just the largest three sizes the latter numbers move to −.421 and .470. For each graph the last absolute residual is less than its MCSE. These fits cannot settle an additive correction or identify an asymptotic power.

## Reproduce and inspect

Run from the repository root. If the committed scalar predictions are already present, the first planning command can be skipped. The simulation is the costly step. Scoring and figure production can use the archived draws.

~~~sh
export OPENBLAS_NUM_THREADS=1
python -m experiments.saddle_plan
python -m experiments.critical_plan
python -m experiments.passage_accuracy
python -m unittest tests.test_critical_graphs
python -m experiments.critical_sample --workers 4
python -m experiments.critical_score
python -m figures.critical_graphs
~~~

Predictions were stored at Git 0935914, further numerical checks at 3bf4e20 and the scored archive at a744fad. This is a local research trail. The tests include exhaustively evaluated small laws compared with samples, exact block reductions of deterministic paths, eigenspaces and a history-by-history check against all scheduled dates.

* [constants](constants.csv), [inputs](inputs.csv), [quantiles](quantiles.csv), [survival](survival.csv) and [inversion checks](inversion.csv) precede the score. Dates are whole updates. A negative theoretical quantile is scored at zero.
* [paths.npz](paths.npz) contains field names, time units and arrays prefixed by graph name and K. Suffixes are `observed` (dates), `layers` (replicate × date × current/previous × label), `dates` (first event dates, −1 for unobserved or unused), `snapshots` (same as layers with event replacing date, zero-filled when absent) and `first` (first-update counts). Use NumPy with pickle disabled.
* [Census](census.csv) and [comparisons](comparisons.csv) include all starts for density, label count and event probabilities. Exposure, potential and amplitude require two live layers, with denominators in the observed column. [Events](events.csv) reports hit-conditional averages, a median using the original cohort, low crossings before the event or with event absent, and observed subsequent outcomes. [Onset](onset.csv) uses all starts, including misses. [Slopes](slopes.csv) uses complete times only. [Passages](passages.csv) uses the two uncensored arms, with Laplace rates .1 and .5 and the signed raw residual in step_gap.
