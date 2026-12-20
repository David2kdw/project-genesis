# H4c · Two competing contributions to the lifetime boundary

[Design](../../research/design/H-moving.md) · [Large powers follow-up](../../research/design/H-deep.md) · [General argument](../../docs/theory/moving-gap.md) · [Triangular prism](../../docs/theory/prism.md) · [Arithmetic](../../docs/theory/prism-arithmetic.md) · [中文记录](../../research/journal/36-moving.md)

The model has an adverse gap \(\Delta=B_*-b\rho\) relative to the threshold of a perfectly balanced population. As capacity K grows, the leading border is \(\Delta=C_*/(\log K)^2\) with \(C_*=\pi^2J^2/(\alpha\kappa)\). Each scenario has its **own** border. Exactly on it, extra time near the threshold competes with slower growth of differences in label shares. Their difference determines the sign multiplying \(\log\log K\) in the log amplification. These are analytic and deterministic results. [Separate trials](../prism/) examine finite populations.

|Graph|Setting|Extra time × growth|Slowdown|Difference|
|---|---:|---:|---:|---:|
|Squares|.13|.222751|.223680|−.000929|
|Squares|.14|.176110|.174529|+.001581|
|Squares|.15|.151273|.147685|+.003588|
|Prism|.13|.660360|.674835|−.014475|
|Prism|.14|.645519|.645854|−.000335|
|Prism|.15|.630765|.615887|+.014878|

[Integer brackets for all six signs](certificate.csv) are in units of the stated denominator. Negative gives a typical logarithmic time to extinction, positive gives exponential persistence with probability tending to one. The proof also gives an exponential **mean** in both cases for the specified starting state. The lower bound on the mean uses sufficiently rare biased seat allocations followed by high residence. It does not estimate the frequency of this event at a chosen K.

## Finite-size reversal

![Predicted survival, threshold and slope](../../figures/png/moving.png)

After inspecting finite deterministic forecasts, we followed two profiles on a geometric grid in the **exponent** of capacity. For the prism at .13 the normal formula for survival eventually tends to zero. It first **increases** on the tested grid, from .862785 at \(2^{16}\) to .873797 at \(2^{128}\), then falls to .863398 at \(2^{65536}\). At .15 the limit is one. The corresponding values are .772077, .800864 and .819825. At each of the 13 paired comparisons the nominally losing profile has a higher predicted survival by more than four percentage points. The grid does not locate an eventual reversal or guarantee order between its points.

The raw scaled separating bias \(y=\sqrt K\,s_c\) ends at 1.445444 and 1.143226 respectively. The corresponding noise scales are 8.40126 and 5.01920. Thus a larger required bias can still be smaller relative to the fluctuations. For the last doubling of log capacity, \(-\Delta\log y/\Delta\log\log K\) is −.014448 and +.014902. These local slopes already resemble the log-log coefficients while the **levels** of the predictions still have the opposite order to the limits. Bounded terms can be large. At the last grid point, the reference departure dates differ from the two-term time expansion by about −537 and −226 updates. One must keep these constants distinct from discretization and from the transfer to stochastic survival.

* [deep.csv](deep.csv) uses p with \(K=4^p\), exact analytic border before interval evaluation, and first balanced reference density at or below \(.8\theta\) for N. The scale column is \(\log(1/h)\), offset is log gain minus \((\log K)/2\), correction is scale times the net coefficient, gap is offset minus correction and log_product is \(\log(s_c l_N)\) using the central values. The probability columns give numerical evaluations of the Gaussian formula.
* [comparisons.csv](comparisons.csv) gives the trial limits on y and positive integer witness margins, prefix and reference brackets. [formula.csv](formula.csv) propagates the same brackets through the entire probability formula. The widest arithmetic range is under \(6.2\times10^{-8}\). The stochastic approximation error has no supplied rate and can be much larger. There are no microscopic draws at these enormous capacities.

~~~sh
export OPENBLAS_NUM_THREADS=1
python -m experiments.moving_proof
python -m experiments.deep --workers 2
# Requires the archived finite forecasts too, or run experiments.prism_plan first.
python -m experiments.prism_bounds
python -m unittest tests.test_deep tests.test_prism tests.test_prism_bounds
python -m figures.moving
~~~

The sign check was committed at 7cd32e2 and the deep calculations at 698cdb0. The rigorous arithmetic for the normal formula was added afterward. [Large power inputs](../../configs/deep.json).
