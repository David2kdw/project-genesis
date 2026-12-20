# F5a–b · Timing at critical independent placement

[Assumptions and deterministic transition](../../docs/theory/offers.md) · [Finite-time proof](../../docs/theory/offer-time.md) · [Sign dynamics](../../docs/theory/slow.md) · [Daily record, 中文](../../research/journal/20-critical.md)

The population here consists of one-use controllers, each with two copied settings. Their activity produces marks that stay in place for one further round. A critical retention rate gives unit expected growth of the **dilute weighted census**, before competitors sometimes choose the same destination. No external data enter these experiments. All units of time are discrete renewals.

## Finite systems

The [F5a design](../../research/design/F-time.md), numerical constants and [predicted means and SDs](predictions.csv) were frozen in `139cd15` before the sample. There are **65,920** independent launches across 45 cells, no censoring. For each capacity K put \(H=\sqrt K\). In the main sample all K positions were initially active with blank marks. In the sparse sample H were active. “Common” in the table corresponds to aligned in the files. Both signs are positive initially. “Fair” means iid settings, including initially unmatched pairs. Opposed means positive writers and negative readers. The comparison at zero copying error is confined to a common compatible sign.

![Mean lifetime in units of root capacity with fixed-error horizontal limits](../../figures/png/critical.png)

Intervals are empirical mean ± 1.96 sample standard errors over histories, with markers shifted slightly horizontally for legibility. Lines connect discrete sizes. Limits are not fits. Selected entries in [scores](scores.csv) are shown below.

| Launch | Per-setting error | K | n | Mean \(\tau/H\) | SE | Predicted | SD / predicted SD |
|---|---:|---:|---:|---:|---:|---:|---:|
| Full common | 0 | \(2^{26}\) | 256 | 31.884 | .961 | 32.047 | 15.37 / 15.52 |
| Full common | .003 | \(2^{20}\) | 768 | 24.136 | .387 | 15.152 | 10.71 / 7.34 |
| Full fair | .003 | \(2^{20}\) | 768 | 18.861 | .379 | 15.152 | 10.49 / 7.34 |
| Full common | .003 | \(2^{26}\) | 256 | 18.193 | .486 | 15.152 | 7.77 / 7.34 |
| Full fair | .003 | \(2^{26}\) | 256 | 15.663 | .446 | 15.152 | 7.14 / 7.34 |
| Full common | .02 | \(2^{26}\) | 256 | 18.144 | .535 | 18.487 | 8.55 / 8.95 |
| Full fair | .02 | \(2^{26}\) | 256 | 17.877 | .529 | 18.487 | 8.46 / 8.95 |
| Sparse common | .003 | \(2^{24}\) | 1,024 | 8.989 | .239 | 8.186 | 7.65 / 6.82 |
| Sparse opposed | .003 | \(2^{24}\) | 1,024 | .354 | .038 | .432 | 1.22 / 1.57 |

The fixed-error limit misses the mean interval in **26/45** cells, including **18/30** full starts. Treat this as a diagnostic of finite-size approximation, without a multiple-test significance claim. The relative deviation at .003 in the common full sample peaks at about **+87.5%** for K=4096. Even at \(K=2^{26}\) the difference from the scalar prediction exceeds six Monte Carlo SEs. The extra finite-start correction in the design improves absolute relative error in just **7/30** full cells. A larger population alone need not make the initial measure of imbalance irrelevant on the times observed.

At .003, \(K=2^{20}\), round \(10H\), the mean signed writer bias after a fair launch is **.0044**, while the mean absolute bias is **.6274**. Bias after extinction is assigned zero in both columns. Among remaining active histories it is **.7624** in absolute value, with **82.29%** of histories still active. A common launch instead yields **.7649** signed and **.8018** absolute unconditional bias, with **99.61%** active. An ensemble can be symmetric with most surviving realizations far from symmetry. See [profiles](profiles.csv) for all checkpoints. Each history contributes one observation at each time, so columns across times are dependent.

The sparse opposed case is highly skewed. At .003 and \(K=2^{24}\) its 10th and 90th percentiles are .032 and .647, compared with a sample SD of 1.22. The initially opposed pair carries little dilute weight even though all marks start blank. The small size of its projection makes relative tolerances particularly demanding. An absolute asymptotic guarantee alone cannot support those tolerances.

## Deterministic delay

The [design](../../research/design/F-delay.md) records the two exploratory observations. The scaled gap values and predictions are in [gap.csv](gap.csv), the full 336 comparisons in [slow.csv](slow.csv) and maxima by condition in [slow_errors.csv](slow_errors.csv). Fixed-error asymptotes, small-error trajectories and a variant normalized to the fixed-error tail are separate columns.

![Scaled deterministic density and normalized writer sign for a shared launch](../../figures/png/transient.png)

These are deterministic trajectories with a full common start and independent placement. Points come from iterating all 12 types. For each of six errors three additional starts (fair, prepared two-type and independent sparse) were evaluated for both this and reciprocal acceptance. The gap for .003 corresponds to about **11,519** rounds, compared with **404,380** at .0005. A mark lasts one round at both rates. At .0005 the largest relative density error over both services, four starts and seven observation times was **1.648%** for the unadjusted reduction, with largest absolute writer bias error **.0074**. At .003 these rose to **21.2%** and **.0459**.

**Invalid extrapolation.** At .02, starting full common with independent offers, the scaled point 0.1 is only round 30. The observed fraction is .3958. The unadjusted and adjusted predictions are respectively 39.922/30 and 67.539/30, both above one. No clipping was used. The near-zero-density equation has left its physical region of applicability there. Its maximum relative error over the .02 design is 236% and the adjustment increases that to 469%. The linear tail alone is worse on some of the sparse starts. In the [joint size and error analysis](../../docs/theory/joint-limit.md) the deterministic delay and stochastic absorption remain distinct quantities.

## Counting coverage without allocating K slots

The [finite kernel](../../experiments/convention_counts.cpp) retains the joint two-ticket and reservation logic. It speeds up **only the sampling of the number of distinct destinations** for independent offers. Conditional on that count, sample successful tickets without replacement, then use uniform matching to the available positions including dummy vacancies as in [the allocation argument](../../docs/theory/offers.md). Settings changes can be drawn after placement.

With j remaining offers and d remaining destinations, the simplest chain adds one to the number already covered with probability \(1-\text{covered}/d\) for each offer. In a sparse call, with i earlier attempts and b repeats, the probability of the next repeat is \((i-b)/d\). Flag attempts independently with probability \(j/d\), skipping intervening unflagged attempts by geometric waiting. Given a flag retain a repeat with probability \((i-b)/j\). This reproduces the conditional repeat probability. Use this shortcut only at small \(j/d\).

For larger batches, assign independent Poisson counts with the same mean \(0<r\le1\) to all d positions. Sum to U and count the nonzeros L. **Redraw the whole batch if U is zero or exceeds j.** Conditional on any accepted U, the counts have exactly the law of U independent uniform offers. The particular distribution of U thus does not change the coverage law when the remaining \(j-U\) offers are processed. Among them the number landing on as yet unhit positions is binomial with probability \((d-L)/d\). Add L and repeat on this binomial count and the \(d-L\) positions. The selection of r in the code is a speed choice. To avoid d draws use nested binomials for the number of counts above successive integer levels under the Poisson tail. Summing the layer counts gives U. The layer procedure stops at an empty layer or a known rejected batch, without truncating accepted multiplicities. This is an exact distributional construction subject to floating-point evaluation of the tail ratios and the underlying distribution routines.

[Coverage checks](coverage.csv) used 120,000 independent draws for each of 13 loads, including free sets as large as \(2^{27}\). The largest absolute standardized deviations in the mean and mean squared deviation from the theoretical mean were 1.47 and 1.83. In the eight small exact comparisons the maximum empirical total variation distance from the one-offer recurrence was .00677. The [end-to-end check](accelerator.csv) compares the old direct and accelerated census samplers on independent pools of 8,192 paths each at four capacities. Of 72 quantities, 49 have nonzero estimated variance and their largest absolute standardized difference was 1.80. The tests are correlated, and these diagnostics cannot certify all transition probabilities.

## Archive and offline reproduction

One NPZ per cell is named by panel, error in millionths, start and power of two. Load with NumPy and allow_pickle=False. Duration is the first empty round. Census has axes launch, checkpoint, writer, reader, previous mark. In each binary setting index zero denotes the positive sign. Mark index two is blank. The checks array gives time divided by H. Counts after absorption are zero. The unmeasured intervals can be regenerated by the named stream for each block of 64 launches. The full raw finite archive was committed as `b138536`. The weighted certificate in [weighted_margin.csv](weighted_margin.csv) is used for the joint limit, and does not modify the precommitted fixed-error predictions.

From the repository root, with a C++17 compiler, NumPy headers and the project's Python dependencies, run

```bash
export OPENBLAS_NUM_THREADS=1
python -m experiments.offer_forecast
python -m experiments.occupancy_check
python -m experiments.offer_sample --workers 4
python -m experiments.offer_score
python -m experiments.slow_modes
python -m experiments.offer_uniform
python -m figures.offer_time
python -m unittest tests.test_offer_time tests.test_slow
```

The sample alone took about 15 minutes on four CPU cores in this workspace. Skip the sample command to score the saved NPZ files. Native kernels are built under the ignored .build tree. Changing Python, NumPy, C++ math libraries or architecture may change the exact random sequence or rounding. A repeated seed does not validate a model against the world.
