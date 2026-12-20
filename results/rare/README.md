# D2i–l · More current records can coexist with worse recovery

[Log, Chinese](../../research/journal/15-rare.md) · [Reporting bounds](../../docs/theory/rare.md) · [Precision and detection](../../docs/theory/extremes.md) · [Finite proof](../../docs/theory/three.md) · [Reading depth](../../literature/notes/relations.md)

A thought experiment about accumulated traces. Among \(m\) measurements of a scalar contrast, each independently refers to the current state with probability \(p\) or to one common earlier state otherwise. The current contrast differs from the unknown earlier contrast by \(N(0,2)\). Observation errors are independent \(N(0,s)\). Risk is mean squared error (MSE) at the worst additive origin, averaged over changes, dates and errors. All inputs are synthetic. These assumptions are neither a demographic theory of extraterrestrial life nor a law of historical progress.

## Three sizes, no dates

![Finite size comparison and three rigorous one-sided bounds](../../figures/png/undated.png)

In A, \(p=m^{-3/4}\). Points are simulated risks of an extreme-based reader using an independently estimated center. Dashes are numerical lower benchmarks from two oracle experiments. Shading is the gap between estimates, not a confidence interval. Both optimal risks eventually tend to 2 for these fixed positive measurement variances. Even at a trillion traces the limiting value can be a very poor guide.

In B, \(s=1/8\) and the same \(p\) law holds. The arrows show the allowed sides of three deterministic bounds. No monotonic shape fits all three.

| Records | Expected fresh | Certified condition on optimal MSE | Reason |
|---:|---:|---:|---|
| 4 | 1.414 | \(> .349\) | Even knowing all dates cannot help if no current record exists |
| 4,096 | 8 | \(< .320\) | Explicit feasible step reader |
| 1,099,511,627,776 | 1,024 | \(> .336\) | Supplying the old level and absolute change still leaves sign ambiguity |

[Exploratory plan](../../research/design/D-three.md), [integer endpoints](certificate.csv), [proof](../../docs/theory/three.md), [independent numerical check](three_check.csv). The step levels were chosen after exploration. Validity follows from a deterministic bound at those fixed choices. A separate quadrature gave .319118 for the mid-size bound before mesh slack, and a 75-digit integral gave .336601 for the large-size lower expression. The actual step reader over 131,072 new complete archives gave .28863, Monte Carlo SE .00118. Its upper bound drops a nonpositive cross term and uses a union bound. The numerical and stochastic checks are independent of the proof. The underlying age distribution differs between sample sizes. Adding records while keeping the originals under an unchanged experiment cannot worsen the optimum.

## Varying precision

[Design](../../research/design/D-extremes.md) · [84 settings](extremes.csv) · [Directly generated arrays](extreme_direct.csv) · [Oracle integrals](sign.csv)

At \(p=m^{-\beta},\ 1/2<\beta<1\) and \(s\log m\to\tau\), the limiting MSE is precisely the prior second moment contributed by changes smaller in absolute value than \(\sqrt{2\tau r_*(\beta)}\), for \(0<\tau<\infty\). Here \(r_*\) is the established sparse Gaussian detection boundary. An extreme alone attains this limit for \(\beta\ge.75\). At smaller exponents a construction using counts over a grid of thresholds closes the gap. We only simulate the .75 and .9 cases. The analytic result for changing noise does not assert instantaneous agreement along a finite sequence.

The table's regime is fixed variance \(s=u\) or scaled variance \(s=u/\log m\). The extreme column uses the asymptotic gate. The plug column applies the signed-extreme likelihood with an estimated old level, using a discretized prior and interpolation. The pilot holds out the first \(\lceil\sqrt m\rceil\) traces from the extreme. There are 131,072 independent histories per setting, paired across readers. The order-statistic sampler draws an exact finite order-statistic law up to floating arithmetic. The six direct controls, with 32,768 new histories per case, differ from the condensed simulations by at most 1.35 combined SE for the two reader risks, up to 2.87 for the fraction crossing the gate. On 18 grid refinement checks the maximum absolute MSE change was below .000003.

The oracle sign loss is integrated using the Fourier transform of a binary likelihood, with a separate Hellinger affinity check. Two numerical resolutions change the sign loss by at most \(4.51\,10^{-9}\) in absolute value on this grid. The combined lower benchmark is the greater of that sign risk and the exact full-date risk. For \(m=2^{40},\beta=.75,s=.01\) the lower benchmark is .01103 and the feasible plug estimate .01683 (SE .00012). These numerical values are **not** integer enclosures. The asymptotic gate can even lose to the simple mean at finite sizes, for instance \(s=1\) in this archive.

## The value of being able to select dates jointly

![Asymptotic and finite-sample comparison under matched chronology information](../../figures/png/marked.png)

[Original design](../../research/design/D-rare.md) · [Joint extension](../../research/design/D-index.md) · [Proof](../../docs/theory/rare.md) · [All-or-blank risks](rare.csv) · [Stopping comparisons](stopping.csv) · [Finite supply limits](scarce.csv)

The age report can use the date string and independent randomness, never the observed values, levels or their errors. In A the available information in bits is divided by \(\log_2(1/p)\). Keep \(s=.125\), take \(p\to0, mp\to\infty, mp^2\to0\) first. At a budget of one unit, optimal **independent** date reports give limiting MSE .79325. **Joint** reports give .11765. The first optimum acts like a Poisson number of usable current readings, the second like an exact count at integer budgets. Deterministic inspection order achieves these optima even when paying for the whole discrete message entropy. Expected inspection effort still grows as \(1/p\). Without a date mechanism the answer reverts to 2. If \(mp\) tends to a finite constant, even a perfect chronology has a positive error floor.

In B the same finite shrinkage reader is used with three different selection mechanisms. A uniform four-record index goes blank whenever fewer than four fresh records exist. That design's actual age mutual information sets the budget **separately for each size**. A fixed block of dates and a scan stopping at a fresh-count quota match expected inspections and mutual information by rounding with an announced independent coin. The original index assumes access to the set of fresh locations. It does not share that inspection cost. At 256 records the original goes blank with probability .43193 and gives MSE .86674. The fixed block and stopped versions give .31246 and .09627, respectively. At large finite counts the all-or-blank index can beat this particular stop rule. None of these three finite upper bounds is claimed optimal. Full chronology and old-level oracle columns are lower benchmarks.

The nominal columns of [rare.csv](rare.csv) instead spend exactly \(k\log_2(1/p)\) bits. Counts use recurrences starting at the mode. Above the retained support the Chernoff bound \((e\mu/t)^t\) at \(t>e\mu+128\) is below \(e^{-128}\). Very small blank probabilities are in scientific notation using extended precision to avoid a silent conversion to double zero. These tables are distributional calculations, not simulations of trillion-entry arrays.

### Diagnostics retained, including the discrepancies

- [Kernel and chain](kernel.csv). Exhaustive small posterior examples check the adaptive information accounting and the tensor expansion. For nine positions that are all fresh with probability 1/8 and otherwise all old, at overlap-kernel constant 3, the true second moment is 4096.984375. Incorrectly multiplying posterior marginals would give 1.51027. The maximal absolute information residual is below \(9\,10^{-16}\) and the relative moment residual below \(5\,10^{-15}\). This checks identities on small examples and cannot establish a limit.
- [First direct draws](paths.csv), 32,768 histories per each of eight settings. At \(m=4096,s=1/8\), the single-entry index differed from prediction by −3.65 empirical SE and the four-entry paired contrast by +3.32. Replacing the SE by the one from the fourth moments gives −3.37 and +3.42. [Replay](audit.csv) separates centered contributions from the date realization, change amplitude, observation errors and cross terms. For the four-entry contrast the change-amplitude contribution alone is .01365 of a total discrepancy .01485. For the single entry all four deviations have negative sign, with observation errors contributing −.00224. This decomposition does not supply a probability that the observed discrepancies arose by chance.
- [Replication design](../../research/design/D-stopping.md) and [replacement draws](repeat.csv) using conditional counts and sums, with 2,097,152 new pairs per setting. Analytical risks from the conditional covariance method and the count recurrence agree within \(2\,10^{-16}\) in absolute value. The largest standardized discrepancy of the 24 risk comparisons in the new experiment is 1.884 using theoretical SEs. Original results remain visible. Quantities within one replicate share records and changes.

## Reproduce

~~~bash
export OPENBLAS_NUM_THREADS=1
for name in rare rare_kernel stopping three three_check
do
    python -m experiments."$name" || exit 1
done
for name in rare_paths rare_check extremes extreme_oracle
do
    python -m experiments."$name" --workers 4 || exit 1
done
python -m experiments.rare_audit
python -m unittest tests.test_rare tests.test_extremes
python -m figures.dates
~~~

The replay reads the first direct table and repeats its exact stream. The paired conditional checks use separate seeds. The last figure command also uses [ages](../ages/README.md) and [epochs](../epochs/README.md) tables. Seed and sample size fields use independent archive histories as units. Interventions and measurement protocols on a history are paired unless explicitly stated otherwise.
