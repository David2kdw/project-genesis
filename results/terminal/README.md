# H4h · Age-dependent survival on the prism

[Origin](../../research/design/H-terminal.md) · [Test specification](../../research/design/H-terminal-test.md) · [Theory and proof](../../docs/theory/terminal.md) · [Input file](../../configs/terminal.json) · [中文记录](../../research/journal/41-terminal.md)

How many apparently active systems will be gone by the next inspection? In H4d, 1,920 paths disappeared between t and 2t, where t depends on the size and the rules. The H4h calculation uses two sources of randomness. Early differences in label shares are approximated by a single absolute normal variable. Near extinction, descendants of a single active position have common ancestry. The probability of any activity therefore differs from a calculation that treats the final occupants as independent.

At age j the proposed probability is the average of \(1-\exp(-c_b K n_j)\) over the random initial bias, where \(n_j\) is the deterministic density. The coefficient \(c_b\) is the asymptotic ratio of a single family's survival probability to its expected size in the uncongested, blank-record limit. At setting .14 this ratio is .184822. “Family” here just means descendants of one model position. The three comparisons in the archive set \(c_b=1\) (individuals), keep \(c_b\) but remove the random bias (balanced), or use just the [long-residence probability](../../docs/theory/prism.md) for every age (plateau). The last has a built-in error at age zero.

## New histories

After inspection of the previous experiment we selected a new setting .14, three new capacities and two new target probabilities. Targets concern long residence. They were set by the earlier deterministic inversion, without fitting random paths. Both the observation rule and errors were fixed in b02011c before inspection of the exploratory curve scores. Six full curves were committed in 86f2640 before the independent sample at 6bf0ed2. These are local timestamps. No external registration or validation is implied.

![Independent age tests of the family approximation](../../figures/png/terminal.png)

There are 4,096 independent histories per row. **Primary errors** below are the signed differences (sample minus forecast, percentage points) at the largest absolute discrepancy among every whole age from 0 to 4t. The comparison column gives the largest absolute discrepancy without family clustering, which may occur at a different age. A loss between inspections means \(t<T\le2t\).

|K|Target|t|Peak age|Signed peak (pp)|Independent peak (pp)|Losses|Forecast|Independent|
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|250,000|25%|901|824|+3.35|34.45|102|104.9|359.3|
|250,000|75%|901|795|−3.75|13.45|198|205.0|555.4|
|8,000,000|25%|1,152|1,009|+2.74|33.57|119|124.0|426.7|
|8,000,000|75%|1,152|1,045|−.85|11.37|239|236.6|620.1|
|100,000,000|25%|1,335|1,295|+1.32|35.32|145|138.9|477.2|
|100,000,000|75%|1,335|1,474|+.90|11.59|231|258.6|661.3|

* The average largest absolute error is **2.15 percentage points**. Without clustering it is 23.29, without early random bias 54.30, and for the constant long-residence forecast 50.00. Mean absolute errors over ages 1 through 2t, averaged equally across cells, are .77, 2.07, 28.25 and 22.98 points respectively. No rise in the family survival formula was observed on these grids.
* Uniform empirical CDF radii are 2.122 points per cell at 95% and 2.587 jointly across the six cells by a union bound. See the [Massart and Reeve source notes](../../literature/notes/sky.md). Each path still active at the horizon is assigned loss at 4t+1 for this argument only, giving the observed CDF up to 4t. Both 250,000 cases and the 25% case at eight million **exceed even the joint band**, also allowing for the quadrature tolerance below. This rejects exact finite equality to the candidate family curve on this grid. It is compatible with an absolute error tending to zero.
* At the first, second and last inspections, 13,508, 12,474 and 12,474 paths were active. Observed losses between the first two were **1,034**, against 1,068.04 predicted or 3,100.04 without clustering. The plug-in sampling standard deviation of the sum is about 31.4 (sum the six independent binomial variance estimates). This count was secondary. Agreement on it would not imply that all intermediate probabilities were correct. No loss between 2t and 4t was observed. Remaining lifetimes are censored and could include very different tails.

Here \(t=\lceil H\log K\rceil\) and \(H=1/(2J)+1/|\log a|\). The calculations in the theory note give an additional positive term proportional to \(\log\log K\) for the rapid losses under bounded competition. In this limit survival at t tends to one, whereas survival at any fixed larger multiple of t may tend to an interior value. Its effect at the actual sizes depends on the remaining terms. For example, at the largest capacity and lower target only 1,205 of 4,096 starts were still active at t.

## Earlier histories and limitations

On the exploratory 48 conditions of [H4d](../prism/), after seeing the original discrepancy, we obtained 2,087.4 versus 4,981.4 predicted losses, with and without the family correction, compared with the original 1,920. The average supremum error of the family approximation was 5.75 points. Across K from 8,000 to 125,000,000, the corresponding averages for eight cells each were 17.19, 7.56, 3.31, 2.07, 2.27 and 2.11 points. All 13 misses of the joint 48-cell band were in the first two sizes. A model omitting the role of early fluctuations, changes in label composition or shared ancestry can give the right final fraction for the wrong reason.

These results are for frozen rules, no immigrants, six symmetric labels and rapid mixing of records. The age here is update count from a known preparation. The ability to predict a decay curve under those conditions does not identify the age of an observed object, its underlying mechanism or its mean lifetime.

## Reproduction and files

~~~sh
export OPENBLAS_NUM_THREADS=1
python -m experiments.terminal existing plan
python -m experiments.terminal existing score
python -m experiments.terminal_trial forecast --workers 2
python -m experiments.terminal_trial draw --workers 2
python -m experiments.terminal_trial score
python -m unittest tests.test_terminal
python -m figures.terminal
~~~

The first two commands require the earlier H4d files. The fresh test stands alone. The two scoring steps can use committed data. The [new sources and deterministic cuts](predictions.csv), [bracket witnesses](brackets.csv) and [formula ranges](formula.csv) follow the [arithmetic of H4d](../../docs/theory/prism-arithmetic.md), here using .09 as the lower comparison level, checked by the same code. The resulting ranges concern the late formula only.

* Existing and fresh are separate file prefixes. Forecast CSV files include the coefficient, truncation age, time expansion, grid size, any rise in the proposed formula and the four forecasts at t and 4t. Curves NPZ files contain one array per id, ordered by age then prediction name (models). Counts NPZ files have the number active by age, **before any normalization**. [Fresh paths](fresh_paths.npz) follow the earlier [prism archive layout](../prism/).
* [New metrics](fresh_metrics.csv), [selected ages](fresh_ages.csv), [losses by interval](fresh_extra.csv) and [summary](fresh_summary.csv) report raw proportions. The corresponding [earlier metrics](existing_metrics.csv), [ages](existing_ages.csv), [losses](existing_extra.csv) and [summary](existing_summary.csv) use the original sample without replacement by new draws.
* [Integration](../../experiments/terminal_clock.cpp) uses 4,096 equal probability bins of the half normal with clipped bias. The integrand is monotone in bias, so its midpoint average differs from the exact average by at most \(1/(2\times4096)\) in absolute probability by bounding the variation in each half bin. This bound assumes exact function values. Use stable exponential differences, replace \(1-e^{-x}\) by 1 for x above 40, and stop paths when further terms are negligible by the high or low invariant comparison. The low stopping rule bounds later \(Kn\) by \(10^{-22}\). The high cutoff requires \(c_b K\theta>40\). The omitted relative branching-product tail is below \(2\times10^{-15}\) in exact arithmetic. Floating error is checked against direct iteration on small grids. No interval bound for the full age calculation or the underlying stochastic approximation is claimed.
