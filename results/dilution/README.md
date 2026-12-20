# C4c · An extreme range comparison

[Design](../../research/design/C-dilution.md) · [model, assumptions and proofs](../../docs/theory/dilution.md) · [CNS5 counterpart](../budget/README.md).

What happens when expanding the set of receivers splits a **fixed** sending budget more finely? Every active point attempts to reach a Poisson number of independently chosen neighbors with replacement, mean m. All sites may be used at most once. Fraction reached is averaged over a uniform starting vertex, including that vertex. We constructed a chain of s dense cores joined via gateways. At fixed s all budgets are the same for short and long range. As s increases both m and packing density grow. There is no astronomical calibration of this arrangement.

![Analytic bounds and event checks on synthetic chains, contrasted with static CNS5 geometry](../../figures/png/dilution.png)

A. Lines show upper bounds with the band down to the lower bound, visible chiefly at s=2. Hollow dots are simulations of directed links integrated over all roots. Range 1.2 can nearly eliminate reach when new local contacts draw budget from gateways. The extra-budget rule funds new contacts without reducing intensity on existing links. The constant-budget control that ignores new contacts coincides with range 1. Positions were checked at increases .2 and .001 on s=2,3,4. The proof allows any fixed increase in (0,.2]. B. Simulated attempts at measured positions, as [specified here](../budget/README.md), with pointwise simulation errors of 1.96 SE and lines between tested ranges for readability. CNS5 positions from Golovin et al., [CDS VizieR](https://doi.org/10.26093/cds/vizier.36700019).

## What was evaluated

| s | Positions | m | Range 1 | Range 1.2 | Range 1.2, extra budget |
|---:|---:|---:|---:|---:|---:|
| 2 | 36 | 8 | .7908–.8378 | .6879–.7288 | .8479–.8982 |
| 3 | 249 | 27 | .90147348 | .49198418 | .94126545 |
| 4 | 1032 | 64 | .949679 | .352643 | .971366 |
| 10 | 100020 | 1000 | .999685 | .118904 | .999835 |

The first row displays an outward interval, later rows rounded values. [certified.csv](certified.csv) has actual lower and upper endpoints with outward rounding through s=10000, using a contracted chain formula, **not** explicit positions at those sizes. budget is the reference m. The preserve mode gives some sites higher total intensity. The two intervals are disjoint even for 36 points. For the specified sequence, short-range reach tends to 1 and long-range reach tends to 0.

[events.csv](events.csv) contains 3072 full histories in aggregate endpoint form, one row per run. The full-engine shares were .8374 and .7247 at s=2, .8874 and .4948 at s=3. In [graphs.csv](graphs.csv) each row counts ordered reachable pairs using a full directed realization on a small synthetic chain. The exponential marks are shared across the two ranges for the same s and draw. [comparison.csv](comparison.csv) reports Monte Carlo standard errors and signed distance to the nearest end of the analytic interval in those units (zero inside). A finite-sample realization can lie outside a bound on the expectation.

At s=3 [paired differences](check.csv) were −.39197 (SE .00575) compared to −.40949 predicted. This was a 3.04 SE discrepancy. Of the three sizes this case was chosen after the first outputs. Using fresh random marks for 16384 new pairs gave −.41181 (SE .00140), 1.66 SE from prediction. In [check_counts.npz](check_counts.npz) the integer array pairs is draw by range (short, long), with seed as a separate scalar. These are sampling checks, alongside exact enumeration, independent algebra and direct chronological simulation.

~~~sh
export OPENBLAS_NUM_THREADS=1
python -m experiments.dilution_paths --workers 4
python -m experiments.dilution
python -m experiments.dilution_check
python -m unittest tests.test_dilution
python -m figures.dilution
~~~

Use a C++17 compiler (CXX defaults to c++). Figures additionally read the committed [budget](../budget/README.md) and [single-edge](../micro/README.md) results. No catalogue needed to rerun the synthetic chain.
