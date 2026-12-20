# C4c · How much of the opportunity graph can one root reach?

Use [CNS5 geometry](../sky/README.md), [single-use Poisson sending](../../docs/theory/dilution.md) and a uniform root. Only coordinates and selection flags come from observations. Supposing every object available, every flight successful at a fresh location, with static geometry and no deadline, gives a restricted experiment. It is silent about how civilizations form. [Design](../../research/design/C-dilution.md) · [comparison figure](../../figures/png/dilution.png).

| Max link length (pc) | m=1 | m=3 | m=6 | m=12 | All links |
|---:|---:|---:|---:|---:|---:|
| 2.00 | .00043 | .00173 | .00609 | .01229 | .01433 |
| 2.15 | .00047 | .00347 | .09737 | .25520 | .27652 |
| 2.30 | .00051 | .01240 | .57779 | .77528 | .80679 |
| 2.50 | .00058 | .19556 | .85822 | .91937 | .92921 |
| 3.00 | .00076 | .76433 | .97857 | .99575 | .99754 |
| 4.00 | .00117 | .86204 | .99220 | .99984 | 1.00000 |

Entries are average accessible fractions of 5685 vertices including the starting one. At 2.5 pc and m=3, observed geometry gave .19556 (MCSE .00198), single/primary .13222 (.00171), directional control .37161 (.00201) and intact .1 pc groups .21988 (.00279). The opportunity upper bound .92921 in the first case does not imply wide reach under arbitrary sending rules.

None of 144 paired adjacent increases (4 scenes × 4 finite budgets × 9 increments) decreased the sample mean. The smallest change divided by its Monte Carlo SE among them exceeded 12. This is a check of a **finite grid** after knowing the geometrical curves. It does not establish monotonicity between the tested ranges. A subsequent [single-edge calculation](../micro/README.md) finds very small violations under these rules. The choice of targets matters. [A constructed counterexample](../dilution/README.md) demonstrates that far larger declines are possible.

The [numeric archive](pairs.npz) contains the reachable ordered pair counts including self. Dimensions of pairs are scene × 128 batches × 8 drawings × 10 radii × 5 budgets. Read axis labels from scenes, radii and budgets. The last budget is infinity. Divide by sizes squared, not by the sample size used in another scene. For fixed scenes (all and primary) use 1024 independent graph draws. For angular and rigid the 128 independent skies are sampling units with 8 conditional draws each. seeds stores one per batch, where random sky uses that seed and the marks use seed+1. For each draw the same unit-exponential marks are shared over all range and budget choices. [Summary](summary.csv) MCSEs and quantiles are over the sampling units, including conditional averages of eight for randomized skies. change refers to the difference from the previous radius with the same budget. The upper column only counts geometry. No personal or per-object rows are distributed.

~~~sh
# Re-read the archive and verify summaries without the catalogue
python -m experiments.budget --summary-only
# Recreate all counts with the local CNS5 file and a C++17 compiler
OPENBLAS_NUM_THREADS=1 python -m experiments.budget --workers 4
python -m figures.dilution
~~~

Source attribution, version checks and retrieval instructions are given in [the catalogue record](../../literature/notes/sky.md) and [C4a](../sky/README.md#reproduction). Data courtesy of Golovin et al., [CDS VizieR J/A+A/670/A19](https://doi.org/10.26093/cds/vizier.36700019).
