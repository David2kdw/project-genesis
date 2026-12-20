# C1 · Correlated arrivals

[Design](../../research/design/C-coverage.md) · [proofs and assumptions](../../docs/theory/coverage.md) · [literature](../../literature/notes/light.md). Recreate with `OPENBLAS_NUM_THREADS=1 python -m experiments.coverage` from the repository root. No network access.

## Equal means, unequal silence

Steady Poisson origins at 0.04/year, with five ten-year transmissions per origin. The singleton uses 0.2/year. The 0.8 c stress test makes observed overlaps appreciable. Movement refers to a succession of distinct fixed sites. No individual transmitter moves. The same source motions are not typical stellar velocities.

| Arrival pattern | Mean | Variance | Exact P(zero) | Simulated |
|---|---:|---:|---:|---:|
| Independent singleton | 2 | 2 | .13534 | .13562 |
| Chain, simultaneous slice | 2 | 2 | .13534 | .13524 |
| Chain, closer by 8 ly per step | 2 | 6.8 | .48675 | .48658 |
| Chain, farther by 8 ly per step | 2 | 2 | .13534 | .13653 |
| Direction drawn for each origin | 2 | 4.4 | .25666 | .25613 |
| Direction drawn for whole universe | 2 | 4.4 | .31104 | .31103 |
| Coeval siblings, simultaneous slice | 2 | 10 | .67032 | .67019 |
| Coeval siblings, past light cone | 2 | 2.64 | .18637 | .18625 |

The direction mixtures share the first two moments but have different void probabilities. A slower inward chain at 0.4 c shows no simultaneity effect under stationarity. All marginal equalities at stationarity here are mathematical consequences. At observation date 125 with origins only since date zero the outward chain has mean 0.68 and the siblings have none visible, compared with 2 on the simultaneous slice. In the inward model, independently detecting 30% of pulses gives P(zero) .65517 versus .80574 when whole families are seen 30% of the time. The means are both 0.6.

## Repeated looks

The single-instant inward family width is 18, versus total emitting time 50. All arrivals form one connected interval. Conditional on silence now and perfect detection, the next 10 years are silent with probability \(\exp(-0.4)=0.67032\). The outward family instead has four 8-year gaps. Its probability is \(\exp[-0.04(10+4\times8)]=0.18637\). Conditional on an already silent interval longer than 8, both have the same forward waiting rate. This is a property of ideal continuous monitoring with stationary Poisson origins and the specified families. No observing program is assumed to have achieved it.

## Files and checks

- [counts.csv](counts.csv) contains 96 cells × 120,000 independent universes with seeds, analytic values, direct estimates, exact standard errors and standardized residuals. Empty z means a deterministic result. Direct simulation samples every origin uniformly in a bracket containing the entire contributing range with Poisson bracket count. It evaluates signal ages, without using the interval sweep. The largest absolute z was 3.00 for the mean, 2.91 for the null fraction, and 3.39 for the unbiased sample variance. None crossed the prespecified mean or null flag of five. These are implementation checks across dependent summaries, not tests against the sky.
- [spectra.csv](spectra.csv) gives each multiplicity width before mixing and thinning. The global case is mixed after computing the conditional count laws. [repeated.csv](repeated.csv) reports stationary two-instant and continuous-window probabilities for gaps up to 100 years. The log ratio compares joint silence with the product of the marginals. Repeated visits count distinct pulses, with the global mixture omitted here. All are analytic evaluations.
- [Tests](../../tests/test_coverage.py) include exhaustive half-cell hit counts for random integer schedules, overlap rules, a counterexample for unequal lengths, binary observational equivalence, and synthetic window and spacing checks.
