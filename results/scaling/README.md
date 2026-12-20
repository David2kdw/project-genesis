# B3b–c · Checking extinction scales

## An independent encounter chain

From the repository root, run `python -m experiments.duel` with a C++17 compiler. [Plan](../../research/design/B-audit.md), [proof and parameters](../../docs/theory/critical.md), [source and reading level](../../literature/notes/extinction.md). This is a test of transfer of a mathematical prediction. All lifetimes concern the specified count chains. No sample of extraterrestrial systems was used.

YSS v2 p. 25 reports approximately 0.37 for fits to log log mean time versus log capacity at the transition between power-law and exponential behavior. A heuristic on p. 24 suggests 1/2. We obtained the following unweighted least-squares slopes on our own chosen grid. [Fits](encounter_fits.csv), [point values](encounter.csv), [error diagnostics](encounter_check.csv).

| Capacity interval, number of grid points | ν = 0.10 | ν = 0.20 |
|---|---:|---:|
| 20,000–1,000,000, 21 log-spaced, rounded | 0.35893 | 0.36004 |
| 64–134,217,728, 22 doublings grid | 0.37851 | 0.37920 |
| 262,144–134,217,728, last ten | 0.34229 | 0.34292 |
| 8,388,608–134,217,728, last five | 0.33827 | 0.33871 |
| 33,554,432–134,217,728, last three | 0.33728 | 0.33766 |

This deterministic grid has no iid sampling uncertainty. A slope of 0.37 can be compatible with a limiting log exponent of 1/3. A straight-line fit over a wider range including very small systems can move the estimate **away** from its limit. At the largest K the ratios of log mean time to \(K^{1/3}\) were 5.75182 and 4.65741, approaching the independently predicted 5.81299 and 4.71281 from below on the upper grid. The absolute differences in log time there were still −31.32 and −28.37. Using only the leading term for the mean time itself would err by many orders of magnitude. Neither the exponent nor the coefficient was determined by these fits.

**Reconstruction differences.** Equation A2 as printed in the v2 PDF assigns two horizontal complements of the form 1 minus the corresponding off-level terms. This would put total mass two on a row. We assigned each branch its event probability from A1 and applied the switch before competition. The Fig. 9 caption assigns the upper green series to ν=0.20. We find the opposite ordering on the pictured range with raw amplitude 0.4, persistence 1 and the exact critical choice \(p_B=1/(2-\nu), p_G=p_B+0.2\). The main-text timing and branch conventions, finite starting count or a different parameter convention could affect comparisons. Our own half-capacity and full-capacity starts give very close values over that range. The figure was inspected visually. We have no underlying numerical data, so do not call this a pixel-level replication or evidence of a particular bug in the authors' implementation. It is a check of a specified reconstruction.

### Avoiding catastrophic cancellation

The expected times exceed the range of unscaled double precision. Work down from K. At level n let D be the matrix of first-arrival sign probabilities at \(n-1\), b the vector of expected times to first hit \(n-1\) starting in either sign. Write \(U,W,H\) for upward, downward and horizontal transition matrices of the elementary step, including its sign change. An upward step must come back through n before descending. If \(D^+,b^+\) are the answers one level higher,
\[
 M=I-H-UD^+,\qquad D=M^{-1}W,\qquad
 b=M^{-1}(\mathbf1/K+Ub^+).
\]
At the top \(U=0\). If \(d_i=\sum_j W_{ij}\), and h,k are the off-diagonal entries of \(H+UD^+\), the diagonal of M is \((d_1+h,d_2+k)\), and \(\det M=d_1d_2+d_1 k+d_2 h\). Thus only positive sums are needed in the inversion. Propagate the current row distribution of signs down via D, adding the corresponding average of b. With two starting levels the algorithm takes constant memory and O(K) operations. Use a common rescaling for the two mean times and per-step source term. A negligible source term can underflow under repeated rescaling, so we also compare a build with an extended exponent range.

[Implementation](../../experiments/duel.cpp). On this Linux x86-64 run the greatest absolute log-time discrepancy between double and long double was \(2.41\times10^{-9}\) rounded up. Maximum return-row normalization error was under \(7\times10^{-16}\). At sizes 2, 3, 4, 5, 8, 12 and 16 a [separate rational direct solver](../../experiments/duel.py) from all ordered event types agreed with extended precision to \(4.45\times10^{-16}\) in log time after conversion. This is evidence for the computation. The [barrier proof](../../docs/theory/critical.md) supplies the asymptotic claim.

## Renewal with an endogenous record

Run from the repository root on Linux with a C++17 compiler. OpenMP is optional. The highest-resolution comparison uses several GB of working memory. In this environment the full renewal calculation took about nine minutes.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=4 python -m experiments.scaling
# Or use --serial on a toolchain without OpenMP.
```

[Plan](../../research/design/B-scaling.md), [stationary predictions](renewal_design.csv), [mean times and checks](renewal.csv). Start at K/2 with the relative sign drawn at its **large-cohort stationary weight**, or start at one with an empty register for the founder column. No subsequent seeding. H=2.1, L=0.16, u=0.64, q=0.12 and e=0.01 except for the matched synthetic controls. Slopes below use the last doubling of K in each series.

| Strategy | Last K | log mean time | Quantity for comparison | Last local value | Limit |
|---|---:|---:|---|---:|---:|
| private | 512 | 68.60 | slope of log log time vs log K | 0.990 | 1 in log-order sense |
| output, x=.15 | 512 | 50.11 | same | 0.710 | 1 in log-order sense |
| output, critical x | 4096 | 62.50 | same | 0.397 | 1/3 in log-order sense |
| uniform, critical x | 4096 | 31.46 | same | 0.400 | 1/3 in log-order sense |
| external, critical x | 4096 | 73.90 | same | 0.395 | 1/3 in log-order sense |
| output, x=.40 | 2048 | 32.38 | slope of log time vs log K | 9.47 | 15.69 in log-order sense |
| output, x=.59 | 4096 | 16.99 | same | 3.04 | 3.20 in log-order sense |
| output, x=.75 | 4096 | 9.02 | same | 1.17 | 1.19 in log-order sense |
| output, x=.90 | 2048 | 4.59 | same | 0.368 | 0.290 in log-order sense |
| output, x=.99 | 2048 | 2.88 | same | 0.132 | zero in log-order sense |

The [scaling theorem](../../docs/theory/scaling.md) gives log orders, not convergence of adjacent differences. For critical cases the [sharper result](../../docs/theory/critical.md) implies the doubling slope tends to 1/3. At the largest K the three ratios of log time to the cube root of K were 3.906, 1.966 and 4.619 versus predictions 4.692, 2.401 and 5.474. Even the largest feasible systems here are appreciably pre-asymptotic. The sharpest discrepancy for polynomial examples occurs close to the boundary where the predicted power is large. Choosing a finite size where a slope is near the asymptotic number would bias this check.

**A common error despite a matched objective.** The external sign at x=.59 gives mean action accuracy 0.777116 and low-density log growth 0.468098. Independent action policies with these two quantities matched separately require cue accuracies 0.777116 and 0.740698. They have no bad common sign. At K=64 the log mean times were 7.671, 22.089 and 18.109 respectively. Matching log growth alone still gives a lifetime ratio around 34,100. At the critical boundary, a common-error growth criterion ignores a distinction between a shared mistake and many small independent mistakes. Matching the accuracy alone also changes log growth, as expected from concavity. These are stylized comparisons holding the resource law fixed. Information sources of the specified quality have not been shown feasible in any actual system.

### Stable integration

For each n the [compiled routine](../../experiments/renewal.cpp) constructs conditional binomial masses by ratios around the mode and integrates over realized correct count. It computes two sign destinations jointly with recruitment. Tails beyond relative mass \(10^{-292}\) are omitted and the retained values normalized. The independent one-step zero probability comes from the generating function. Extreme individual zero probabilities may still underflow. The largest observed log mean was 175.15. The implementation aborts above 425 since its cutoff was not designed for timescales that long.

A naive solve of \(m=\mathbf1+Tm\) can be singular in floating point even when a theoretical solution exists. [Positive elimination](../../genesis/lifetime.py) retains transitions to absorption as their own column. At each pivot, compute the total current exit mass s directly from remaining off-diagonal entries and the absorption column. Divide those entries and the current right-hand side by s. Add the resulting row to each remaining row weighted by its flow to the pivot. The eliminated state's self-loop never has to be subtracted from one. Grouping trailing updates into panels reduces cost. Back substitution also uses positive sums. The solver costs \(O(K^3)\) operations and \(O(K^2)\) memory per policy.

The maximum one-step row mass discrepancy was \(4.00\times10^{-15}\). Comparing the reference implementation through K=64 gave a maximum absolute transition discrepancy under \(4\times10^{-16}\) and maximum relative lifetime discrepancy under \(2.1\times10^{-15}\). Through 512 the maximum relative change on increasing the cutoff to \(10^{-205}\) was below \(3.3\times10^{-15}\). Reversing the elimination order and changing the panel width through 512 and up to 4096 for the critical output case gave a maximum relative change under \(4\times10^{-15}\). These are diagnostic checks, not an interval-arithmetic guarantee. The very large mean times were integrated, not observed by waiting for a rare event in a simulation.
