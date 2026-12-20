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
