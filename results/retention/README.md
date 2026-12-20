# D1e · How long does an input matter?

[Design](../../research/design/D-retention.md) · [Proofs](../../docs/theory/retention.md) · [Empirical source and measurement choices](../flights/README.md) · [A possible observation](../linkage/README.md)

A system receives one independent vector per round and forms a convex combination with its state. Compare H, keeping half at each update, R, keeping \((4^t-1)/(4^t+2)\) after input \(t\), and E, keeping \(t/(t+1)\) so that each contributing input has equal weight. All share a fixed representation. None experiences a cost or change in preferences. See [research context](../../literature/notes/collective.md) for the earlier averaging proposal and other possible processes.

![H and R have identical variance trajectories but divergent influence of the first input](../../figures/png/retention.png)

*Figure D2. Analytical values, with alternating symbols on overlapping curves. Left, covariance multiplier for iid inputs. Right, change per unit change of input one, keeping all later inputs fixed. The limit annotation is for R.*

H and R have the same covariance at **every** round. At five, the variance factor is .3359375, equivalent to 2.977 equally weighted independent inputs. The first input survives four halvings with weight 1/16 under H and has weight .393103 under R. Their respective limits are zero and .391571. With Gaussian inputs the entire single-round distributions match. Even a perfect survey of independent systems with known ages cannot separate the mechanisms then. With equiprobable scalar signs the fourth moments already differ in round three (.28125 and .29977). [Rational checks and bounds](exact.csv) include 20 rounds.

## A synthetic test using observed shapes

The nine usable solo paths at the last release of block 1 provide a **finite input distribution**. Match lengths at 101 evenly spaced arclength fractions, or times at 101 evenly spaced fractions of duration, including the two constructed endpoint links. Use each representation as given through all later linear combinations. For each axis, enumerate all sequences of one through five independent uniform draws with replacement. There are 59,049 sequences at five. The input bank is held fixed, so completeness of enumeration only removes Monte Carlo error. These are artificial histories, with no claim of 59,049 independent field observations.

| Alignment | Rule | MSE to straight line (m²) | Founding replacement (m²) | Mean efficiency | SD |
|---|---|---:|---:|---:|---:|
| Length | H | 141,560 | 1,157 | .93448 | .03350 |
| Length | R | 141,560 | 45,765 | .93512 | .03186 |
| Length | E | 121,431 | 11,846 | .94816 | .02077 |
| Time | H | 157,971 | 1,334 | .93299 | .03623 |
| Time | R | 157,971 | 52,784 | .93350 | .03439 |
| Time | E | 134,755 | 13,663 | .94725 | .02252 |

Means at input five. Squared distances average over knots, summing over the two spatial coordinates. Replacement is expected squared displacement after independently redrawing only the founder. Its ratio R/H, about 39.56, is fixed by the squared coefficients. Efficiency divides endpoint distance by polygon length and is nonlinear. The maximum absolute discrepancy between H and R efficiency CDFs at five is .05809 by length and .05793 by time, with integrated absolute discrepancies .00276 and .00317. [Full bank](bank.csv) gives variance, squared bias, error, regression slope and efficiency. [Distributions](distribution.csv) include signed means (first minus second).

The [Gaussian control](gaussian.csv) uses 65,536 paired histories per axis, seeds starting at 16421000. A linear transformation of independent standard normals matches the bank's population covariance in its possibly singular span. The largest absolute standardized discrepancy for checks with a theoretical value was about 2.505. At five, the [paired H minus R mean efficiency](differences.csv) divided by its Monte Carlo standard error was .59 for length and −1.06 for time. Equality in law follows from the proof. This numerical check could miss a small implementation error.

## A limit on interpretation

[Observed centered cross-time slopes](observed.csv) use available replacement chains from the original measurements. In length coordinates the slope for 1–2 was .553 (.449 to .633 omitting one chain), for 1–5 it was .0498 (−.0182 to .0824), for 4–5 it was .0065 (−.058 to .134). Omission ranges are diagnostics, without confidence coverage. The last slope is small even relative to H's prediction of .5. Paths are realigned at each observation, the same site and conditions can affect different flights, and inclusion depends on return and separation. Both simple laws may be badly misspecified. Inferring retained weights from these slopes would need assumptions the archive cannot check.

## Reproduce

Use the first [optional archive and measures](../flights/README.md#reproduction) for the empirical and matched normal controls. Full ZIP via --path is also supported. Exact recursions and plots from the committed summaries are available offline.

    OPENBLAS_NUM_THREADS=1 python -m experiments.mixture
    python -m unittest tests.test_mixture
    python -m figures.memory
