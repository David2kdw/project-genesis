# B4g · Interleaving sign histories without evolving responses

Run `OPENBLAS_NUM_THREADS=1 python -m experiments.banks --workers 4`. [Plan](../../research/design/B-context.md) · [derivation](../../docs/theory/contexts.md) · [data](lifetimes.csv)

In contrast with the [evolving trials](../search/README.md), every context starts with one independent sign drawn at the large-cohort stationary accuracy v. A single population of K/2 cue responders with fixed reliance x encounters one uniformly selected context per renewal. Signs update only on visits. Compute survival in the same finite joint kernel over current counts and correct actions as [B3a](../finite/README.md). Given b bad contexts out of C, the observed sign is wrong with probability b/C. It either remains wrong (b stays fixed) or becomes good (b decreases by one). Similarly for a good sign. This reduces the number of positive states to \(K(C+1)\). The matrix is block tridiagonal. We exploit its verified bandwidth in [positive elimination](../../genesis/lifetime.py).

For K=256 mean times to losing all carriers are

| q | x | C=1 | C=16 | Fresh common sign | Power at fixed C | Fresh-sign power |
|---|---|---:|---:|---:|---:|---:|
| .01 | .59 | 234,634 | 24,127,372 | 175,483,431 | 4.110 | 8.097 |
| .01 | .75 | 3,963 | 253,295 | 1,984,106 | 1.576 | 4.299 |
| .01 | .90 | 253 | 4,737 | 29,318 | .473 | 2.293 |
| .12 | .59 | 8,788 | 40,662 | 78,058 | 3.200 | 4.466 |
| .12 | .75 | 357 | 1,255 | 2,174 | 1.191 | 2.038 |
| .12 | .90 | 45 | 102 | 122 | .290 | .722 |

A fresh common sign has accuracy v on each renewal and is independent of the past. It is the **infinite-context-first** limit of this initial condition. A private cue is independently sampled for every user and would be a different control. The declared fixed-C exponent uses the opposite order of limits. Neither limit determines the magnitude of finite-size effects. For q=.01 and x=.59 there is a roughly 103-fold increase in mean time at C=16 relative to one context, even though the fixed-C log exponent is identical by the product argument. There is no assertion of monotonicity for general signs, start conditions, or memory depths.

**A numerical failure.** The first implementation checked the spectral radius by a generic nonsymmetric eigenvalue call. At the last C in the table the tilted matrix was sometimes sensitive enough to produce a discrepancy near \(5.82\times10^{-6}\), failing our \(10^{-8}\) check. For the tridiagonal tilted matrix, positive off-diagonal pairs allow diagonal similarity to a symmetric tridiagonal matrix whose off-diagonal entries are the geometric means of the two originals. The diagonal is unchanged. With this form the maximum discrepancy was \(2.56\times10^{-15}\) rounded up. An independent calculation of the componentwise relative eigenvector residual with the product vector at the predicted root gave at most \(2.89\times10^{-15}\). The problematic generic diagnostic is retained in the table. The largest finite mass discrepancy was below \(1.34\times10^{-15}\). [Tests](../../tests/test_contexts.py) enumerate small labeled banks, verify the reduction, compare dense and banded solvers and use the independent external-refresh limit.
