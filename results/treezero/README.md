# C4h–i · Unlimited growth can coexist with weak limits

[Finite-network problem](../observer/README.md) · [model and proofs](../../docs/theory/treezero.md) · [first analysis plan](../../research/design/C-treezero.md) · [follow-up](../../research/design/C-phase.md)

A null means no mark in a receiver's entire reachable set, omitting the receiver. We consider all generations to depth n in an ideal b-ary tree. Each incoming bond is independently open with probability p. The mark probability is f. U is the upper endpoint after a **hypothetical** null at level α, with α=.05 unless specified otherwise. Only the implemented assumptions are being tested.

![The shaded binary-tree region allows persistent growth with a nonzero limiting upper bound. On the right, a slight change in the bond probability makes the endpoint flatten with depth. The independent curve is the upper bound computed from the mean alone.](../../figures/png/treezero.png)

The shaded binary-tree region allows persistent growth with a nonzero limiting upper bound. On the right, a slight change in the bond probability makes the endpoint flatten with depth. The independent curve is the upper bound computed from the mean alone.

## Thresholds

Propagation can survive forever with positive probability for \(p>1/b\). U stays at 1 for \(p\le 1-\alpha^{1/b}\). U stays bounded away from zero until \(p\ge p_*=(1-\alpha^{1/b})/(1-\alpha)\), when the chance of a finite ancestral cluster falls to or below α. At p* the probability of being fully isolated is **less** than α. The distribution of small finite clusters still controls the limit.

For b=2 the three thresholds are .5000, .7764 and .8172560. At p=.8 the chance of a finite cluster is .0625 and the limiting U is about .40983, although the mean number of potential sources grows exponentially. With private redraws at precisely the same per-source probabilities U would tend to zero. The receiver can sample a tiny component even when distant components are huge.

## Calculations

There are 330 deterministic brackets with b=2,3,8 and n=1,2,4,...,512. In each row of [rates.csv](rates.csv), predicted is the asymptotic decay exponent and scaled is U times its compensating exponential. All logarithms are natural unless specified. The theoretical rates below refer to \(-\log U_n/n\). For each b, perturbations “slow” approach p* at speed \(.01\exp(-cn/2)\) and “fast” at \(.01\exp(-2cn)\), rounded to 25 significant decimal digits for the numerical experiment. c is the critical exponent of **this inverse probability**.

| b | p* | Predicted c | Observed at 512 | Slow below, predicted / observed | Slow above, predicted / observed |
|---:|---:|---:|---:|---:|---:|
| 2 | .817256 | .33017 | .32899 | .16508 / .16793 | .41076 / .40761 |
| 3 | .664839 | .45173 | .44984 | .22587 / .22831 | .57107 / .56687 |
| 8 | .328783 | .61029 | .60764 | .30515 / .30622 | .78869 / .78386 |

The finite-depth differences here include the predicted multiplicative factors. At n=512 rounding p* to four decimals changes \(\log_{10} U_n\) from −73.15 to −107.42 for b=2, from −100.02 to −2.96 for b=3 and from −135.11 to −212.36 for b=8. The rounded b=3 value (.6648) lies below p* and gives limiting U≈.001109. Large depths amplify tiny input changes. There is no suggestion that p is known with anything like the necessary precision.

[brackets.csv](brackets.csv) records decimal endpoints as strings so they survive even below double precision. Rebuild p from case and shift with integer outer bounds on the relevant root of 1/20. The sparse, growth, trapped, interior and high choices are \(1/(2b),1/b,(p_0+1/b)/2,(p_0+p_*)/2,(1+p_*)/2\) respectively. The midpoint interior cases have the same limit by algebra. Relative bracket width is at most \(10^{-13}\). The independent checker evaluates the recurrence with floor and ceiling division using scale \(10^{\rm precision}\), taking the appropriate extreme p at each endpoint. If both endpoints are 1 it checks the isolation probability. Predictions and logs are reported approximately. The rigorous finite checks are for the U brackets.

## A small residual and what it means

At b=8 and p=p*, the scaled value was 3.88053633, 3.88054029, 3.88053885 and 3.88053605 at n=64, 128, 256 and 512. This exceeds numerical bracket width. The [phase calculation](../../docs/theory/treezero.md#5-the-multiplier-can-depend-on-phase) predicted these changes. [phase.csv](phase.csv) compares the critical case and two perturbations of order \(\exp(-cn)\) for each b. The largest absolute relative difference over the nine cases was \(3.96\times10^{-4}\) at n=32 and \(2.10\times10^{-8}\) at n=64. From n=128 it was below \(3\times10^{-15}\) on this grid. The predictor is a high-precision approximation checked against direct finite inversion.

A separate integer calculation with \(b=4,\ m=1+\sqrt2,\ \alpha=m^{-4}\) bounded three limiting constants strictly apart at about 4.19019 ([certificate](phaseproof.csv)). This is a deliberately constructed counterexample to convergence of the rescaled endpoints. A geometric offspring control has the same multiplier, 2.25, on both parity subsequences, as [controls.csv](controls.csv) illustrates. These small phase effects concern discrete generation counts, without an observed analogue. The known precedents for multiplicative periodicity in branching are discussed in [the reading notes](../../literature/notes/sky.md).

## Reproduction

    python -m experiments.treezero --workers 4
    python -m experiments.treezero --check
    python -m experiments.phase --workers 4
    python -m experiments.phaseproof
    python -m unittest tests.test_treezero

Only integer and decimal operations determine the checked brackets. Floating-point numbers help choose precision, and provide readable summary statistics. A failure to decide a sign stops the calculation. No catalogue or external data needed.
