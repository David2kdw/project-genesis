# E1 · More work per cycle can mean shorter active life

[Design](../../research/design/E-reserve.md) · [Model, assumptions and proofs](../../docs/theory/reserve.md) · [Prior work](../../literature/notes/engines.md) · [Equal total energy](../control/README.md)

A mark and the next member of an ordered stream can supply an innovation with unequal probabilities even when the mark and each new input separately look uniform. A specified ideal transducer can consume this resource. It does not create the structure in the stream. The transducer, compatible trace, bath, external drive and clock are supplied. All lifetimes in this study count cycles. Recovering a wall-clock time or a sustainable power requires further physics.

![Two objectives and numerical scaling checks](../../figures/png/reserve.png)

## Two objectives

In A and B the input has binary innovation probabilities .9 and .1, load \(h=I/2=0.184032\) in \(k_BT\), \(I=D(P\|u)\). The setting on the horizontal axis is the first component of a response vector chosen before observing the innovation. The fixed setting maximizing mean output is .900. The fixed setting attaining the best large-capacity lifetime exponent is .706004. Both give positive mean net work. With increasing usable reserve \(H\), their log expected durations divided by \(H\) approach different limits. A zero exponent does not imply zero duration.

| Setting | Mean work before load | Mean net | Variance | Worst net loss | Lifetime exponent |
|---|---:|---:|---:|---:|---:|
| .900000 | .368064 | .184032 | .434502 | 1.793470 | .601290 |
| .706004 | .257408 | .073376 | .069073 | .715075 | 1.508086 |

The second response reduces exposure to uncommon adverse inputs. Its log-score penalty is real even with perfect knowledge of the law. This is a conditional distinction between objectives. It does not imply an evolutionary preference for either one. [ideal.csv](ideal.csv) also varies \(p=.6,.75,.9,.98\), load fraction .2, .5, .8 and the order controlling the tilt. The optimizer for a negative exponential work moment is established prior theory. The stopped, reflected, adaptive upper bounds require separate arguments.

## Independent computation of fixed-response durations

Panel C shows scaled estimates divided by their predicted limits. The basic ladder gives net increments \(+1,-3\) in units \(\ln(2)/2\), starting at \(N\) and stopped strictly below zero. It can be realized by a single fixed setting .8 and load \(\ln(2)/2-\ln\cosh(\ln 2)\). The input probability varies. Accordingly this panel checks the **fixed-policy** scaling laws. In particular the zero-drift row at .75 does not put the best possible response to this same physical load at criticality. The same integer walk at .75 can alternatively be realized by the mean maximizer .75 with load \(I(.75)\) and energy unit \(\ln(3)/4\), which is genuinely at the optimal threshold.

| \(p\) | Quantity | At \(N=16384\) | Limit |
|---|---|---:|---:|
| .60 | \(E\tau/N\) | 1.666618 | 1.666667 |
| .75 | \(E\tau/N^2\) | .333422 | .333333 |
| .83 | \(\ln(E\tau)/N\) | .234581 | .234392 |
| .95 | \(\ln(E\tau)/N\) | .817384 | .817254 |

The [ladder table](ladder.csv) uses an integer recurrence with rational output. A blank linear mean at large \(N\) means the natural logarithm is provided instead. Near-singular floating-point matrix solutions are diagnostic only. They can produce a [spurious plateau](../../research/failures/reserve-matrix.md). For small systems [samples.csv](samples.csv) compares 11 independent sets of 32,768 uncensored paths with exact first and second moments and a separate transition-matrix survival calculation. Largest absolute standardized differences are 1.702 for means and 2.135 across the reported tail comparisons. Multiple tail points share a sample. These are implementation checks, with no observational data.

## Rebuild

From the repository root, with the analysis dependencies installed, run

~~~sh
OPENBLAS_NUM_THREADS=1 python -m experiments.reserve
python -m unittest tests.test_reserve
~~~

Run the [E2 rebuild](../control/README.md) before generating the combined figures. The natural-log columns are portable. Matrix condition diagnostics can vary by BLAS implementation. Every computed cycle starts with an already functioning mark and an externally prepared environment.
