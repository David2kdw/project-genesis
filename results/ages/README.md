# D2a–d · Can successors use measurements without a common zero?

[Log, Chinese](../../research/journal/13-relations.md) · [Data model](../../docs/theory/ages.md) · [Tolerance proof](../../docs/theory/tolerance.md) · [Report quality](../../docs/theory/tags.md) · [Information](../../docs/theory/channels.md) · [Bibliography](../../literature/notes/relations.md)

A trace records a **difference** in a field between two identified sites, so each recording episode can start from its own zero. A later reader estimates a current contrast. Site identity, units, sign, target, full network access and a known measurement law are still shared. This is one part of compatibility between episodes. It does not explain the acquisition of a shared convention. All numbers here concern the stipulated model.

![Two routes and reversal of rankings with tolerance](../../figures/png/dates.png)

A shows the flow weights with the dashed edge alone old in one age pattern. B averages over the complete binary age law. In C the ordinate is (same-age miss probability − mixed-age miss probability) divided by their sum. A large relative difference can correspond to an extremely small absolute probability. All use noise variance 1/8 and unit independent Brownian drift. The estimate minimizes squared error under static unbiasedness, including in panel C.

## Timing and topology

- [Design](../../research/design/D-ages.md) and [complete census](graphs.csv). All connected labelled simple graphs on 2–5 vertices, ordered query 0 to 1. The mask selects edges in lexicographic order from the least significant bit. Equal odds of age 0 or 1. Shared draws use one age across all edges. Mixed draws are independent with the same marginal. Over 771 graphs and 55,894 mixed patterns, the largest discrepancy among covariance, flow and prediction checks was below \(4.5\,10^{-14}\). For mixed ages without tags, 373 graphs lower the MSE relative to shared timing, 145 tie and 253 raise it, with tolerance \(10^{-9}\). The sign follows from effective resistance minus one. These counts are not a network prior.
- **36 strict reversals.** With exact tags the mixed design can win where it previously lost. The first in the specified order is the five-cycle at mask 220, two routes of lengths 3 and 2. The [32 rational computations](pentagon.csv) yield average risks \(23/20\) shared, \(5/4\) mixed blind and \(17261/15540\) mixed dated. The mixed dated advantage vanishes near measurement variance .35474. Uniform drift leaves every difference unchanged. On a four-edge path mixed ages *hurt* under independent drift by 1.5 and *help* under a common fluctuating slope by 3. With Gaussian spatial covariance a single change of sign occurs between correlation lengths 1 and 2 in the [sampled settings](smooth.csv).
- [Direct simulation](simulation.csv). Binary and exponential ages on four networks, two timing designs, 65,536 histories per cell. All 16 mean squared errors were within 1.93 estimated Monte Carlo standard errors of theory. This checks the increment implementation and the untagged formula. It supplies no physical evidence for Brownian motion.
- [Tolerance design](../../research/design/D-tolerance.md) and [success counts](counts.csv). Use the rows labelled 'all' once, or the separate vertex counts, to avoid double counting. All 373 untagged MSE improvements in the census lose accuracy at width .5 and win at width 2. For a Gaussian variance mixture, \(k\) shared variances permit at most \(2k-2\) positive agreement widths unless the curves coincide. This upper bound is attainable. In [switches](switches.csv), the integer endpoints (scale \(10^{230}\)) bracket the mixed minus shared success probability and the shared miss probability at each rational width. A floating calculation locates candidates only. On the cycle the two crossings are near 1.762 and 9.315, or 1.428 and 18.387 with tags. At the latter second crossing shared failure is only about \(2.26\,10^{-36}\). Three-age examples retain four switches. For the dated example the final sign comes from the larger limiting variance, as proved in the note.

## Partial records of time

[Design](../../research/design/D-tags.md) · [Census](tags.csv) · [Rational examples](tags_exact.csv) · [Six-site check](six.csv)

Let the probability of a wrong binary date be \(p\), the signed reliability magnitude \(d=1-2p\). A circuit touching a query path allows some improvement from dates. Contact at an endpoint gives order \(d^2\) in the weak-signal limit, contact only at internal sites gives \(d^4\), otherwise tags have no value for this decision. The respective counts are 611, 9 and 151 on the smaller graphs. On 26,704 new six-site graphs the structural and projection tests agree, with counts 24,736, 412 and 1,556. Identifiers and sampling conventions are as above.

Columns opt and trust give the conditional optimum and the result of treating the reported date as certain. Number suffixes are error percentages. At 25% error the latter gave higher risk than ignoring dates on 353 of 620 graphs able to benefit. The erase suffixes are percentages of dates revealed exactly, with the remaining ones blank. Matching the mean reduction in individual time variance favors blanks with exact dates over uniform reliability in this class. Empty cells denote inapplicable switches or unscheduled computations. The numerical spectral discrepancies are below \(10^{-14}\).

## Information budgets

[Design](../../research/design/D-channels.md) · [Finite comparisons](budgets.csv) · [Seven and eight](seven_eight.csv) · [Per record](per_edge.csv) · [Total](many.csv) · [Boundary](boundaries.csv)

Here N gives every record a fallible symmetric date and E gives an exact date on a random subset. Their mutual information with true dates is matched. It is possible for N to win, reversing the variance-matched conclusion. For repeated copies of the same contrast, \(s=.125,\ p=.25\), the rational lower E risk at seven records is .28718 versus .28631 for N, while at eight the upper E risk is .25148 versus .25573. Holding the total date information fixed while the number of measurements grows yields a single crossing at about .924744 bits when \(s=.125\). Below that budget N wins. Above it E wins. The transition exists only for \(s\) below about 1.29435. This is a theorem about linear reading. [Using measurement values to infer their own epochs changes the conclusion](../epochs/README.md).

## Reproduce

Run from the repository root with the documented Python environment.

~~~bash
export OPENBLAS_NUM_THREADS=1
for name in ages age_paths pentagon tolerance tags tag_exact tag_budget budget_proof
do
    python -m experiments."$name" || exit 1
done
python -m experiments.tags --six
python -m unittest tests.test_relations tests.test_ages tests.test_tags
~~~

The figure command **python -m figures.dates** reads the existing ages, epochs and rare tables.
