# C4d–e · Inspecting range changes one connection at a time

[Exact methods and proofs](../../docs/theory/increments.md) · Designs [C4d](../../research/design/C-micro.md), [C4e](../../research/design/C-weak.md). Follow-ups on [C4c's positive mean changes](../budget/README.md). Hypothetical single-use Poisson relays, no motion or censoring. N includes every candidate, equally weighted. A change of W ordered reachable pairs in expectation changes mean accessible fraction by W/N².

![Expected reach change in isolated four-vertex networks](../../figures/png/motifs.png)

## Isolated graphs

For each possible single undirected edge addition to graphs on two to four vertices we computed paired integer polynomials by a subset recursion. Independent summation over directed states agreed. [All graph classes](motifs.csv) include counts of labeled graph and edge choices, scaled variable z=exp(−m/base), polynomial, isolating brackets for all interior roots and signs as mean attempts m increase. Graph IDs encode isomorphism representatives. Each byte is a neighbor bit mask in hexadecimal in a canonical vertex ordering, with bit 0 indicating the first vertex. The IDs describe endpoints of a change separately and need not keep the same order.

Only two transitions can lower reach on ≤4 vertices. Adding an edge to a four-point path to create a triangle with a pendant vertex reduces expected reach for m above 8.596996. Adding a diagonal to a cycle does so above 2.181046. These fractions are for the *isolated network*. A four-point component in a 5685-object scene has a much smaller weight.

## On a fixed catalogue

We sort all candidate links of length ≤4 pc. We compare the two graphs before and after each addition. For the finite-m test we include every case where the resulting affected component has at most seven points. This restriction is determined by the expense of the exact enumeration. There were no tied single-link thresholds. The following are **calculations on nominal coordinates**, sensitive to edge order. They are separate from empirical evidence for contacts, radiation, life or occupation.

| Scene | Edges through 4 pc | Tested | Omitted | Declines at m=1 / 3 / 6 / 12 |
|---|---:|---:|---:|---:|
| CNS5 nominal | 61513 | 5611 | 55902 | 0 / 16 / 152 / 426 |
| Single or primary | 47310 | 4204 | 43106 | 0 / 24 / 88 / 281 |

[Summary](summary.csv) · [grouped changes](transitions.csv). A negative sign was assigned only when the upper interval endpoint for the change was negative. No unresolved sign in these tests. In the full sample all 426 known adverse steps at m=12 together lowered the mean by only 9.83×10⁻⁷ of the sky. The biggest was about 1.63×10⁻⁸. These numbers are **not** upper bounds for omitted large components. The sign test uses integer outward rounding. Other numerical displays use ordinary rounding. Each occurrence count refers to an addition, not an independent object or draw.

The path-to-triangle-with-leaf transition occurred 132 times, or 93 after filtering. In [255 parallax perturbations](frequency.csv) of the full sample the mean was 129.49 (central 95% 117.35 to 143.65). In 255 independent-direction skies it was 105.18 (88.35 to 122.95). The motif itself is easy to obtain. These are frequencies across Gaussian perturbations or a null law, without a correction for the discovery process.

## What happens on the omitted large components?

A limited answer uses the first two Taylor coefficients in m. [All single-edge coefficients classified](weak.csv). Leading=first means an isolated vertex was newly linked and the first coefficient positive. Positive means the first coefficient vanished and the second was strictly positive. Neither an unresolved sign nor a negative coefficient occurred. This covers **all 61513** and **all 47310** additions, at sufficiently low m. The ratio test of the theory suffices for many cases but need not pass to obtain a positive sign.

A [conservative bound](guarantee.csv) certifies simultaneous strict increase in the nominal catalogue at each edge through 4 pc for \(0<m\le5.0593\times10^{-5}\), and on the filtered sample for \(0<m\le7.0895\times10^{-5}\). The first bound from counting all paths was only 8.55×10⁻⁸ in the full sample. A revised argument couples two Poisson trees and charges changes only to potential paths encountering a revised choice. These bounds need not be close to the first actual decline. In particular neither resolves the large components at m=1. Both the finite sign results and the series expansion depend on the sending policy.

## Can an actual merger cause a loss?

No negative changes above involved mergers of components. This prompted a counterexample. [Mirrored cliques](gateways.csv) of 32 core points each with its own extra gateway contacting two core points form a 66-point sample. Joining the two gateways at m=.5 reduces W by .00231561, at m=1 it increases W by .633212. At k=24, l=2 the quadratic coefficient is exactly zero. The finite calculation is negative at m=.1 and positive at m=.5. This is a reason not to decide from a vanishing leading coefficient.

[Path plus isolated leaf](path_leaf.csv) uses m=6 log 4 and exact rational arithmetic, a path of 2h+1 points plus the isolate attached to its center. The first negative merger gain in h=1…128 occurs at h=62. At h=128, W falls by about 80.89 among 258² ordered pairs. A merger can initially reduce average access by reducing the chance of traversing a shared central point.

## Run

~~~sh
export OPENBLAS_NUM_THREADS=1
python -m experiments.motifs
python -m experiments.micro --workers 4
python -m experiments.weak
python -m unittest tests.test_motifs
python -m figures.dilution
~~~

Only micro and weak read the optional local catalogue, with retrieval and attribution in [the evidence record](../../literature/notes/sky.md). Golovin et al., [VizieR J/A+A/670/A19](https://doi.org/10.26093/cds/vizier.36700019). No individual coordinates are redistributed. The analytic merger calculations in genesis/gates.py require no catalogue.
