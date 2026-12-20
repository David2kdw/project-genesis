# C5c · Acceleration without competition

[Prediction](../../research/design/C-fresh.md) · [calculations and limits](../../docs/theory/continuity.md) · [bounds.csv](bounds.csv)

Every launch succeeds, reaching a fresh site. A site lives 16 kyr and launches a Poisson mean 1.5 children at ages uniformly distributed from 2 to 12 kyr. All legs in one setting have the same length. Each row below averages over one root with age uniformly distributed from 0 to 200 kyr. Viable means an active member now or an actual activation later. Numbers are model calculations, rounded. No site geometry or fitted travel distances are used.

| Length (ly) | Speed / c | Delay (kyr) | Mean active sites | Probability active | Probability viable |
|---:|---:|---:|---:|---:|---:|
| 25 | .005 | 5 | 143.4 | .6437 | .6439 |
| 25 | .020 | 1.25 | 3,336 | .6354 | .6354 |
| 25 | .080 | .3125 | 12,712 | .6333 | .6333 |
| 100 | .005 | 20 | 3.44 | .5734 | .6759 |
| 100 | .020 | 5 | 143.4 | .6437 | .6439 |
| 100 | .080 | 1.25 | 3,336 | .6354 | .6354 |
| 200 | .005 | 40 | .933 | .3533 | .7090 |
| 200 | .020 | 10 | 19.84 | .6468 | .6551 |
| 200 | .080 | 2.5 | 871.6 | .6382 | .6382 |
| 300 | .005 | 60 | .406 | .2356 | .7320 |
| 300 | .020 | 15 | 6.75 | .6238 | .6658 |
| 300 | .080 | 3.75 | 316.7 | .6411 | .6411 |

The probability of current activity can rise, fall, or peak at intermediate speed. For example at 100 ly faster arrival first eliminates many long gaps, then brings the endings of short families forward. The latter effect also occurs in cases where there are **no gaps** and the mean number of active sites increases. This is possible without competition. The table gives a controlled counterexample to inferring the number of living independent origins from a count of living sites. The largest means are characteristic of an unlimited exponential tree and cannot be projected onto a finite disk.

For each of T=100,150,200 kyr, all comparisons across the three speeds, with distance held fixed, have the same direction within each column below. Each pair of signs gives the changes from .005 to .02 and from .02 to .08.

| Distance (ly) | Active, uniform age | Active, exact age T | Viable, either | Mean sites, either |
|---:|:---:|:---:|:---:|:---:|
| 25 | − − | − − | − − | + + |
| 100 | + − | + − | − − | + + |
| 200 | + − | − − | − − | + + |
| 300 | + + | + − | − − | + + |

Averages and single-age calculations can even disagree in sign. The mean-site increase for a single founder age in this grid is not a theorem of the coupling. Age-averaged mean and viability comparisons follow from the stated coupling, so they check the implementation. R and V agree exactly in all cases with delay at most 4 kyr.

## Error and reproduction

The frequency of mesh points per kyr is 32,128 or 512. For the finest mesh, the widest age-averaged active-probability enclosure is .000105 wide or less, down from .001668. For age-averaged viability that width is below .000009. Pointwise active and viable enclosures are narrower than .000233 and .000018, respectively. The signs in the table are resolved at the finest mesh. All 216 deterministic mean enclosures cover the independent rational convolution results. The decimal columns for display lose precision. Use lo_num/den and hi_num/den as integer fractions to recover the bounds. The exact_mean column prints rounded values of rational results. Each delay is a terminating binary fraction. No random simulation was needed for this comparison.

    python -m experiments.fresh --workers 4
    python -m unittest tests.test_fresh
