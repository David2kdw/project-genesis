# B4c · Look actively for reversals of the access effect

The four B4a primary comparisons all showed lower endpoint survival for the group allowed to read the endogenous record. Avoid interpreting this as a general law. No change in the update law, same neutral start, 360 visits, no new arrivals, majority readout, iid contexts with a visit clock, full signed strategies and the B4a probabilities of strategy changes. Vary ten inputs jointly. The objective is to find reproducible counterexamples at different parameters and report how often the screen is uninformative. The design is not a distribution over actual habitats.

Use a scrambled ten-dimensional Sobol net of 256 points from a NumPy generator seeded 73511, SciPy qmc.Sobol, in this order.

| Variable | Map from coordinate p |
|---|---|
| H | 1.45 + 1.4p |
| L | 0.08 + 0.62p |
| u | 0.505 + 0.335p |
| q | 0.001 × 400^p |
| e | 0.002 + 0.148p |
| Fixed charge for sensing | 0.20p |
| Charge per unit of reliance | 0.16p |
| Capacity | 2^(5 + floor(6p)) |
| Contexts | 1, 4, 16 by thirds |
| Depth | 1, 3, 7 by thirds |

Draw two independent batches of 256 per arm and point for screening. Match external randomness by point and batch, use separate arm labels as before. Trial seeds start at 1,150,000 + 100 times index + batch. Primary descriptive outcome is reference minus blind survival at 360. Give all columns, including designs with both outcomes near zero or one. Also report cumulative occupancy difference. Pick the three highest and three lowest **observed** survival differences, breaking ties by lower index within each ordering. Repeat these six on independent samples of 4,096 per arm and point, starting at 1,250,000 + 100 times index + batch. Repeat measurements at 60,120,180,360. Use a Bonferroni family of six paired intervals for endpoint survival in confirmation, both normal approximation and conservative marginal binomial components. Report selected differences as selected. Descriptive sensitivity to one-at-a-time interventions may follow with separate samples and a separate plan.

If no benefit can be found, reconsider how the set of candidate worlds excludes positive outcomes. If benefit is found, look for conditions on which it depends and report failures at equal prominence.
