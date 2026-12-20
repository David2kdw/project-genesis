# G · Independent implementations and a targeted replication

[Study design](../../research/design/G-audit.md) · [Site implementation](../../genesis/assembly_trace.py) · [Grouped sampler](../../experiments/assembly_world.hpp) · [Entry point](../../experiments/assembly.cpp) · [Binary control](../../experiments/assembly_vector.py)

From the repository root, run the following with the environment used for the compiled experiments.

    python -m experiments.assembly_check
    python -m experiments.assembly_repeat
    python -m experiments.assembly_vector

Each row of [check](check.csv) compares the means of one quantity for the same rule and time, using independent histories. The site path stores the actual input walk, mark (a cyclic relabelling), provisional reset, bath, surviving copies and sites. The native count version integrates out unused marks and baths, allocates tickets without replacement and samples only the destinations needed by readers. For a colliding pool it first draws the number of occupied sites. Conditional on that number the winning ticket subset and its assignment are uniform by exchangeability of the pool and unreserved locations. Each column of observed and cumulative counts has the meaning given in [the check code](../../experiments/assembly_check.py). A missing z indicates identical zero-variance measurements. An absolute z of 1.96 is a descriptive flag across many dependent comparisons.

**Initial anomaly.** Of 252 nonconstant comparisons on 2,048 histories per implementation per rule, 17 crossed this flag, including 15 with just one rule (48 positions, uniform settings, no writer penalty). Through round 4 the cumulative compatible contacts there were .05078 vs .02686, 3.57 combined standard errors apart. All discrepant counts are retained. I chose to replicate the entire rule and independently reimplement four measurements. The third version packs a shuffled, padded list of viable spare tickets, randomly permutes old positions, fills those without reservations, transports the marks with their positions and samples the informative input event without drawing absolute signs. It does not use either of the other routing functions.

| Measurement | Round | Site (16,384) | Grouped (131,072) | Binary control (131,072) | Largest pairwise gap in combined SE |
|---|---:|---:|---:|---:|---:|
| All public reads | 4 | .06348 | .06436 | .06448 | .46 |
| Compatible public reads | 4 | .03333 | .03170 | .03228 | 1.04 |
| Complete controllers | 16 | 4.20526 | 4.16777 | 4.18279 | 1.45 |
| Surviving origins | 16 | 2.66052 | 2.64780 | 2.65275 | .94 |

[Replication](repeat.csv) and [third sampler](vector.csv) use new random streams. The large selected differences decreased. There were still ten flags among the repeat's 75 site/grouped rows (including constants). These were concentrated around higher writer counts in the site draws, with a maximum 2.66 SE at round 4. At round 1 three flagged metrics are the same count by construction. Do not use the flag count as a binomial test.

**Analytic check.** Starting bare, every occupied site produces either one viable child with probability .95 or none. With matching, all such children are placed. The five counts (empty, bare, writer, reader, complete) are multinomial at round 1 with expectations per history (2.4, 39.06585, 2.58507, 3.70398, .24510). These use [.43,.60] divided by √48 for independent acquisition. The Pearson statistic against this known law over all 48 times the sample size placements is 2.24 and 5.75 for the two initial draws, 9.30 and 3.38 for the repeated site and grouped draws respectively (four degrees of freedom, no fitting). The third version gives .24274 ± .00136 SE complete. This is compatible with a sampling fluctuation. The strongest remaining first-round departure is in the site draw. The main study uses the grouped engine. No saturation, rounding or identified implementation error explains the original anomaly. Finite audits cannot certify identical transition laws for every state or rule. Also see the independent single-step tests for masked first exposure, exact placement margins, signs, validation and inherited counterfactual work in [the tests](../../tests/test_assembly_counts.py).

## Timing forecasts

The [inversion calculation and error analysis](../../docs/theory/passage.md) were checked by simulations of the **unlimited branching law** with no placement, conditional on the same acquisition intensities. This comparison does not use any outcomes from the subsequent finite-capacity experiment. Run

    OPENBLAS_NUM_THREADS=1 python -m unittest tests.test_passage tests.test_origins
    OPENBLAS_NUM_THREADS=1 python -m experiments.passage_check --workers 2

[Summary](passage_check.csv) · [All rounds](passage_series.csv) · [Fixed cases and seed](../../experiments/passage_check.py)

The tests include exponential, gamma plus atom, uniform and deterministic amplitude laws, an alias shifted by one period, timing shifts, a real Laplace integral and numerical refinement. For each stochastic check I used 65,536 sampled branching projections with a final discount of at most 2⁻³⁴. Across all included rounds the largest direct empirical discrepancies outside the computed ranges were .00169 (default), .00208 (mixed acquisition), .00348 (four symbols). Corresponding maximum gaps after accounting for a .002 displacement in the projection were .00109, .00196, .00319, under the combined 99% sampling and projection allowances .00708, .00756, .00728. The start, alias and series bounds exclude floating-point rounding. No variance or timing coefficient was calibrated to the results.
