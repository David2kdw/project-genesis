# G1–G2 · A common setting can have several origins

[Design](../../research/design/G-panel.md) · [Acquisition law](../../docs/theory/assembly.md) · [Use at another origin](../../docs/theory/public-use.md) · [Age distribution](../../docs/theory/passage.md) · [Relative shares](../../docs/theory/origins.md) · [Stopped](../../docs/theory/contact-moments.md) and [fixed-date](../../docs/theory/calendar-moments.md) moments · [Validation](audit.md) · [Follow-up](../recovery/README.md)

There are K initially bare controllers supplied with an input process and one opportunity per renewal. With neither reading nor writing the stock declines. Each copied controller can gain missing components with prescribed probabilities. Writers pay a reliability penalty. A complete pair can copy itself, lose a component, and read the mark left on a site in the last round. An origin begins when one child first has both circuits. Its identity lasts only through an uninterrupted line with both. Two such origins can have a more distant common ancestor. This test concerns the fate of **predefined capacities that can be acquired**, with no evolutionary search over the design of a reader.

Each mark lasts one round. Public use requires a current complete controller reading a valid mark put there by a **different complete origin** in the last round. A compatible reading offset matches that last writer's offset. At such an encounter compare the realized thermal work with a single shadow read from a uniform blank, sharing the bath event and ending state. Work differences are in units of one activation. The alternative result never replaces the actual outcome. A positive mean contrast by this definition does not imply that allowing public use increases long-run persistence.

![Time to passage, unanimity and work gain](../../figures/png/assembly.png)

At K = 2²⁶ the first panel shows all-launch fractions reaching H = 8,192 complete pairs by each round. Many and base use two different acquisition rates. Dashes are matched-service predictions, including for the deliberately adverse comparison using collisions. The other panels refer to the first census with at least 4H complete pairs. The probability of a hit uses all launches. The probabilities of a single setting or origin are conditional on a hit. Reader settings vary across three cases, leaving writer settings uniform. Smooth lines are predictions. Bars are ±1.96 sampling SE, sometimes within the marker. The purple replication points in C are new histories chosen after noticing a discrepancy.

## Observations

The [panel](../../configs/assembly.json) has 262,144 launches in 56 cells. [Numerical forecasts](predictions.csv) and [32 distinct passage curves](calendar.csv) were recorded in Git 4ef18ab before the grouped finite runs. No external registration or blinding is claimed. Four histories were still active with outstanding targets at the cap. [Extending just those histories](extension.csv) with the same random streams matched every observation at the initial cap, then gave extinction after 18 to 275 additional rounds without a new hit. The original files retain the censoring indicators. The six outstanding **threshold events** came from these four paths.

### When one setting is preferred before any public use

At the largest capacity and the 4H target, under the many acquisition parameters,

| Probability of reader setting 0 | Histories | Hit | One origin given hit | One common setting given hit | Any public use and hit | Mean gain per public read |
|---|---:|---:|---:|---:|---:|---:|
| .5 | 8,192 | .98059 | .08054 | .24511 | .88391 | −.01090 |
| .9 | 8,192 | .98193 | .07832 | .68200 | .88647 | +.23527 |
| 1 | 4,096 | .98267 | .08075 | 1.00000 | .88477 | +.36151 |

The primary .9 minus .5 differences (±1 SE) are .00134 ± .00212 for reaching the threshold, .43689 ± .00707 for unanimity among hits and −.0400 ± .0738 for total contacts averaged over all launches with misses set to zero. Predictions for these differences are 0, .43143 and 0. The cumulative gains divided by contacts differed by .24617 ± .00491 vs predicted .23040. Normalizing within each history for the actual hitting size yields .11990 ± .00251 vs .11198, with a similar discrepancy. See the independent [replication](#replication-and-rare-histories). Sign preference can imitate agreement and helpful public exchange without any learning. Uniform acquisition can also produce helpful individual readings. The sign of a particular history cannot reconstruct the circuit law.

With lower acquisition coefficients (base), erasing only the first mark seen by a newly complete child of a reserving writer lowered the hit fraction from .40967 to .35352. The difference is −.05615 ± .01072 SE vs prediction −.05554. This is an intervention on uptake. The subsequent operation of a complete family was unchanged. With higher coefficients and uniform readers, the unconditional shares supplied by simultaneous, reader-first and writer-first acquisition at this same target were .05561, .26703 and .65795. Copies of an early successful family do not become fresh origins in these totals.

### Different risks of an asymptotic approximation

In the 11 growing matched-service settings at each size, the following are equal-cell mean absolute deviations from the predicted values at 4H. The statistics in the last four rows assign zero to failed launches. \(S=c_*J^2/K\) uses the actual hitting count J. C counts public reads through the hit, W sums the activation differences and N counts the nonzero ones.

| Metric | K = 2¹² | K = 2¹⁸ | K = 2²² | K = 2²⁶ |
|---|---:|---:|---:|---:|
| Hit probability | .03456 | .00432 | .00455 | .00272 |
| One origin given hit | .04534 | .00670 | .00267 | .00317 |
| One common setting given hit | .05533 | .00817 | .00449 | .00469 |
| Distinct origins for two draws | .05408 | .00676 | .00219 | .00175 |
| C/S | .03907 | .00553 | .00239 | .00224 |
| W/S | .00534 | .00235 | .00121 | .00177 |
| (W²−N)/S², uniform cases | .00162 | .00026 | .00041 | .00038 |

The original H-round forecasts use the infinite-system law. Maximum distances of empirical curves outside the predicted bands averaged .07534, .01747, .01282, .01120 in order of size. Compared with the 95% simultaneous-in-round DKW allowance per cell, 10, 1, 1 and 1 cells respectively were flagged. With a union correction over the 48 timing comparisons these counts became 8, 1, 0, 0. Worst at the smallest size was .32310 for loss. The independent-offer control, which breaks the assumption of guaranteed placement while ticket counts fit, gave .16782, .15030, .14373 and .14991. Its discrepancy is large even near 67 million sites. This calls for a new early-arrival calculation. A change in routing changes more than the frequency of late public reads.

The lower-priority control has subcritical dilute growth. At the smallest size 42.0% of launches reached the 23-pair early target and 7.59% reached the root-sized target, but only 4 of 4,096 reached the largest. No launch reached any target at K = 2²⁶. In the costly four-symbol control, 1.42% reached the smallest early target, none reached 4H. A short burst can trigger a small-count definition without any sustained growth mechanism.

## Replication and rare histories

[Prior plan](../../research/design/G-repeat.md) · [Independent summaries](replication.csv) · [Contrasts](replication_contrasts.csv) · [Blocks](replication_blocks.csv) · [Extreme indices](replication_extremes.csv)

The additional 442,368 histories cover nine selected cells. In two independent groups of 65,536 at K = 2²⁶ the estimated gains per read became +.00311 ± .00126 (uniform) and +.23004 ± .00121 (biased). Their difference .22693 ± .00175 is 1.99 SE **below** the prediction. The initial discrepancy of 3.21 SE above prediction did not repeat in that direction. The normalized work contrast became .11027 ± .00089 vs .11198. There is strong separation from zero. Exact agreement to sampling precision is a different claim. For each rule, centered work and its variance compensation were also tested at the fixed date and after stopping without selecting successes. All 36 discrepancies were within 1.77 sampling SE of zero. These are finite-law tests of work marking only.

At fixed dates the right tail can dominate \(W^2-N\). In first_blank at K = 2²⁶ the first 4,096 histories gave .861 ± .215 vs prediction 2.326. Another 65,536 gave 2.616 ± .378, of which the highest 656 observations supplied 97.8% of the total. The observed kurtosis using the fourth central moment and sample SD exceeded 19,000. The small first SE was misleading. For the loss condition, however, the replication yielded 167.74 ± 3.86 vs 190.43. The calculated share term was 3.89 SE low and the difference due to sign assignments was 3.72 SE low, while the residual measuring the conditional contact calculation was +.19 SE. The discrepancy also persisted at K = 2²². In marginal at K = 2²⁶ the repeated-contact mean was within one SE, yet the paired contact residual was −2.94 SE. Retain both checks. The [loss study](../recovery/README.md) was motivated by this diagnostic.

## Reproduction and fields

    export OPENBLAS_NUM_THREADS=1
    python -m unittest tests.test_assembly tests.test_assembly_counts tests.test_origins tests.test_passage
    python -m experiments.assembly_forecast --workers 4
    python -m experiments.assembly_sample --workers 4
    python -m experiments.assembly_score
    python -m experiments.assembly_extension
    python -m experiments.assembly_tails --workers 4
    python -m figures.assembly

Use the separate commands in [audit.md](audit.md) for software and transform comparisons. The score command alone reads existing measurements. [Design and assumptions](../../research/design/G-panel.md) give the dates and caps. [Trial code](../../experiments/assembly_sample.py) verifies thresholds, selected margins and restoration from compressed storage. Each [archive](histories/) has fields by row by history, with row labels in rows. Integer and floating columns are named separately. The latter are powers of counts and margins which need a wide range. Load with allow_pickle=False. Hits that never occurred have time −1. Through the cap a path that has not reached the target contributes zero to its all-launch **hit-weighted** statistics, irrespective of earlier activity.

* [Events](events.csv) include the possible additional mass of late hits. [Scores](scores.csv), [contrasts](comparisons.csv), [equal-cell summaries](summary.csv), [time scores](timing.csv) and [round observations](empirical.csv) use the original cap. Deviations are measured minus predicted. A flag for a zero SE indicates a nonzero difference with a constant observation in that finite sample. It is not a valid Wald test. Effect sizes and denominators are essential. Errors outside bands and flags are descriptive. Shared histories correlate many measurements.
* For ratios of sums the SE uses the empirical per-history influence \((Y_i-\hat r C_i)/\overline C\). Repeated uses within a history are never treated as independent launches. Replication blocks record first and second totals. For ratios the block variables are the reported ratio plus this influence, so aggregation returns the original mean and SE. The extreme indices and offsets are zero based.
* The late fixed-date predictions use the original bare clock, even where finite loss slows growth. Calibrations for no public read and no compatible read use observed margins. Their target is zero for the signed residual. The theoretical probability forecasts for hit, composition, phase and normalized quantities require no such margins.
