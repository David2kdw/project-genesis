# C5 · Cost, motion and identity across light travel time

[Design](../../research/design/C-disk.md) · [model and command-line examples](../../docs/space.md) · [fixed input](../../configs/disk.json)

The synthetic disk has radius 50,000 ly, radial scale 8,150 ly, two-sided exponential height scale 520 ly and one million independently sampled candidate positions. The baseline speed of each position is .0001 c along an independent fixed direction. There is no measured input population, stellar mass, habitable fraction, age or lifetime in this exercise.

Spontaneous proposals have a per-position rate of \(10^{-8}\) per year. Activity lasts 16 kyr. Emission covers ages 1–13 kyr, with relics for 4 kyr after activity ends. Relays are launched at a rate .15 per kyr during ages 2–12 kyr. A target is chosen uniformly from the earliest eight eligible intercepts within 300 ly, or fewer if necessary. No selection based on occupancy. A site can reset 2 kyr after it ceases activity. Relays travel at .02 c in the baseline. The main observer is at (26,000,0,0) and has unlimited range and perfect reception.

## Computation at scale

These are separate cost checks, one process per N, with the disk scale lengths multiplied by \((N/10^6)^{1/3}\) to keep characteristic number density fixed. Model time is always 200 kyr. The observation horizon in units of disk light-crossing time varies, so this table has no physical scaling interpretation.

| Candidates | Activation episodes | Flights including pending | Wall time (s) | Peak process RSS (MiB) |
|---:|---:|---:|---:|---:|
| 10,000 | 417 | 580 | .10 | 77.8 |
| 100,000 | 3,493 | 4,851 | 1.05 | 90.5 |
| 1,000,000 | 30,842 | 41,514 | 8.21 | 221.0 |
| 10,000,000 | 334,758 | 456,102 | 97.62 | 1,554.2 |

[Deterministic outputs](benchmark.csv) and [timing record](profile.json). Each row includes disk generation, event simulation with spatial indexing, full chronological and kinematic audit, totals and one snapshot, excluding interpreter startup, imports and saving the full event ledger. RSS includes imports. At ten million candidates, 6.88 s went to positions, 82.69 s to simulation, 7.38 s to audit and .67 s to summaries. The maximum recorded absolute flight-distance residual was \(1.71\times10^{-11}\) ly. These are single measurements on the recorded Linux environment, subject to load and variation. They do not estimate capacity for a densely occupied galaxy.

The archived inputs for the million-position benchmark also reproduced a local full NPZ record of 48,020,992 bytes in the tested environment. Route recomputation checked 41,691 relay attempts, including 177 with no targets. Regeneration from the seed matched the complete episode and attempt records. The large record is generated on request and excluded from Git.

![Active and visible candidate positions in the synthetic benchmark](../../figures/png/maps.png)

*Single benchmark, seed 15000103. The observer receives evidence from 4,557 positions. Of these, 1,012 are currently active and 126 have the same episode. Plotted positions are the current x–y projections of matched site IDs, including sites visible only by delayed evidence. The right panel enlarges the central 4 kly square. The key refers to the whole synthetic disk. Zero, one or multiple projected points may overlap.*

## What a snapshot represents

The independent ensemble uses 24 paired seeds with five settings, 120 histories at the original one-million-position scale. The simulator audited 2,907,479 episodes and 3,904,225 flights. Counts from forward and backward light propagation agreed for 720 views. There are also 120 instantaneous comparison views. The pilot and benchmark seeds are excluded. No endpoint fraction was undefined.

Means at T=200 kyr. Each percentage uses one history as the unit of replication. A visible site is assigned to a received signal if possible, otherwise its latest visible relic. “Same” means the original episode remains active. “Family active” asks whether at least one episode with the same founding event is active **anywhere**, counting each visible site once.

| Setting | Active sites | Visible sites | Empty now | Same | Family active | Jaccard index |
|---|---:|---:|---:|---:|---:|---:|
| Moving, .02 c | 6,496 | 4,829 | 77.31% | 2.42% | 95.87% | .1071 |
| Static, .02 c | 6,519 | 4,841 | 77.14% | 2.38% | 95.85% | .1080 |
| Moving, .005 c | 1,808 | 1,382 | 89.65% | 2.19% | 78.48% | .0469 |
| Moving, .08 c | 7,581 | 5,987 | 80.60% | 2.55% | 93.71% | .0936 |
| No relays | 160 | 162 | 97.28% | 2.67% | 2.67% | .0138 |

Of the mean 4,829 visible sites in the baseline, 3,733 are empty, 117 have the same episode still active, 965 have a new episode of the same family and 15 have a new family (rounding is separate). These categories explain the discrepancy between site identity and episode identity. The 2.42% same-episode fraction has Monte Carlo SE .084 percentage points across disks. The 95.87% family figure is weighted by visible sites. Counting each represented root once instead gives 84.52%. Conditioning on surviving evidence can substantially inflate estimates of survival. [A new paired experiment](../continuity/README.md) changes the denominator again and checks continuation after gaps.

Receiving evidence with delay switched off leaves 22.81% of visible positions empty because of post-activity traces. Observation at the disk center with normal delay gives 58.39% empty and 33.57% same episode. Neither describes a change in underlying activity. In the no-relay model the numbers of visible and active sites nearly agree while their overlap is tiny. Agreement of first moments would be a poor check on the map.

![How light delays and the sampling unit change identity](../../figures/png/identity.png)

*A shows history means over the 24 C5 seeds. Instantaneous, center and offset use the same moving .02 c histories with different observation rules. Other arms use the offset observer. B is an exploratory age split in [C5b](../continuity/README.md), 16 separate seeds, .02 c with reuse. Points at midpoints of 20 kyr bins show mean fractions of families with current activity, among all accepted founders, among families with any evidence, and weighted by the number of visible sites per family. Shading spans ±2 Monte Carlo standard errors of the mean, truncated to [0,1].*

## Contrasts and limitations

All 24 planned paired contrasts are in [contrasts.csv](contrasts.csv). Intervals are approximate 95% familywise Student intervals adjusted by Bonferroni, conditional on the model. For fast minus baseline the mean active difference is +1,085 [+891,+1,279] sites. The visible-site weighted active family fraction changes by −2.15 [−2.60,−1.70] percentage points. The slow contrast gives −4,689 [−4,898,−4,480] sites and −17.39 [−18.43,−16.35] percentage points. Intermediate speeds can have the largest observed fraction in this particular grid. No optimum is estimated.

The mean static minus moving contrast in active count is +23 [−129,+175]. This does not establish equivalence. Under the default paired simulation the average Jaccard index of the two **active sets** is only .089, and .111 for visible sets. Comparing individuals across histories needs a coupling assumption. [The pairing experiment](../pairing/README.md) varies it.

[ensemble.csv](ensemble.csv) gives counts, overlap with the moving baseline and audit results per run. [views.csv](views.csv) records each view. The offset observer has five epochs. Center and instant controls are at 200 kyr. [summary.csv](summary.csv) reports history means, Monte Carlo standard errors and empirical distribution quantiles. Quantiles describe run variability, not confidence limits on a mean. The measured frequencies depend strongly on the chosen clock, density, launch, detectability and replacement model. The family labels record causal ancestry. Label persistence does not require shared goals, transmitted knowledge or material continuity.

## Reproduction

    OPENBLAS_NUM_THREADS=1 python -m experiments.disk_bench
    OPENBLAS_NUM_THREADS=1 python -m experiments.disk --workers 4
    python -m experiments.disk --summarize
    python -m figures.maps
    python -m figures.disk  # includes C5b and C5c
    python -m unittest tests.test_geometry tests.test_space tests.test_arrival tests.test_archive

The benchmark writes fresh measurements to .build/disk-profile.json, leaving the measurement record above intact. The ensemble caches all five treatments of each complete seed in .build under a key derived from sources, configuration and versions. To check the million-position archive use the commands in [space.md](../../docs/space.md) with seed 15000103.
