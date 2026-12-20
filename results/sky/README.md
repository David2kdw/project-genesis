# C4a–b · The Sun's neighborhood as a finite graph

[Data and reading record](../../literature/notes/sky.md) · [Mathematics](../../docs/theory/sky.md) · [C4a plan](../../research/design/C-sky.md) · [C4b follow-up](../../research/design/C-rotations.md).

The inputs are measured stellar and substellar positions. Links, range, universal availability and eligibility are modeling choices. There are no civilizations in the input catalogue. The catalogue incompleteness, 25 pc boundary and the imaginary absence of outside routes all matter.

![Static connectivity of the catalogue and randomizations](../../figures/png/sky.png)

A. Connected share at each distance, joined every .05 pc for display. The shaded region is the pointwise central 95% of randomized directions at fixed individual radial distances. B. Minimum range reaching at least half the points in one component, computed at actual edge lengths. The dots show simulation means, segments the central 95% across simulated skies. CNS5 is shown as a vertical line. These intervals describe chosen null distributions, neither confidence intervals on the sky nor posterior predictions for discovery. Data from Golovin et al., corrected CNS5, [CDS VizieR J/A+A/670/A19](https://doi.org/10.26093/cds/vizier.36700019).

## Sample and geometry

The published abstract reports 5931 objects. The 13 December 2023 correction as indexed at VizieR has 5909, matching our download. We omit the Sun (no stellar parallax) and the 223 entries below 40 mas nominal parallax. Use all other 5685 entries at their supplied coordinate epochs, with distance 1000/plx in pc for plx in mas. No smoothing, quality selection or eligibility filter in the primary study. Distances include measurement error, especially radial error.

For a maximum step r, every pair within range is connected in both directions. Reach includes the starting point and an unlimited number of steps. Uniform-root reach means the expected fraction accessible from a uniformly drawn point, with equal weight on each catalogue entry.

| Statistic | CNS5 | Random directions, mean [2.5%, 97.5%] | Rigid .1 pc groups, mean [2.5%, 97.5%] |
|---|---:|---:|---:|
| Median nearest separation, pc | 1.1263 | 1.2500 [1.2288, 1.2679] | 1.1591 [1.1373, 1.1814] |
| Fraction within .1 pc of another | .17203 | .00037 [.00000, .00107] | .17203 by design |
| r50, pc | 2.13009 | 2.02064 [1.98954, 2.05273] | 2.08742 [2.05443, 2.12744] |
| r90, pc | 2.30426 | 2.22318 [2.19302, 2.25734] | 2.29166 [2.25937, 2.32687] |
| Uniform-root reach at 2 pc | .01433 | .16961 [.05927, .29866] | .03173 [.01261, .08055] |
| Uniform-root reach at 2.5 pc | .92921 | .96781 [.95650, .97727] | .94916 [.93190, .96341] |

**C4a.** None of 999 fixed-radius randomizations reached the observed r50. The one-sided Monte Carlo rank was .001. Local proximity changed in the opposite direction. Simple independent directions poorly model geometric opportunities in this sample. The r50 excess of .10945 pc (simulation SE .00052) or 5.4% relative to the control mean can translate to a much larger difference in reach near a steep part of the curve. At 2 pc the catalogue's largest component is 7.77% by count vs a mean 38.93% under randomized directions. Both exceed 99% by 3 pc. Uniform-volume draws give mean r50 2.03328 pc.

[C4a draws](draws.csv), [summary](summary.csv) and [curves](curves.csv) include all secondary contrasts. Each fixed subset has one actual row (seed there is an unused placeholder) and 999 or 255 fresh controls per model. We also paired perturbations and thinned samples with independent directional controls. scaled50 multiplies r50 by the cube root of sample number density in the relevant ball. The difference is catalogue minus control. A summary MCSE describes **simulation** uncertainty of a mean, conditional on the data and rule. Complementary rank diagnostics are exploratory.

- At relative parallax error ≤1% (5027 entries) the r50 excess was .0770 pc. Within 15 pc (1284 entries) it was .0626 pc. For 5013 entries lacking multiplicity or flagged as primary it fell to .0411 pc. In this last case median nearest distance now differed by +.0037 pc and r90 by −.0025 pc, both well within the control ranges. This filter need not leave exactly one entry per physical system. Unweighted .1 pc group centroids left an r50 gap of .0450 pc, with a different counting unit.
- At a common 2016.0 epoch the gap was .1102 pc. The calculation uses rectilinear velocities with missing radial components set to zero. Only 1563 of the 5685 had radial velocities, and four entries exactly at nominal parallax 40 mas crossed the strict outer boundary on a tiny transverse displacement. The exact membership there is fragile.
- In 255 parallax perturbations applying independent quoted Gaussian errors to the *available* table and rescreening, the r50 excess averaged .0838 pc, central 95% of paired differences [.0406, .1287]. These are sensitivity runs. They ignore covariance, measurement selection and the unavailable exterior population. We did not sample a posterior.
- Keeping half, one fifth or one twentieth of the sample at random without replacement gave 2842, 1137 and 284 entries. The corresponding mean excesses were .0537, .0307 and .0257 pc and density-scaled excesses .0189, .00795 and .00420 (511 random subsets each). All three paired central ranges include zero. With uniform sparse thinning, local dependencies need not dominate a realization. Clustered selection of eligible sites could be very different.

## C4b · Preserve the smallest groups

With .1 pc links there are 5178 groups of which 471 have multiple members. Hold each group rigid, rotating it independently about the Sun, rejecting new intergroup links. To collect 1999 successful skies we needed 4837 proposals and rejected cases contained a total of 5075 new links. Maximum preservation errors on radial distances and intragroup edges were below 2.2×10⁻¹⁴ pc. The resulting mean r50 gap .04267 pc was about 39% of the previous gap. Forty simulated skies had r50 at least as high as observed (upper rank .0205). At .03 pc the gap was .06336 pc (rank .002). These are follow-ups on the same sky. Altered eligibility, boundary effects, measurement error and other structure all remain possible explanations. The gap comparison is not an attribution of a causal percentage to physical binaries.

[All rotations](rotations.csv) · [conditional results](conditional.csv) · [coarsening bounds](bounds.csv). With **mass-weighted** group centers the analytic lower and upper bounds on r50 coincided to stored precision at both grouping scales, agreeing with the full point calculation. The r90 interval for .1 pc groups was [2.30091, 2.30426]. Counterexamples and tests in [the derivation](../../docs/theory/sky.md) show why equal-weight centroid thresholds can differ arbitrarily.

## Reproduction

Only the first line may access the network, if the local file is absent. Check current service rules. The URL, fields, digest, source acknowledgement and version discrepancy are in [the evidence record](../../literature/notes/sky.md). The importer refuses a silently changed table. No per-object data are redistributed. To supply an existing ASU TSV, pass the same file with --path to each of the first three modules and omit --fetch. The figure only needs the committed summaries.

~~~sh
python -m experiments.cns5 --fetch
OPENBLAS_NUM_THREADS=1 python -m experiments.sky --workers 4
OPENBLAS_NUM_THREADS=1 python -m experiments.rotations --workers 4
python -m figures.sky
python -m unittest tests.test_sky tests.test_grouping
~~~
