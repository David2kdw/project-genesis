# D1a–d · Task improvement and continuity of a route

[Design](../../research/design/D-flights.md) · [exploratory pooling](../../research/design/D-pooling.md) · [primary studies and reading record](../../literature/notes/collective.md) · [mathematical counterexample](../retention/README.md)

A bounded navigation task lets us compare two claims about collective learning, improved performance and persistent history. Here a chain is a sequence of releases with a common destination, with one bird retained at each replacement. We checked what persists after both members have changed. The GPS histories are observations from Earth. They do not calibrate the rate of intelligence, invention or transmission elsewhere.

## Observation and scope

Sasaki & Biro ([2017](https://doi.org/10.1038/ncomms15049), SB17) planned ten chains, ten solo controls and ten fixed pairs. A chain starts with one bird. After a block of twelve flights another bird joins. At the next replacement the earlier newcomer continues with a new partner. Five blocks. We used the raw records released subsequently by Valentini et al. ([2021](https://doi.org/10.7554/eLife.68653), V21). The GPS experiment has already been analyzed in several papers. Our independent preprocessing and new questions constitute a secondary analysis.

**Attribution and changes.** Data and code from *Naïve individuals promote collective exploration in homing pigeons*, G. Valentini, T. Pavlic, S. I. Walker, S. C. Pratt, D. Biro & T. Sasaki, [Figshare v1](https://doi.org/10.6084/m9.figshare.14043362.v1). Inventory comparison with the deposit for *A tale of two birds*, S. Banerjee, A. B. Kao & F. Francisco, [Figshare v1](https://doi.org/10.6084/m9.figshare.28950032.v1). The two DataCite records specify [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Derived CSV files and the associated flight figure are provided under the same license with this attribution. Changes include reprojecting, trimming and aggregating routes, assigning continuing chain IDs, comparing selection flags and computing contrasts. No third-party R code was run or included, no individual positions are distributed.

**Units.** The released mappings list 10 chains, 6 fixed pairs and 9 solos. Only 8 fifth-block pairs are listed for chains. Link via the experienced bird, checking actual carryover, since new pair numbers compress after two chains are lost. Keep the A32_09 and A32_11 labels separate, normalize case and a 9/09 filename difference. The mappings contain 48, 12 and 9 distinct subject labels by condition. All 2,175 raw CSV tracks mapped uniquely. There were 994 chain, 705 fixed and 476 solo files, with incomplete coverage even within listed units. One listed solo has only the first block recorded. No assumption equates a missing file to a particular cause.

## Trajectory score

WGS84 ellipsoid at zero height, projected onto the local east/north plane at the geographic midpoint, using the V21 beeline constants. The endpoint distance is \(D=8525.635\) m. In SB17 the stated distance is 8.6 km. Take the last in-zone sample at release (radius 250 m) before first entry at home (200 m). Retain both boundary points, skip missing ends, apply [clock, gap, speed, range and overlap checks](../../research/design/D-flights.md). An initial import failed on carriage returns and truncated terminal lines. The first full audit also rejected 1,086 releases for a timing discrepancy under an excessively strict near-zero tolerance. [Original audit](exact_clock_audit.csv) at Git 442dce9. The sampling interval is nominally .2 s. The revised tolerance of .002 s preserves millisecond jitter by rounding onto this clock. Out-of-order unique times and larger discrepancies are still rejected.

Compute separation over the common travel interval at 5 Hz with linear interpolation, requiring at least 60 s overlap. The primary selection uses mean separation ≤250 m. Alternatives include every usable pair, or require maximum separation ≤250 or ≤150 m. These masks differ from SB17's exclusion of repeatedly splitting pairs. For distances traveled, synchronize at 1 Hz starting at the earliest retained boundary and include all boundary knots. Extend each path to the common endpoints by straight segments lasting one tick at each end, holding position outside. This is a geometric convention, unsuitable for speed estimates. It preserves routes while the other bird is stationary. Sampling, projection, smoothing, treatment of incomplete returns and subtraction of zone radii can all change measured efficiency. [Audit](audit.csv) and [per-release measurements](measures.csv) cover all 1,800 planned releases and five preprocessing specifications. Status reports the first failed check in the program's order. No imputation.

For the arithmetic mean \(A\) of individual efficiencies and the efficiency \(E\) of the midpoint trajectory, put \(L=(L_1+L_2)/2,\ \Delta=(L_2-L_1)/(2L),\ \gamma=1-L_{\rm mid}/L\). By the triangle inequality on the common grid \(\gamma\ge0\). Direct algebra gives
\[
  A=\frac{D/L}{1-\Delta^2},\qquad E=\frac{D/L}{1-\gamma}.
\]
The center does at least as well as the harmonic mean \(D/L\). It beats the arithmetic mean exactly when cancellation exceeds squared relative length imbalance. Among all 329 retained main-specification paired releases of the experimental chains, **all 329** favored the center, by .00280 on average. Among 409 usable before applying the separation filter, 399 did. Differences ranged from −.309 to +.117. The shape of the statistic matters most when members diverge. [Aggregation results](aggregation.csv), with one vote per release here only.

## What improved?

Main rule, final release in each block, available unit means for the arithmetic score. Parentheses count eligible units. The last two columns compare the same units observed at both endpoints only.

| Group | Block 1 | 2 | 3 | 4 | 5 | Mean paired change | Improved |
|---|---:|---:|---:|---:|---:|---:|---:|
| Chain | .859 (10) | .908 (10) | .882 (10) | .927 (8) | .926 (7) | +.0674 | 7/7 |
| Fixed | .871 (5) | .887 (5) | .853 (5) | .909 (6) | .891 (5) | +.0151 | 1/4 |
| Solo | .855 (9) | .859 (8) | .852 (8) | .866 (7) | .874 (6) | +.0429 | 4/6 |

Two findings survive many analytic choices. Available first-to-last chain performance increased. Improvement was uneven, with the available mean falling from the second block to the third across the five main-rule processing variants. Across five preprocessing choices, four separation rules and two endpoint windows, paired average chain changes in individual efficiency ranged from +.0422 to +.0875. Between six and eight units improved. These 40 estimates share most records. None identifies why trajectories changed or proves a causal advantage of replacement over controls with sparse endpoints. [All levels](levels.csv), [contrasts](changes.csv).

For each group and window the available average weights each represented unit equally after averaging its available releases. Complete means restrict to the full window. With \(N\) planned releases and observed score sum \(S\) over \(m\) of them, range-only bounds on a full-release average are \([S/N,(S+N-m)/N]\). Endpoint change bounds subtract opposing extremes. These are sharp if every missing score can independently take any value in [0,1]. Some missing outcomes may be undefined in reality. For chains in the main rule, the first-to-fifth difference over all ten ranges from −.2109 to +.0891. To keep the change positive the three missing final scores would have to average above .7031. In the zero-credit convention it is −.2109. All usable tracks give eight improving chains, with a full-design range [−.1227,+.0773]. Prioritizing completion, tracking quality or efficiency conditional on successful pair flight asks different questions.

## Is the same chain recognizable?

Primary comparison. Represent each final path by its center at 101 equally spaced arclength fractions. Take the mean squared positional difference between paths at those fractions. For each block pair on the intersection of eligible chains compare the mean within-chain distance with the mean across all distinct chains. A ratio below 1 favors shared identity. The exact conditional p-value counts the fraction of all permutations of later labels giving a diagonal sum no larger than observed, including ties. For each permutation the set of all entries stays fixed, so smaller within-chain mean is equivalent to smaller within/across ratio. Split the assignment by columns covered in the first half of rows, then combine partial sums by sorted search. The test suite checks against brute force. A relative band of \(10^{-12}\) around the target (absolute at small scales) counts as tied. “Adjusted” multiplies by ten for these ten primary comparisons, capped at one.

| Blocks | Chains | Same personnel per chain | Within / across | p | Adjusted |
|---|---:|---:|---:|---:|---:|
| 1–2 | 10 | 1 | .487 | .0166 | .166 |
| 1–3 | 10 | 0 | .850 | .239 | 1 |
| 1–4 | 8 | 0 | 1.037 | .573 | 1 |
| 1–5 | 7 | 0 | .913 | .340 | 1 |
| 2–3 | 10 | 1 | .541 | .0193 | .193 |
| 2–4 | 8 | 0 | .891 | .347 | 1 |
| 2–5 | 7 | 0 | .981 | .458 | 1 |
| 3–4 | 8 | 1 | .630 | .122 | 1 |
| 3–5 | 7 | 0 | 1.019 | .507 | 1 |
| 4–5 | 6 | 1 | .994 | .519 | 1 |

Closest to uncovering a match are two early comparisons, each with shared personnel. Neither clears a .05 familywise threshold. Control using only absolute track-length differences has no adjusted signal. Symmetric nearest sampled points give .00617 unadjusted for 2–3, .0617 with the same tenfold adjustment, and no clear later match. [Matrices](distances.csv) and [all tests](identity.csv). Sensitivity analyses do not enlarge the primary family and serve as diagnostics. Failure to detect could reflect few histories, later homogenization or noisy observations. The null requires exchangeable assignments conditional on the available routes. Repeated use of the same site, date effects and selective returns could break this. Exchangeability under a statistical null would still leave multiple mechanisms of dependence.

## An unresolved discrepancy and a diagnostic

SB17 report within-chain similarity up to a gap of three, including \(p<.001\) there. Our primary test uses a different unit, geometry and grouping. In an **exploratory** closer match to their question, pool all pairs of blocks at a given gap. For each eligible pair of individuals, find the mean distance from each retained raw sample on the earlier route to the closest sample on the later one and average with the reverse direction. No straight endpoint extensions, no arclength standardization. At gap 1 compare the older departing bird with the incoming one, with a first-solo to second-newcomer exception. At gaps ≥2 use all eligible individual pairs. Vary roles, direction and split mask separately.

| Gap | Within n | Across n | Within mean m | Across mean m | Probability within is closer |
|---|---:|---:|---:|---:|---:|
| 1 | 34 | 302 | 283 | 381 | .619 |
| 2 | 80 | 720 | 365 | 347 | .446 |
| 3 | 44 | 396 | 430 | 381 | .409 |
| 4 | 14 | 126 | 297 | 342 | .525 |

The last column compares two draws, independently uniform from the recorded lists with half credit for a tie. It is descriptive. For gap 3 the difference goes **against** the published direction. This secondary archive and protocol did not reproduce that result. Neither a change of statistical test nor correction for repeated comparisons alone could explain the sign. Original unaggregated comparisons, exact track cuts, intended pairings across chains and exclusions may differ. There is no adjudication here of the correctness of SB17.

As a diagnostic only, the naïve independent-distance two-sided Mann–Whitney approximation gives .0481 at gap 3. Copying every row four times makes it .0000758 without changing any evidence. Compare a different null that permutes the ten bundles of late histories jointly, retaining their missingness, matching against the two complete early blocks. With all rank scores for an early and late bundle summed into \(M_{ij}\), the conditional variance of a uniformly permuted diagonal sum is \(\sum_{ij}\widetilde M_{ij}^2/(n-1)\), where double centering subtracts row and column means and adds the grand mean. This follows by expanding the second moment with diagonal assignment probability \(1/n\) and probability \(1/[n(n-1)]\) for different rows and columns. The rank-sum SD here is 1,046 versus 800 under independent-subset sampling. With other role selections it can also decrease. The one-sided rank result favoring closer routes is .9368, two-sided by doubling the smaller inclusive tail .1266. Both remain unchanged after duplication. Applying the one-sided test to distances instead gives .8657. At gaps 1 and 2 the two sides can share individuals and blocks, so this pooled test is omitted.

[Per-comparison summaries](pooled_distances.csv) · [diagnostics](pooled.csv). A difference of inference does not validate the bundle null. The comparison illustrates why it matters to define which observations could have been relabeled together.

## Checks of record identity and retention

The second public inventory has identical normalized tokens in all three ID mappings. All 2,175 names match by case-normalized filename, size and ZIP CRC. The three extra CSV entries bear copy suffixes and match the corresponding sizes and CRCs. These checks detect common differences. They do not establish provenance or replace independent observations. [Inventory](archives.csv).

Read the four numeric arrays in V21's archived mask, which selects 343 of 428 pair releases. Among releases where both that file and our method have a decision, 407 of 408 agree using mean separation. Our code adds one candidate with the 9/09 filename difference, and loses 20 decisions to quality checks. The sole decision disagreement occurs in block 5, chain 4, trial 7. Using early/late cuts in degrees and common recorded times, the two paths average 246.89 in V21's angular scaling, 252.85 m when only the coordinate conversion is changed, 275.67 m using the primary pipeline. Mean and maximum rules are distinct. For the final releases the source mask and our mean mask agree in every block. A maximum of 250 m removes one additional chain from each of blocks 2 and 3. [Flags](flags.csv) use source first, own decision second. [Threshold case](boundary.csv).

## Reproduction

Python 3.12, NumPy and SciPy as in the project environment. Optional public data, about 191 MB via byte ranges in total, written as sparse files. With full original ZIPs, instead supply their paths to the corresponding commands. Run from the project root.

    python -m experiments.pigeons --fetch
    OPENBLAS_NUM_THREADS=1 python -m experiments.flights --workers 4
    OPENBLAS_NUM_THREADS=1 python -m experiments.pooling --workers 4
    python -m experiments.flight_archive --fetch-other
    python -m unittest tests.test_flights

Online access occurs only with explicit fetch flags and missing files. Each range is size-checked, with SHA-256 verified over the required sections before use. A failed download can leave a .part file. Preserve or move it before trying again. A sparse file is for this project's reader, not a full ZIP. The first archive is sufficient for the flight analysis. The second is used only in the directory comparison. Both remain outside Git. Processed CSV summaries can be recomputed without either.

    python -m experiments.flight_summary
    python -m experiments.pooling --summarize

[Next question](../retention/README.md). Can superficially similar improvements be generated by rules with opposite long-run consequences for memory?


![Available endpoint efficiency in three groups and within-chain over between-chain distance for every block pair](../../figures/png/flights.png)

*Figure D1. Left, unpaired available means (thick) and eligible chain paths across blocks (thin), with counts for the replacement arm. Right, primary path comparison, labeled by block pair and displaced horizontally within each gap. The reference is equal mean distance, with permutation uncertainty reported above. The relative distance and the efficiency score measure different properties. Regenerate with* `python -m figures.memory`.
