# C5d · Large map differences can reflect the way draws are paired

[Design](../../research/design/C-pairing.md) · [model](../../docs/space.md) · [motivation](../disk/README.md)

Sixteen fresh seeds. Five synthetic million-site histories per seed, compared at year 200,000. Every arm used the same list of spontaneous proposals within a seed, and passed the chronological audit and forward vs backward observation check. The baseline pairing compares a static map with a map where each potential site drifts at \(10^{-4}c\). Both order up to eight eligible sites by earliest intercept, then pick a uniform index. We change only the pairing of the draws, keeping the same target eligibility rule.

| Comparison | Active Jaccard | Visible Jaccard | Active difference from first row | Visible difference |
|---|---:|---:|---:|---:|
| Static and moving, both by rank | .0888 | .1070 | — | — |
| Static and moving, both by site ID | .1570 | .1954 | +.0682 [.0639,.0725] | +.0884 [.0833,.0934] |
| Static and static, rank and reversed rank | .0597 | .0661 | −.0291 [−.0322,−.0261] | −.0409 [−.0446,−.0373] |

Jaccard is intersection size divided by union size, using **site IDs**. Values are means over seeds. The four intervals use paired differences and a Student approximation with a Bonferroni adjustment for 95% simultaneous coverage. These quantify Monte Carlo error under the specified pairing. A comparison with *unchanged* physics has even less overlap than either comparison with movement. At the other extreme, identical static histories paired with identical rules yield overlap one.

## Why equal laws can give different overlaps

Conditional on any state, the order of a finite set has no effect on a uniformly chosen element. Each candidate retains its associated travel time. Induction over events gives the same single-history law under any deterministic permutation, assuming ideal independent draws. A joint law across histories needs a separate specification. For example, in a list of eight targets reversed in the second arm, the same index can never give the same target. Under equal ordering it always does. The average active counts in the three static samples are 6,690 (rank), 6,596 (ID) and 6,729 (reversed). These finite differences illustrate simulation noise. Equivalence follows from the sampling rule.

For every attempted departure in the baseline static history we recomputed the set in the moving geometry from the same point ID at the same time, even if that departure would never occur there. Both lists were nonempty at 99.58% of departures. Sets matched 40.62% of the time, and ordered lists only 8.00%. For a **single** hypothetical choice, a common uniform fraction of the lists would give the same ID with probability 46.41% in arrival order and 72.74% under ID order. Reversing the static list against itself yields 2.43%. These are per-history averages including both-empty lists as matching null choices. The actual bounded-integer draws need not implement this coupling at unequal lengths.

Formally, give each element a subinterval of [0,1) of equal width in each of the two lists. The sum of pairwise intersection lengths for the same element gives the shared-fraction match probability. Replace an empty list by a single reserved null symbol. The largest achievable match for any coupling of the two uniform laws on sets \(C,D\) is

\[
\sum_i\min(P_C(i),P_D(i))=\frac{|C\cap D|}{\max(|C|,|D|)} .
\]

Each matched element can carry at most that much mass individually. Assigning the common masses first and pairing the remaining disjoint supports achieves the bound. This benchmark averaged 90.38% for movement. It is local and conditional. Maximizing agreement of the entire histories is a different question because departures and future opportunities themselves change. No part of the Jaccard difference here can be uniquely assigned to motion without a structural assumption linking choices across counterfactuals.

## Reproduction

    OPENBLAS_NUM_THREADS=1 python -m experiments.pairing --workers 4
    python -m experiments.pairing --summarize
    python -m unittest tests.test_pairing

[Run counts](runs.csv), [single-draw diagnostics](matches.csv), [overlaps](pairs.csv) and [paired differences](contrasts.csv). Tests enumerate ordered subsets with up to four elements against a common discrete grid, check the upper bound and the reversed-list identity. The control does not describe the effects of a particular physical navigation process. Its purpose is to show why a coupled-sample statistic needs a physical interpretation of the coupling itself.
