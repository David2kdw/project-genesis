# B1 and B2 · Shared records in the infinite-cohort limit

Run from the repository root with the analysis dependencies.

```sh
python -m experiments.records
python -m experiments.records_check
python -m experiments.moments
```

See the [design](../../research/design/B-records.md), [configuration](../../configs/records.json), [one-mark theorem](../../docs/theory/shared.md), [long-register method and sign certificate](../../docs/theory/majority.md). All time units below are visits. Logarithms are natural. The selection benchmark concerns a vanishing frequency of a macroscopic mutant. The growth optimum concerns all residents changing together in a low-density limit with no demographic noise.

## Response and log-growth optima

[Single-mark comparison](single.csv). The analytic solution was interior in 199 of 450 grid cells. Across the checked points the largest absolute difference between stationary accuracies obtained from the formula and the transition matrix was 2.34 × 10⁻¹⁵ rounded up. The largest growth difference per visit was 0.13151 at u = 0.51, q = 0.005, e = 0, H = 2.1, L = 0.5. At the reference (u = 0.64, q = 0.12, e = 0.01, H = 2.1, L = 0.16) the invasion-resistant reliance was 0.63277 and numerical growth optimum 0.58778. The log-growth difference was only 0.00122. The ordering follows from the theorem. Magnitude requires parameters.

[Longer registers](register.csv), [sample of curves](curves.csv). Each of the six rows below has 90 design points. Count a difference in reliance if greater than 0.00001 in magnitude.

| Reading | Writing | Resident above optimum | Below | Within tolerance |
|---|---|---:|---:|---:|
| majority | output | 50 | 0 | 40 |
| private random draw | output | 47 | 0 | 43 |
| majority | uniform | 17 | 5 | 68 |
| private random draw | uniform | 0 | 0 | 90 |
| majority | external | 0 | 0 | 90 |
| private random draw | external | 0 | 0 | 90 |

External writing removes the resident effect on the register by construction. Depth one is repeated for the two reading rules. These cells have no interpretation as independent measurements. Each search resolved one stationary response. The largest grid residual was 1.08 × 10⁻¹⁴. Numerical extrema use a 41-point grid and refinement of derivative sign changes, which can miss close roots or tangencies. The [original method](../../research/failures/register-v1.csv) failed six checks near endpoints. Tests now compare all six against independent direct optimization.

Even when reliance is re-optimized, longer memory can lower growth. At u = 0.64 with majority reading, output writing and the reference yield and error, the optimized log-growth values are

| q | d=1 | 3 | 5 | 7 | 9 |
|---|---:|---:|---:|---:|---:|
| 0.01 | 0.62194 | 0.62579 | 0.60206 | 0.58182 | 0.56431 |
| 0.12 | 0.43946 | 0.38613 | 0.35837 | 0.34578 | 0.34032 |

The admissible reading policy cannot ignore specific obsolete entries while using recent entries. Giving the policy that option would nest the feasible strategies and could eliminate the decline in optimal value. This is a loss from constrained aggregation, not a cost of possessing optional information.

The five opposite orderings occur with uniform writing, slow switching and majority votes. The largest reliance difference against the one-mark direction was 0.00716. One sign is [certified](certificate.csv) exactly. In that case the resident uses 0.17059, the computed growth optimum 0.17427 and the growth gap is just 0.00000319. A [broader search](search.csv) retaining output weighting at d=3 considered 58,080 grid points and 131,072 scrambled Sobol points in yield ratio, cue, reversal and error. It screened a crossing by bisection where S(0)>0, retaining x between 0.0001 and 0.99999. Of 33,672 and 87,709 interior crossings, none had a centered-difference slope of accuracy exceeding 0.000001. The screen can miss other roots, boundary cases and small effects. It provides no proof. See the script for transformations, including the log-spaced yield contrasts.

## Validation and an outlier

[Independent sign simulation](validation.csv) starts empty, runs 150 visits to warm up, then 800 visits each for 500 independent worlds per design. It samples absolute signs and a circular buffer, with infinite-cohort action fractions. Standard errors use per-world means. Of 72 correlated checks on growth and accuracy, two summaries of the **same path ensemble** differed from stationarity by about 3.37 estimated standard errors. In this external one-bit case the growth statistic is affine in accuracy. Relative sign correctness is the exclusive agreement of two fresh noise draws each visit and is independent across visits. An [exact binomial check](check.csv) yielded 348,241 of 400,000 successes versus 0.8724 expected fraction, two-sided p = 0.00067 before accounting for searching many cells. A separate, larger follow-up gave 17,446,290 of 20,000,000, p = 0.252. The original excursion remains in the results. Neither a small unadjusted p nor the later null result can certify correctness by itself.
