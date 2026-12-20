# Six field examples and the cost of the assumed detection law

[Input and attribution](../../data/visits/README.md) · [Plan](../../research/design/I-field.md) · [Floor follow-up](../../research/design/I-floor.md) · [Statistical method](../../docs/theory/field-estimation.md) · [Moment proof](../../docs/theory/field-moments.md) · [中文日志](../../research/journal/45-field.md)

Data from Huynh, Schofield and Hwang, [Zenodo version 10433865](https://doi.org/10.5281/zenodo.10433865), converted to histograms under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). See the input note for changes and provenance. The likelihood reference is **Table 1 in the earlier two-author [preprint v1](https://arxiv.org/abs/2304.02851v1)**. This analysis checks a method of drawing inferences from short records. It supplies no rate estimate for other planets.

![Six near-optimal profiles and the gap between a fitted law and survey-sized samples](../../figures/png/field.png)

**A.** Each tick marks a particular fit at that eligible fraction certified within two natural log likelihood units of the best possible *arbitrary* mixture of iid-conditional Bernoulli visits. The dots mark unconstrained-in-ψ candidate fits. **B.** Simultaneous confidence bands under iid sites and a hypothetical minimum nonzero overall hit probability of 10%. In this comparison the original fitted law itself need not obey that floor. **C–D.** At each assumed floor (offset slightly for visibility) the paired green points show the sharp range for a selected *exact population law*. Orange endpoints use the observed frequencies with finite uncertainty. Each disappears once its own feasibility or sampling test excludes a higher floor. A gap of less than a pixel between endpoints can still be nonzero.

## Rebuild

Use the project analysis dependencies, from the root.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m experiments.field_fit --workers 2
python -m experiments.field_envelope
python -m experiments.field_bounds
python -m experiments.field_moments
python -m experiments.field_floor
python -m figures.field
python -m unittest tests.test_field -v
```

For a verification independent of optimizer implementation, keep the archived candidate and tangent vectors and run only the last five lines. Inputs to the proofs are their **printed decimal** parameters and probabilities. Different numerical toolchains or starts can change a candidate and its diagnostics. Check a regenerated candidate with the verifier. Do not silently move an interval certificate from one set of decimals to another.

## Results

| Field series | Sites × visits | Ever seen | Fitted ψ | Shortfall bounded by (nats) | Grid points certified within 2 | Joint 95% band at floor .10 |
|---|---:|---:|---:|---:|---:|---:|
| Fisher | 464 × 8 | .138 | .154 | .423 | .13–.22 | .096–.286 |
| Blue jay | 50 × 11 | .660 | .729 | .031 | .57–1.00 | .442–1.00 |
| Catbird | 50 × 11 | .380 | .421 | .054 | .28–1.00 | .191–.874 |
| Common yellowthroat | 50 × 11 | .720 | .775 | 1.269 | .69–.86 | .502–1.00 |
| Tree swallow | 50 × 11 | .580 | .682 | .112 | .51–.98 | .363–1.00 |
| Song sparrow | 48 × 11 | .500 | .678 | 1.603 | .50–1.00 | .286–1.00 |

The grid step is .01. Every grid point in the indicated ranges has a concrete qualifying fit. Failure to certify a point is inconclusive. These ranges are not confidence sets. The last column uses six one-sided limits for each of six series, conditional on comparable independent sites, with nominal 95% joint coverage before rounding. Use the full-precision [table](confidence.csv) for numerical comparisons. The reported series can share sites. No independence across species is needed for the union bound. Spatial dependence *within* each series would matter.

1. [Rounded checks](rounded.csv). The positive Poisson sum reproduces all six chosen AIC values to the printed tenth. For blue jay Table 1 omits ZINc, so this checks its simpler ZIB fit. The deposited song sparrow vector has 48 entries, 24 positive. This conflicts with the description of 50 sites and 52% positive in HH23 §5.2. The 48 entries give 184.702 at rounded parameters, consistent with the printed 184.7. In [66 hypothetical two-positive additions](scenarios.csv), AIC at the printed fit would span 194.65–206.70 and the reoptimized ψ candidates range .548–.782. The additions are sensitivity scenarios, never used as data. The discrepancy remains unattributed.
2. [Candidates](candidates.csv), [profile](profiles.csv). Numerical search in a = qℓ from 0.000001 to 1.5, b from 0.000001 to 12, q from .01 to .99, and ψ from .001 to 1 when free. L, U in bound_mask mark a search limit in that order. Blue jay hits the lower q limit. Its fitted μ over 21 is unstable and should not be used as an abundance estimate. Of 4,800 grid starts, seven reported a convergence failure. Three winners among the 600 retained grid fits had nonzero solver status (fisher .17, blue jay .62, yellowthroat .68). Each was corroborated within 0.00001 log units by at least six other starts. One start failed in the 66 sensitivity cases. The free candidates had no failures in their final 23 starts. The optimizer locates plausible points. The actual guarantees come from [tangents](tangents.csv) and [outward bounds on 606 candidates](gaps.csv). Improvement at any point by any binomial mixture is at most its gap_upper divided by denominator. The slope_excess column measures the upper bound on the tangent polynomial maximum less n, in the same units.
3. [Sharp population bounds](moment_bounds.csv), [explicit alternatives](witnesses.csv). For the full law implied by each free candidate, **every** proportion between the positive lower endpoint and one is compatible with some mixing distribution over the unit interval. The lower endpoints lie within 0.0000031 of the fitted fractions. At the other extreme, all sites can be positive, but this requires very faint sites. Among the six examples the largest possible floor for an all-positive population ranges from approximately 2.89 × 10⁻¹² (catbird) to 7.92 × 10⁻⁵ (song sparrow). The decimal quadrature witnesses agree in all required moments within 10⁻⁴⁰. Exact existence follows from the proof.
4. [Floor comparison](floors.csv). Divide integer endpoints by denominator. Above cap no law of the prescribed form has the candidate count probabilities exactly. For fisher at floor .001, the population range is about .1540–.1610. At .01 it is .1540–.1547. Yet even at .01 the finite-sample band has upper endpoint one. Perfect knowledge of the fitted distribution would be much stronger evidence than having the sample. [Sampling limits](confidence.csv) have separate lower, upper and floor_upper columns. Apply empty before interpreting them. The test for the floor was added after the first five-limit version could not exclude any high floors. The error allocation was recomputed for the full construction.

These aggregate field records cannot test exchangeability in visit order, actual independence, stationarity of eligibility, observer errors or causal explanations of absences. In particular a floor on the overall recovery chance integrates physical activity and observation efficiency. It cannot generally be established by a test of the detector in isolation.
