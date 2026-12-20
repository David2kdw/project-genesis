# C2 · What does zero say?

[Design](../../research/design/C-survey.md) · [sampling models and proofs](../../docs/theory/survey.md) · [source locations](../../literature/notes/light.md). Run `OPENBLAS_NUM_THREADS=1 python -m experiments.survey`. Tables use fractions. Percentages below concern specified signal classes and models only.

## A published aggregate case

From Price et al. v3 Table 3 and §5.3. No reprocessing or access to privately held data. The independent-target column assumes a 50% conditional chance of recovering a qualifying in-band continuous emitter per star, no false positives, and no extra independent information from repeat visits. The Poisson column changes the count law. The last column uses hypothetical independent 50% recoveries per cadence of a persistent owner, from most balanced to most concentrated assignment of repeat visits compatible with totals. These are alternative assumptions, not error bars.

| Receiver | Primaries | Cadences | Reported 95% | Independent-target 95% | Poisson 95% | With independent repeats |
|---|---:|---:|---:|---:|---:|---:|
| GBT L | 882 | 1,013 | 0.45% | 0.6782% | 0.6793% | 0.6312–0.6774% |
| GBT S | 1,005 | 1,076 | 0.37% | 0.5953% | 0.5962% | 0.5750–0.5947% |
| Parkes 10 cm | 189 | 966 | 2.0% | 3.1451% | 3.1701% | 1.6204–3.1284% |

[Exact calculations](benchmark.csv) reproduce the scale of the discrepancy already identified by **Margot et al. (2023), §5.3**. At the three originally reported values, independent-target probabilities of zero are 13.7%, 15.6%, 15.0%. Rounding a Poisson calculation to binomial precision does not explain these differences. The source calls the limits coarse. We do not speculate about the original computation. Replacing the L reference chance with M23's 12.7% scenario yields 2.670%. That scenario comes from scaled recovery of a particular injection population in a BL-like pipeline. It is not a calibration of the published data. We apply neither of these efficiencies to all transmitters. This exercise cannot constrain silent activity, the origin rate of life, or the prevalence of intelligence.

## When clocks matter

The next two experiments are synthetic. N=882 and 50% conditional processing success are kept as scales. They do not reconstruct times, frequencies, thresholds or signal distributions of the survey.

- [Switching experiment](markov.csv). Three integrations of five minutes starting ten minutes apart. At duty 0.5 and correlation time 1 minute the chance of staying on throughout all three is 0.0000701. The chance of being on at all midpoints is 0.1250. For any positive overlap in each integration it is 0.8819. After the additional 50% mark, the corresponding upper limits are vacuous, 5.42%, 0.769%. For 1,000 minutes of correlation all three eligibility probabilities lie between 0.493 and 0.497. The three tests bracket temporal rules, not instrumental completeness.
- [Slot experiment](schedules.csv). With exactly 15 lit slots among 30, uniform triples guarantee success probability 455/4060 before processing. Independently randomizing per target gives a 95% upper limit of 6.0512% on a null. For the example of independently phase-shifted contiguous cyclic blocks, 1,330 of 4,060 common triples cannot confirm at **any** phase. The averaged null probability even at prevalence one is 32.76% for one shared randomized schedule vs \(8.15\times10^{-23}\) for individual randomization. The actual schedule, if available, is informative. A conditional analysis can favor a chosen schedule under a narrower model.
- [Independent LP checks](games.csv). In 224 finite games with 4–10 slots, 1–4 visits and all hit counts, the maximum absolute difference in value or achieved worst-case payoff from the combinatorial result was \(5.47\times10^{-13}\) in the recorded run. Solver roundoff may vary. [Unit tests](../../tests/test_survey.py) also check the temporal transition algorithm against inclusion-exclusion.

For an arbitrary stationary process the duty fraction alone allows zero probability of passing three equally spaced instantaneous confirmations whenever duty is at most 2/3. Gains from randomizing assume a choice among genuinely feasible slots, no response to the schedule, a full set of distinct visit opportunities and a temporal model independent of other losses. No physical observing program is recommended on these results alone.
