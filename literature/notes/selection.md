# Reading notes · chronology and selection

## ST12 — Spiegel & Turner (2012)

[Journal DOI](https://doi.org/10.1073/pnas.1111694108) · [author manuscript v4](https://arxiv.org/abs/1107.3835v4). Consulted the full main text of v4, the supplement derivation and captions, including a visual check of pp. 3–4, on 2026-12-20. The displayed DOI in the running footer of the manuscript appears to be a placeholder. Use the arXiv record and Crossref DOI. This note makes no claim about changes in other versions.

**Question.** Does early life imply a high emergence rate? A finite interval of constant hazard is a device for integrating out unknown mechanisms. The paper defines a latest allowed time for life, constrained by the time needed for observers. Conditional on satisfying this constraint, the chance of observers is assumed independent of the exact onset time. The relevant observation is that life appeared *by* an early time. This is an upper bound, not a measurement of the instant of origin.

**Result.** Write \(a=t_{emerge}-t_{min}\) and \(b=t_{required}-t_{min}\). With \(0<a<b\), their Eq. 3 gives

\[
L(\lambda)=\frac{1-\exp(-\lambda a)}{1-\exp(-\lambda b)}.
\]

It approaches \(a/b\) at low rates and one at high rates. Evidence favors fast onset to a limited extent. In the tails, a finite likelihood ratio cannot erase the choice of prior. The optimism of a rate prior versus that of a waiting-time prior differs substantially. Log-uniform priors also need bounds. Their Eq. 7 multiplies by an **unconditioned** success probability for a second, independent site with the same rate. Independence and exchangeability are substantive, especially if material can move or sites differ.

**Critique.** They explicitly consider bias towards large rates under heterogeneity and the possibility of stronger selection for early onset. Our use of a conditional prior is a choice of sampling experiment. Treating the existence of an observer as carrying no information is not a general consequence of Bayes' rule. A time-varying *deterministic* hazard also admits a nonhomogeneous Poisson model with the integrated intensity replacing the constant rate times duration. This point matters when windows vary. The inverse transform in the right half of Eq. 6 of v4 lacks the minus sign required by its left half. We use \(-\log(1-q)/\Delta t\). Eq. 3 is unaffected.

### Quantitative check

Run `python -m experiments.audit` at the repository root. [Output](../../results/audit/early_life.csv). Compare the CDF at 1 per Gyr with the log-uniform prior between 0.001 and 1000 per Gyr. Explicitly integrate \(L(\lambda)/\lambda\) on either side of the cut, splitting into decades. Check using midpoint summation in log coordinates. All four probabilities agree across these methods to better than \(10^{-9}\).

| Configuration | Early / allowed window, Gyr | Posterior below 1 per Gyr |
|---|---|---:|
| Conservative | 0.8 / 0.9 | 0.47460 |
| Optimistic | 0.2 / 3.0 | 0.09124 |
| Hypothetical | 0.01 / 3.0 | 0.01006 |
| Optimistic plus an independent success in 0.5 Gyr | 0.2 / 3.0 | 0.00975 |

The v4 Fig. 1 caption and p. 5 text report about 12% for the second row. We get 9.12% for the printed times and prior, corresponding to the visible CDF near 0.09. The difference is unresolved. It does not change the qualitative sensitivity. These are **illustrative posterior calculations under author-specified assumptions**. None is an estimate of the probability that a planet supports life.

**Implications.** Check whether relaxing the selection function makes the rate non-identifiable even from many selected histories. Also investigate what independently sampled absences contribute.

## K20 — Kipping (2020)

[Article](https://doi.org/10.1073/pnas.1921655117) · [arXiv:2005.09008v1](https://arxiv.org/abs/2005.09008v1). Read the abstract via Europe PMC and selected parts of the manuscript (comparison of limiting cases around Eqs. 14–15, marginalization and interpretation of Fig. 3, and parts of the conclusion). The evolutionary waiting time is jointly modeled. Under the assumed ordered processes and chronology, comparison of fast to slow life at the slow-intelligence limit gives 2.83 for the conservative timing and 8.73 for the more debated early marker. These are **limiting likelihood comparisons**. Prior insensitivity of such endpoint comparisons does not imply that posterior rates, prior model odds, geological dates or the waiting-time model are fixed by the data. The paper is a useful counterweight to nihilism about a single sample. ST12's prior sensitivity concerns a different target.

## E2.10 — Watson (2025)

[Article](https://doi.org/10.1098/rstb.2024.0105) · [PMC12329452](https://pmc.ncbi.nlm.nih.gov/articles/PMC12329452/). Read full main text including captions via version 1 JATS, not the separate mathematical supplement. The small-rate, ordered-step model conditions on all n steps fitting the habitable lifetime T. In the rare limit the expected m-th time is mT/(n+1), with considerable spread. If fixed forbidden intervals after earlier steps total D, subtract them from T and restore them to the final time. This gives (nT+D)/(n+1), the paper's Eq. 5.1. With final fraction 0.8, T near 5.7 Gyr and D near 1.5 Gyr the author's illustrative mean matching moves n from 4 towards 2–3. This is not a confidence interval on n. Geological delay and rare innovation can coexist. The paper discusses oxygenic photosynthesis and eukaryogenesis as candidates, geophysical alternatives, biosignature predictions and abiotic oxygen.

A mean equally divided into intervals does not imply that a typical single trajectory has regularly spaced milestones. Selecting candidate events partly because of their spacing and then treating spacing as an independent test risks circularity. Rarity of a process does not entail impossibility of observing it in a sufficiently large survey.

## E2.01 — Mills, Macalady, Frank & Wright (2025)

[Article](https://doi.org/10.1126/sciadv.ads5698) · [PMC11827626](https://pmc.ncbi.nlm.nih.gov/articles/PMC11827626/). Read the abstract, selections from “Ways around improbability” and planetary constraints, exoplanet searches and Discussion via version 1 JATS. The authors question whether apparent evolutionary singularities require hard steps. Loss of evidence or lineages, priority effects and niche modification can make repeated origins look unique or suppress them. They propose a sequence of globally permissive conditions and emphasize the need to reconstruct when such windows actually open. They explicitly allow that some geological transitions could themselves be unlikely. Vermeij's examples are known here **indirectly** via this discussion.

Their proposed exoplanet contrasts motivate stratification by age and environment. They also depend on how planets are classified, how often traces arise, how long they last, and our sensitivity. Shared terrestrial atmospheric pathways are not forced on the simulator. A conditionally equivalent timing model in this project is a counterexample of our own construction, not their quantitative model.

## CT and CL — mathematical precedents

- **CT**. Raphaël Chetrite and Hugo Touchette, [Nonequilibrium Markov processes conditioned on large deviations](https://doi.org/10.1007/s00023-014-0375-8). Read selections of [v3](https://arxiv.org/abs/1405.5157v3), §IV including pure-jump transform (Eq. 78), harmonic path measure (85) and the exit example (88–94). The selection argument here uses the harmonic special case. No large-deviation limit is needed. The original Doob references are indirect through this source.
- **CL**. Giovanni Conforti and Christian Léonard, [Reciprocal classes of random walks on graphs](https://arxiv.org/abs/1505.01323v2). Read abstract and opening of introduction only. This places ambiguity about laws with shared bridges in a larger literature. We do not invoke their characterizations as a theorem about our absorbed graphs.

## Statistical literature and limits on novelty

Targeted Crossref title searches, 2026-12-20. Access levels matter here.

- **V85**. Vardi (1985), [Empirical Distributions in Selection Bias Models](https://doi.org/10.1214/aos/1176346585), Crossref abstract. Estimation from samples with known weighting rules is a classical problem. The abstract discusses uniqueness and construction of a nonparametric likelihood estimate from multiple weighted samples. Our single selection function is a simple special setting.
- **W85**. Woodroofe (1985), [Estimating a Distribution Function with Truncated Data](https://doi.org/10.1214/aos/1176346584), Crossref abstract. A different design observes independent pairs subject to ordering. The abstract reports a condition on an inverse-probability integral for a Gaussian limit and possible failure without it. Our data contain only the selected time and assume a known closure distribution.
- **H63**. Hoeffding (1963), [Probability Inequalities for Sums of Bounded Random Variables](https://doi.org/10.1080/01621459.1963.10500830), bibliographic record only. The standard inequality used in the text is derived there in our own notation in the short checks, without relying on a paper-specific theorem number.
- **Further checks needed before claiming novelty**. [Ionides on truncation](https://doi.org/10.1198/106186008x320456), [irregular identification](https://doi.org/10.3982/ecta7372), [robust inverse weighting](https://doi.org/10.1080/01621459.2019.1660173). Crossref titles only in this pass. None supplied abstracts in the search metadata. These are priorities for comparison of assumptions, rates, and adaptive methods. The [three-regime argument](../../docs/theory/tails.md) here is self-contained and presented as an application. We have not established that it is new.
