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
