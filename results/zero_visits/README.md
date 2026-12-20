# Four numbers do not determine four parameters

[Derivation and proof](../../docs/theory/zero-visits.md) · [Study question](../../research/design/I-zero.md) · [Version record](../../literature/notes/intervals.md) · [中文日志](../../research/journal/44-zero-visits.md)

Each cell is structurally silent or eligible. Only eligible cells have persistent spells (Poisson mean b) and single-date spells (mean ℓ per visit). Each spell is reported independently with probability q each visit. We see only a positive or negative indicator per date. Dates are exchangeable in this model. The four unknowns are the eligible fraction ψ, b, ℓ and q.

![Contrasting latent distributions, identical four-visit records and cost of separating nearby alternatives](../../figures/png/zero_visits.png)

In A the storage of probability at zero differs from 75.74% to 50%. Very small weights fall below the log scale. In B **every** four-visit pattern has the same probability in both models. Equal observed distributions leave no statistical test, even with arbitrarily many independent four-visit cases. In C the first pair separates on the fifth visit and a second pair separates on the sixth. The vertical scale shows rigorous lower and upper bounds on required independent cells under equal prior odds. The first two panels show only the first pair. Colors in C identify the two separate comparisons.

## Verification

Run these offline at the root.

```sh
python -m experiments.zero_visits
python -m experiments.zero_resolution
python -m figures.zero_visits
python -m unittest tests.test_zero_visits -v
```

- [witnesses.csv](witnesses.csv) contains integer enclosures. Divide low and high by denominator. The exact rational centers and radius for the proof are in [the verifier](../../experiments/zero_visits.py). The correction and derivative rows bound the terms in a contraction mapping on each input box. The slope rows exclude zero at both locally regular four-visit solutions. The base and rival coordinates enclose the two different parameter vectors, with μ = b+ℓ and c = b/μ. Each void difference is rival minus base. Zero in an interval alone would not establish equality. Equality through the stated number of visits follows from the fixed point argument and reconstruction.
- [separation.csv](separation.csv) uses independent cells and the optimal binary decision between the two specified prospects. For n cells, equal prior odds and one-cell affinity ρ, 90% correct requires ρⁿ ≤ 0.6 and is guaranteed by ρⁿ ≤ 0.2. Interval squaring brackets both first crossings on integers. Neither row is an exact optimal sample size. The denominator applies only to the total variation and one-minus-affinity columns.

| Last visit count with identical laws | Visits per cell | Necessary n | Sufficient n |
|---:|---:|---:|---:|
| 4 | 5 | 21,237,026 | 66,910,648 |
| 4 | 12 | 13,385 | 42,172 |
| 5 | 6 | 1,279,659 | 4,031,771 |
| 5 | 12 | 6,136 | 19,331 |

The mathematical claim of a sharp six-visit guarantee applies to exact **population probabilities** in the interior of this four-parameter family. These examples do not show that all fitted models are unstable, that five visits are typically ambiguous, or that six visits resolve different observation mechanisms. [Changing the mixing class](../field/README.md) can make ambiguity persist through any finite number of visits.
