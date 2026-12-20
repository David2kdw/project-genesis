# Conditional chronology calculation

[Source version, scope and discrepancies](../../literature/notes/selection.md) · [Code](../../experiments/audit.py) · [Numbers](early_life.csv)

Run `python -m experiments.audit` offline at the repository root. The CSV gives the normalized posterior mass below a rate of 1 per Gyr with a bounded prior uniform in log rate. Times are in Gyr. Each row uses the likelihood of emergence by the early bound conditional on emergence by the permitted bound. A positive second window adds one independent, unselected success under a shared rate. Zero omits that factor. No estimated population of worlds enters this example.

The ordinary rate integral over decades and midpoint summation on a log grid agree to the ten places printed in all four rows. For the “Optimistic” case, the printed times 0.2 and 3 give **9.12%**. Spiegel and Turner's author manuscript v4, Fig. 1 caption and p. 5 text quote about 12%. The discrepancy is unresolved. Replacing the reported value with the integral changes neither the direction of the likelihood preference nor its boundedness. The alternative timing rows give 47.46% and 1.01%, and adding the specific hypothetical independent success to the optimistic case gives 0.975%. These are different assumptions and conditioning events. This exercise does not estimate a prevalence of life.
