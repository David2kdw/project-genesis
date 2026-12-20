# When two old layers matter more than a new panel

H2d · [Question](../../research/design/H-panels.md) · [Result and assumptions](../../docs/theory/panels.md) · [Derivation](../../docs/theory/panels-proof.md) · [Continuous observation](../audience/)

![Repeated independent one-step and short longitudinal tests of the same filter](../../figures/png/panels.png)

Finite probability calculations in panels A and B use no sampled histories. Panel C is the **limiting formula**, including its extrapolation to large numbers of independent replicates. The analysis assumes known laws, two prepared starting dates of equal division and fixed probabilities of visibility in each origin class. It concerns the discrimination of rules affecting a synthetic reset and placement operation. Treating a sample of naturally occurring exoplanets as independent, identically prepared copies of this mechanism would lack supporting evidence.

## What changes

The maintained mean visibility at equal shares can come from a rule that favors a mark from the same label or one that favors a different label. When the signal is usable, viable ticket totals at the first date can reveal **presence** of a bias through a tiny change in variance. Resolving its **sign**, at exactly matched magnitudes, instead requires a difference involving three distinct pairs. Seeing two updates can change constants. The exponent for the sample size changes after the third. Both layers of the lagged interaction can then carry correlated departures from balance.

* In the three-label example the two feasible signed filters have \((u,h)=(1,.49)\) and \((.32,.83)\) up to rounding, both averaging .66. At K = 192 their first viable total distributions differ by total variation \(7.264\times10^{-8}\). At K = 768 it is \(2.230\times10^{-9}\). This is a ratio of 32.58 for a fourfold change in K. The leading formula gives 32. The best probability of a correct guess in a single record is **half plus half the total variation**, not the distance itself.
* With independent **one-update** repetitions, access to the viable total and three labels, the leading number for 75% accuracy is about \(132 K^5\) for the sign test and \(358 K^2\) against zero, as K grows. For **three updates per repetition** the respective leading numbers are \(11.8 K\) and \(47.1 K\). These are powers for the specified hypotheses, not finite guarantees. In particular the constants differ, and opposing nonzero rules can have a larger third-date mean contrast than a comparison against zero.
* With two labels and a sign comparison, the first two observations are exactly uninformative by exchangeability of old marks. At K = 8 the three-update TV distances are .07866 and .04801 when retaining the viable totals and when dropping them. The best accuracies are about .5393 and .5240. The first two updates have TV below \(10^{-16}\) numerically.
* The larger-K agreement does not extend down to tiny populations. For K = 6, three labels and the sign comparison, the two-update quadratic separation on both totals is 12.32 times its leading prediction. At K = 36 the ratio is 1.248, slightly **worse** than at K = 30. Rounding changes how many users can be prepared in exact balance. The enumeration with all latent histories was limited to much smaller populations than the one-date calculation.

## Contents and checks

All systems use the reset operation in [the main configuration](../../configs/audience.json). Cases with k = 2, 3 and 4 use the positive settings and either reverse the sign (sign) or set it to zero (zero). The k = 5 check uses κ = .55, δ = .52 and retry probability .75. The deterministic computations were developed interactively after the derivation, including small-scale checks of the k = 2 to 4 settings. These are numerical audits, not a registered generalization sample. All observations called ticket include the seated totals too. Observations called people count seated abstract controllers. There are no biological or psychological assumptions behind that code name.

* [predictions.csv](predictions.csv) tabulates C and p from the proposed likelihood calculation, with the number of independent histories divided by \(K^p\) for a nominal 75% accuracy. Empty entries are the exactly uninformative cases.
* [single.csv](single.csv) gives total variation and the symmetric quadratic separation \(\sum_z(p_z-q_z)^2/[(p_z+q_z)/2]\), plus leading approximations and ratios. Zero denominators are omitted. The latter separation is asymptotic to \(C/K^p\) by the central expansion and the tail bound. At K = 1,536 across 14 nonzero contrasts and observations the ratios to the leading predictions are within .0068 of one for TV and .0134 for quadratic separation. Largest absolute sum-to-one error on the entire grid is below \(2\times10^{-17}\) on the recorded environment. No negative probability mass was detected. These are arithmetic diagnostics, not rigorous bounds on floating-point error.
* [two.csv](two.csv) uses an independent enumeration of the first hidden vector and exact conditional sampling at the next date. Both one- and two-update distances are given. [three.csv](three.csv) additionally retains the second hidden vector in the smaller examples, with the mean of the final viable count minus its neutral conditional mean at the same observed input totals. With two labels at K = 8 that contrast is ±.13059 according to direction.
* [moments.csv](moments.csv) audits the three second-update numerators using ordered pairs and triples of distinct tickets. The starting laws and pairing calculation use rational arithmetic, with decimal probabilities recovered as small fractions. The multiplier involving the equilibrium occupancy uses a numerical value followed by rational approximation. At K = 16,777,216 the nonzero ratios are within \(5.2\times10^{-7}\) of one. This checks individual moment coefficients, without evaluating the full large-K likelihood.
* [Tests](../../tests/test_panels.py) compare integer matchings to permutations, conditional probability arrays to individual assignments including unbalanced cases, triple coefficients to the joint label law, the three-date law marginalized to two dates to the two-date calculation and limiting constants to larger exact finite laws. The proposed asymptotic proof has not been independently reviewed.

## Algorithms

The single-date [kernel](../../genesis/panels.py) uses (5) in the proof. To evaluate the two balanced label tensors let \(a=A/k\) users have each label on both initial dates. The number of compatible size-j partial matchings is the coefficient of \(s^j\) in
\[
                \left(\sum_{i=0}^a\binom ai^2 i!\,s^i\right)^k.
\]
Multiply by \(j!/(A)_j^2\) for the probability that j ordered pairs all agree. The binomial expansion for the product of centered agreements follows by repeated differencing with factor \(1/k\). Integer scaling removes denominators until the final coefficients. For the remaining neutral term, let q(z) and r(z) be the blank and mean nonblank probability polynomials, and w = K−A. For u = A−l remaining active users on each layer the neutral polynomial \(F_u\) satisfies
\[
 \sum_{u\ge0}\binom{u+w}u F_u t^u
     =\frac{(1+(q-r)t)^w}{(1-r t)^{w+1}} .
\]
Expand in the number of users meeting a blank to verify the identity. Differentiate to obtain a two-step recurrence. Accumulate even and odd corrections separately by Horner evaluation. In particular, the tiny sign contrast is formed from twice the odd part. Applying two-pass coverage costs quadratic work at fixed counts. Calculate the distribution over first passes and group by number of unplaced tickets. Sweep the remaining retry count downward, each time adding the terms with that count and applying one single-ticket update to the accumulated distribution.

The [two-date algorithm](../../experiments/panels_joint.py) instead iterates over current users keeping a table indexed by remaining old counts and the viable output vector. Condition on first occupancy and extract the number seated of each label from binomial moments by the hypergeometric formula. Given these counts, the second active totals follow from (5) with a product of unequal matching polynomials for the two sides and a mixture over numbers of assigned nonblanks. The [third-date recursion](../../experiments/panels_three.py) propagates both label layers, respecting their relative order, before marginalization. These algorithms evaluate finite probability sums using floating point for probabilities and exact integers for the matching counts.

For the [rational moment audit](../../experiments/panels_moments.py) enumerate possible parent partitions of two and three ordered tickets. Three tickets from one parent are impossible. Draw old categories without replacement for each distinct parent, use the first or second factorial ticket moment per parent and apply the pair or triple weight in (7). If c is the limiting seating fraction, the three quantities checked are
\[
 \begin{aligned}
 f_2 E_+ U_2,\qquad
 K f_2 (E_+-E_-)[(Z-E Z)U_2],\qquad
 K f_3 (E_++E_-)U_3,\\
 f_2=-\frac{(c b\delta)^2 A}{k(K)_2},\qquad
 f_3=\frac{2(c b\delta)^3 A}{(K)_3}.
 \end{aligned}
\]
Their respective limits are \(B_1,H_{12},H_1\) by (8) and (9). The multipliers isolate the second- and third-degree terms of the conditional generating function after replacing \((S)_l/(Z)_l\) by its limiting value. At finite K these are projections, distinct from the complete likelihood.

## Reproduction

From the repository root, with the analysis dependencies installed, the following commands regenerate the tables, run the tests and regenerate the figure. Set OPENBLAS_NUM_THREADS=1 for small matrix products. No data files or network are required.

~~~sh
python -m experiments.panels
python -m experiments.panels_joint
python -m experiments.panels_three
python -m experiments.panels_moments
python -m unittest tests.test_panels
python -m figures.panels
~~~
