# I1c · What is gained by an upper bound on brief activity?

[Origin of the question](../../research/design/I-short.md) · [Full-calendar notation and proof of the inverse](intervals.md) · [Empirical histories](../../results/terminal/)

Take three distinct calendar dates i, j, k in increasing order. In formulas for overlaps label these visits 1, 2, 3. Suppose the conditions of I1 with a common recovery q hold and \(C_{13}>0\). Supply a bound
\[
               \eta=w_{22}/C_{22}\le\delta\le1.
\]
It applies to the **intensity weighted by presence at the middle visit**. It is neither a fraction of all new starts nor the proportion of positive reports at date two with both neighbors negative.

## 1. Pair information

By contiguity all spells present at the middle date except middle-only ones are present on at least one adjacent pair. The intersection of these pair sets consists of those spanning all three. Thus
\[
        R=\frac{h_{12}+h_{23}-h_{13}}{h_2}=q(1-\eta).               \tag{1}
\]
Given the three two-visit laws alone, the sharp set for q is the [pair set of I1 §3](intervals.md) intersected with \([R,R/(1-\delta)]\), omitting the upper limit at \(\delta=1\). Indeed that extra inequality is equivalent to exactly the added constraint once w is reconstructed. The sharp set for s is the image of this interval under \(s=h_{13}/(q h_1)\). This uses **three dates** even when no cell is observed on all three dates. Pair laws can be learned from different independent samples of comparable cells. If the spell may skip the middle date and reappear, the subtraction in (1) is invalid.

In particular \(\delta=0\) makes q identifiable from pairs. Given any \(0<\delta<1\), start at \(\eta=0\) and \(q\le1-\delta\). Apply the I1 rival with multiplier \(r=1/(1-\delta)\). All one- and two-date laws agree. Now \(\eta'=\delta\), \(q'=q/(1-\delta)\), \(s'=s(1-\delta)\). The full allowed change on this example is attained, however many cells are used to learn those pairs.

## 2. Rate of estimation with the entire table

Fix \(0<\rho\) sufficiently small. Allow all w with \(1\le C_{13}\) and \(\max_i C_{ii}\le4\), \(q\in[\rho,2\rho]\) and \(\eta\le\delta\). These numerical bounds define a regular subclass with substantial spanning intensity and allow changes of overlap under fixed marginals. The rates below are for this class. For **either** q or s, the infimum over all estimators of the largest expected squared *relative* error, using n iid complete three-visit records, is within universal constant factors of
\[
         \min\!\left\{1,\ \frac{1}{n\rho^3},
                             \ \delta^2+\frac{1}{n\rho^2}\right\}.   \tag{2}
\]
The result allows every \(n\ge1\) and \(\delta\in[0,1]\). It describes a class of models, independent of our particular estimates of w. The high-intensity saturation calculation of I1 is outside this limit.

### Upper bound

Estimate the inclusive probabilities of positive sets in I1 §8 by their sample proportions, clipped above at \(C\rho^j\) for a set of size j. For instance one may use \(C=2^3 E U^3\) with U Poisson of mean 12. Indeed the total number of spells has mean at most 12. Conditional on those spells, the probability of covering j positives is at most \((2\rho U)^j\) with that total in place of U, by independence across dates and a union bound. This also covers the smaller moments. The clipping interval contains the true value. Thus errors in root mean square are \(O(\sqrt{\rho^j/n})\).

Use the cancellations of I1 §8 to compute \(\widehat h_S\) for each desired set S. On the clipped box, X,Y,Z,U of that section are all bounded away from zero for small \(\rho\). The overlaps of order j have root mean squared errors at most \(C'\sqrt{\rho^j/n}\). To see this, each product in the numerator of the log increment for a j-set has total weight at least j when a variable for a k-set has weight k. Replacing a factor at a time in the product gives error at most a constant times \(\rho^{j-k}\sqrt{\rho^k/n}\) when \(k\le j\). The bounded reciprocal factors and outer log have bounded derivatives, and change the weighted numerators by at most this order as well. For \(k>j\) the box error alone is enough. This argument is uniform over the class, without a normal approximation.

Clip estimated \(h_1,h_2,h_{13}\) used as denominators below at \(\rho,\rho,\rho^2\) respectively. These lower bounds hold for the true values. Estimate q by either the triple ratio or (1), projecting to \([\rho,2\rho]\). The former has relative root error \(O((n\rho^3)^{-1/2})\), the latter \(O(\delta+(n\rho^2)^{-1/2})\) including its possible relative bias from (1). For s use \(\widehat h_{13}/(\widehat q\widehat h_1)\) projected to \([1/4,1]\). The additional relative root error is \(O((n\rho^2)^{-1/2})\). Choose the better *bound* based on n, \(\rho,\delta\), using a constant estimator for the trivial bound. The choice assumes the bounds are available.

### Lower bound

Use \(q=\rho\) and a reference grid \(w_{13}=3/2,\ w_{11}=w_{33}=1,\ w_{12}=w_{23}=1/2,\ w_{22}=0\). For a small nonnegative d the two alternative paths below have \(q'=(1+d)\rho\) and remain in the class under the specified choices. Any exact word with j positive dates has probability at least a constant times \(\rho^j\) in the reference population. One spanning spell and no others suffices.

1. Before dividing the whole grid by \(1+d\), add d to \(w_{13}\), and subtract \(d/2\) from each of \(w_{11}, w_{33}, w_{12}, w_{23}\). This preserves all three diagonal C entries before division. After division the three single-date laws are unchanged and both populations have no middle-only spells. The survival ratio changes by \(d/3\). In the void exponent all changed terms are \(O(d\rho^2)\), and in the probability of an exact triple the difference is \(O(d\rho^3)\). For the latter, use the analytic expansion in I1 §6 uniformly in d. Orders zero through two vanish identically for the triple along the entire path, also after differentiating in d. The chi-squared divergence of the alternative from the reference is at most \(C d^2\rho^2\) by summing over eight words. Choose \(d=c\min(1,(n\rho^2)^{-1/2})\).
2. Use the exact pair-matched rival with multiplier \(1+d\). Its middle-only fraction is \(d/(1+d)\), the survival ratio changes by a factor \(1/(1+d)\), and the change in every exact word probability has magnitude \(O(d\rho^3)\). Thus the chi-squared divergence is at most \(C d^2\rho^3\). Choose \(d=c\min(\delta,(n\rho^3)^{-1/2})\). The construction obeys the supplied bound.

For small fixed c the product experiment in each comparison has total variation at most one half by tensorization of one plus chi-square and Cauchy–Schwarz. Deciding which target value is closer to an estimate makes at least one squared risk of order at least \(d^2\) in relative units, because the two parameter values are comparable and have relative separation of order d. The larger of the resulting lower bounds gives (2) up to a factor of two. The second comparison is vacuous at \(\delta=0\).

## 3. Converting finite duration observations into a bound

Suppose start-and-delay produce an expected arrival weight \(a_v\ge0\) at integer date v from 0 onwards, known up to common scale. Durations T are independent of arrival date. A spell arriving at v stays through \(v+T-1\). Define
\[
 G(t)=\sum_{j-t<v\le j}a_v,\qquad
 F(t)=\sum_{i<v\le j,\ j-t<v\le k-t}a_v .
\]
Then \(\eta=E F(T)/E G(T)\), and \(F(t)=0\) whenever \(t\ge k-i\). In particular a strict deterministic minimum at least the span is sufficient. For continuous durations the sums become measure integrals with the same half-open conventions.

Take N iid calibration histories censored together after a horizon H at least the largest required age. Use \(m=\min_{i\le N}\min(T_i,H+1)\). With confidence at least \(1-\beta\),
\[
                       P(T<m)\le u=1-\beta^{1/N}.                 \tag{3}
\]
Indeed if the event on the left fails, all observations exceeded the first duration t with \(P(T\le t)>u\). The chance is at most \((1-u)^N\). If that t is greater than H failure is impossible. This one-sided order-statistic argument remains valid with atoms and the strict inequality on T.

On (3), for **every** calendar with \(k-i\le m\) and \(G(m)>0\), the following bound is sharp given the single constraint on T:
\[
          \delta_*=\max_{1\le t<m}\frac{u F(t)}
                                 {u G(t)+(1-u)G(m)}.             \tag{4}
\]
An empty maximum is zero. All long durations contribute nothing to F and at least \(G(m)\) to G. For a fixed short-duration law the ratio increases with its weight, so take weight u and place the rest at m. The ratio of the remaining averages is a denominator-weighted mean of the displayed fractions. The bound is attained by putting all short durations at a maximizing t. For calendars lacking these conditions take the trivial bound one. This argument allows date selection using the calibration histories. With several calibration populations, allocate \(\beta\) across them.

A sample from the empirical calibration distribution has \(\eta=0\) on those short calendars. Drawing from that distribution only checks the calculation conditional on it. For independent future surveys of the same underlying law, one can combine (3) with a conditional survey error budget \(\alpha\). The union failure probability is at most \(\alpha+\beta\). No such transfer holds automatically to populations with different duration laws, informative duration censoring or a time trend in duration conditional on arrival.

## 4. An explicit survey interval

Use I1 §8 binomial boxes for the six inclusive hit probabilities on singletons and pairs, with error \(\alpha/6\) each. For example \(h_{12}=\log(1+(d-ab)/[(1-a)(1-b)])\). Bound the ratio (1) by using the lower numerator and upper denominator, and conversely. Intersect the implied q range with \([0,1]\), then bound \(h_{13}/(q h_1)\) the same way. This gives simultaneous coverage of q and s when the bound is correct. No observed triple frequency is required, though the frequencies used may be correlated. If we want to combine this with the two full-table intervals from I1 §8 we can split the error allocation among them and intersect. Choosing a narrow interval after looking at the data without such an adjustment would lack the claimed guarantee.
