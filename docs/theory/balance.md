# Equal first-step output, opposite fates under inversion of the two layers

[Selection and controls](../../research/design/H-balance.md) · [Extra control](../../research/design/H-mirror.md) · [Comparison theorem](provision.md) · [Existence criterion](diversity.md)

These constructions concern compatible signals with a label exclusion. They use the eight-setting coefficients \(a=.9659925,\ b=.8018505\), one blind draw, equal starting densities \(z=1/6\), and only different-origin transmissions. The provenance tags are inherited without change. Balancing a layer reassigns tags within that layer. This is a hypothetical intervention on provenance, not a transfer of the physical record between different input streams.

## Why the first aggregate distribution agrees

In L sites take X occupied by present carriers and X with previous marks. The label counts in the two sets are x and w. Label the remaining \(L-X\) slots blank in each layer. Pair the labelled arrays by a uniform permutation. A visible pairing is one between two nonblank slots with different labels. Inverting the permutation and interchanging the arrays preserves the number of visible pairings exactly, along with the counts of same-label and total nonblank pairings. The permutation is still uniform. The aggregate number of current users seeing a blank or withheld record is X minus the visible count in either direction.

Given the counts, all operations at visible encounters share one law and all others share a second. They can use the same draws in both assignments. Subsequent blind visits and acceptance can similarly be coupled for this update. The vector of aggregate first-step exposures, viable opportunities and occupancies thus has the **same distribution at every finite L** under \((x,w)\) and \((w,x)\). Unknown classes and correlations with a site's fresh increment would invalidate the argument. The copied labels belong to current users. Their future supplies need not agree in law.

## The deterministic consequence of balancing current users

Let \(r\ge24\) be the available label count and u the uniform shares on these labels. Previous shares q can be arbitrary on them. The best static coefficient is \(M=1-1/r\). With equal shares on both dates, initial growth holds precisely for \(r\ge24\). At r = 23 the update falls short by more than .0000146 and at 24 exceeds z by over .0000189, with [exact bounds](../../results/balance/certificate.csv). Monotonicity and the sign at .256 at r = 23 put the decreasing case below the lower basin boundary. The separate condition for **some** persistent equilibrium is only \(r\ge13\).

Now start **only** the current layer at u. The first exposure is \(e_0=M\), since every q sums to one. The first density \(n_1>z\). The new shares satisfy
\[
 p_1-u = c(u-q),\qquad
 c = \frac{bz}{r(a+bzM)} \le c_0=\frac{bz}{24a}.
\]
It follows that \(e_1=1-p_1^\top u=M\). Also the delay-adjusted potential
\[
 G_1=M-c^2\|u-q\|_2^2-c^2\|u-q\|_1^2/2
 \ \ge\ 23/24 - 3c_0^2 = h,
\]
using \(\|u-q\|_2^2\le1\) and \(\|u-q\|_1\le2\). At that lower bound \(S(z(a+bzh))-z>.0000171\) and \(a/b+h>3/4\), again certified. The [forward potential comparison](provision.md) keeps all densities at least z. These exposures agree even if a single label supplied all previous records. The [convergence argument](diversity.md) gives a positive limit. All current labels remain represented in the limit under cross-only access because any missing label would have a strictly higher return than the average.

**Interchange the layers.** If the current shares instead put all mass on a single label and the previous shares are u, there is exactly the same first-step mean. Only one label can now be copied, hence all later exposure is zero and the density converges to zero. This distinction persists for strictly positive current shares sufficiently close to that vertex, since two densities below .13 are attained in finite time and the update is continuous. With all labels initially represented in both assignments, the survival difference can arise despite identical support and equality of the one-step aggregate law. Rational preparations from such an open set can be scaled to integer experiments. At any fixed diagnostic date after the declining trajectory is below .13, the two probabilities of crossing .15 approach 0 and 1 as capacity grows. No infinite-time survival at fixed finite capacity is implied.

## Application to acquired preparations

Each of the selected 97 raw starting pairs uses total mass 1/6 at both dates. The **current**, **both** and **mirror** comparisons have uniform current shares in the fluid model and are covered by the positive comparison above. The **previous** and **unaltered** comparisons retain the uneven current shares. We [advance rational intervals](../../experiments/balance_certificate.py) through their first few dozen updates, using outward integer arithmetic and the enclosed alternating series from H3a. Success for a collapse check requires simultaneous strict upper bounds below .13 on two consecutive densities. This is sufficient even with all future signals available. The corresponding [margins](../../results/balance/collapse.csv) and [numerical trajectories](../../results/balance/fluid.csv) have different evidential roles. The interval results are deterministic. The finite draws round balanced shares to integer counts, introducing both random remainder assignments and subsequent demographic noise.
