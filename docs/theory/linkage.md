# How much can a linked observation buy?

[Memory model](retention.md) · [experiments](../../results/linkage/README.md)

The two fully specified hypotheses are H (half) and R (reflected) under iid Gaussian input with nonzero covariance. Unless stated otherwise, use independent histories for different observation pairs and record the same non-degenerate, correctly centered scalar projection at each time. Keep only its sign. Miscentering, biased detection, non-Gaussianity and shared relabeling errors are separate models.

## One bit per measurement

For \(s<t\), let \(A_{st}\) denote the retained coefficient of \(Y_s\) in \(Y_t\). The correlation of the two unthresholded measurements is \(\rho=A_{st}\sqrt{v_s/v_t}\). They can be standardized and represented by projecting a two-dimensional standard normal onto two unit vectors at angle \(\theta=\arccos \rho\). The orientation is uniform. Opposite signs occupy two wedges of angle \(\theta\). Thus the mismatch probability is \(\theta/\pi\), and the sign product has expectation \(2\arcsin(\rho)/\pi\). For numerical stability the program computes \(\theta\) as the angle of a vector with legs \(\sqrt{\sum_{j\le s}p_{jt}^2}\) and \(\sqrt{\sum_{j>s}p_{jt}^2}\). This avoids subtracting nearly equal numbers.

With probability \(r\) a trial links the correct two measurements. With the remaining probability it uses a second independent history for the second measurement. Independently reverse each sign with probability \(e\). The product's expectation is attenuated by
\[
  \lambda = r(1-2e)^2 .
\]
Let \(a_i,b_i\) denote the ideal expectations under H and R for pair \(i=(s,t)\). The observed mismatch probabilities are \((1-\lambda a_i)/2\) and \((1-\lambda b_i)/2\). The two signs are balanced and invariant under simultaneous negation. Hence mismatch contains all hypothesis information in the pair. A wrong linkage to a correlated history or repeated use of a common permuted pool can invalidate this reduction to independent trials.

For known reliability and equal prior probabilities, with \(n\) histories let \(f,g\) be the two binomial mass functions for the count of mismatches. Assign each count to its more likely hypothesis. The minimum probability of error is
\[
 B_n = \tfrac12\sum_{k=0}^n\min(f(k),g(k)).
\]
Since the likelihood ratio is monotone in \(k\), two cumulative tails suffice. Since the extra observation can be ignored, \(B_n\) is non-increasing. At \(\lambda=0\) or \(a_i=b_i\), every \(B_n=1/2\). Otherwise it tends to zero by concentration. For a fixed founder measurement and growing gap, H loses all correlation, while R retains correlation \(\sqrt3 R_\infty\). For consecutive late measurements, H has limiting mismatch \(1/3\), R has zero mismatch in the limit. The latter comparison is sensitive to a noise floor.

## Reliability can imitate forgetting

One pair type with unknown reliability identifies only the product \(\lambda a_i\) or \(\lambda b_i\). Even an infinite sample need not separate the two. With \(\lambda\in[L,1]\), the population laws overlap for that pair exactly when \(L b_i\le a_i\). Here \(0<a_i\le b_i\), since R retains at least as much as H while preserving all \(v_s\). If freely varying by pair type, any shared point of the coordinate intervals gives identical observation laws at **every** sample size, including under adaptive selection of pair types from that menu.

If the same unknown \(\lambda>0\) applies to two types, their two product expectations have a ratio independent of \(\lambda\). Different ratios identify the schedule. In particular type \(0=(1,2)\) has \(a_0=b_0=1/2\), so it calibrates the scale without directly distinguishing the models. For any finite experiment, no uniform discrimination better than chance is possible when \(\lambda\) is allowed arbitrarily close to zero, by continuity at the common fair-sign law.

## A guarantee for an uncertain but bounded scale

Choose a fixed menu of observation types and integer counts \(n_i\) with independent trials. Let \(\hat m_i\) be the average of the measured products (±1), \(U,V\) the sets of possible expectation vectors for H and R. For a linear contrast \(c\), define its signed separation
\[
 g(c)=\min_{y\in V}c^\top y-\max_{x\in U}c^\top x.
\]
With positive separation choose the threshold halfway between these support values. Hoeffding's inequality on the individual bounded products gives either conditional error at most
\[
 \exp\left(-\frac{g(c)^2}{8\sum_i c_i^2/n_i}\right).
\]
Unused types have zero coefficient and are omitted. For two types with equal counts, the best \(g(c)/\|c\|_2\) is the Euclidean distance between the two compact convex sets when disjoint. To see this, the segment joining closest points bounds every unit projection. Its own direction attains the bound since displacement toward any point in either set cannot decrease squared distance at the closest pair. For common reliability the sets are two line segments. The endpoint projections implemented in D1f suffice since the only intersection of noncollinear extended rays is at zero.

With free allocation of \(N\) observations, Cauchy–Schwarz gives \(\sum_i c_i^2/n_i\ge\|c\|_1^2/N\). In the continuous relaxation equality occurs for \(n_i\propto|c_i|\). Normalize \(\|c\|_1=1\) for a positive gap, allow zero if separation is impossible. For the following explicit solutions every direction satisfies \(g(c)\le\|y-x\|_\infty\) for any \(x\in U,y\in V\). A direction and a closest pair with identical values establish optimality.

**Proposition.** Assume the menu contains type 0. Let \(0<L\le1\) and
\[
 C=\max_i \frac{b_i-a_i}{1+2a_i},\qquad
 D=\max(0,\max_i(Lb_i-a_i)).
\]
The optimal nonnegative gap for this linear Hoeffding guarantee, across any number of types and allocations, is \(D\) for independently varying reliabilities and \(\max(D,LC)\) for a common reliability. No more than two pair types are needed.

**Proof.** For independently varying scales, \(U,V\) are the boxes \([La,a],[Lb,b]\) coordinatewise. Their minimum maximum-norm distance is \(D\), and observing a coordinate attaining that positive gap suffices. For a common scale this single coordinate still works. A second feasible contrast uses coordinate \(i\) attaining \(C\) with weight \(1/(1+2a_i)\) and calibration coordinate 0 with weight \(-2a_i/(1+2a_i)\). Under H its mean is zero and under R it is at least \(LC\). For a matching upper bound, take \(y=Lb\) and \(x=\min(1,L(1+2C))a\). When \(x=L(1+2C)a\), \(y_i-x_i\le LC\) by definition of \(C\). Otherwise \(y_i-x_i\le D\). In either case \(x_i-y_i\le 2LCa_i\le LC\). The final step uses \(a_i\le1/2\). Indeed under H the first adjacent correlation is \(1/\sqrt2\), the later adjacent correlations decrease because \(v_t\) decreases and \(\rho_{t,t+1}^2=v_t/(1+v_t)\). Longer correlations are products of the adjacent ones. ∎

For target error \(\alpha\) and optimal positive gap \(G\), put \(n_i=\lceil |c_i|8\log(1/\alpha)/G^2\rceil\) on the support. This guarantees the bound, within one trial of the ceiling of the continuous solution. Integer allocations, nonlinear tests, exact risk and scientific utility are different objectives. If all wait times cost the same and all times become available, both optimal gaps approach \(L\). Choose \(s\to\infty\) and \(t-s\to\infty\). Under H correlation vanishes, while under R the total future decrement from \(s\) is \(O(4^{-s})\), so the correlation tends to one. Then \(a_i\to0,\ b_i\to1\), and \(D\to L\). Neither expression can exceed \(L\). A real experiment may have time costs, motion, loss of visibility and survivorship selection that make late pairs inaccessible.
