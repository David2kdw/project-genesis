# What can a circuit tell a later reader?

[Basic model](ages.md) · [Design](../../research/design/D-tags.md) · [Results](../../results/ages/README.md) · [Matching by mutual information](channels.md)

Consider the independent acquisition design with ages 0 or 1, equally probable, independent across edges. Use unit Brownian motion per site, independent among sites. Record errors are centered and uncorrelated with variance \(s>0\). As before, readers must recover every static contrast in expectation. They may adapt their linear weights to reports on the ages. The reports are independent across edges, and depend only on the respective age and private randomization. Neither the field values nor the record errors are used to form them. Gaussianity is unnecessary for MSE results.

For each edge write \(h_i=2P(T_i=1\mid\text{report})-1\). With \(M=BB^\top\), \(D=\operatorname{diag}(h)\), \(r=s+1/2\), and \(N=M-2I\), the conditional error covariance of the differences is
\[
 H(h)= rI+\tfrac14(M+DM+MD+DND).
 \tag{1}
\]
In fact if \(p_i=(1+h_i)/2\), then the drift part is \(\operatorname{diag}(p)M\operatorname{diag}(p)+2\operatorname{diag}(p_i(1-p_i))\). Independent clocks need not produce independent errors, because different edges share sites.

Let \(C\) have orthonormal columns spanning the circulation space, \(c_i=C^\top e_i\), and \(f=f_0\) the minimum-norm unit flow. Optimize over readers \(f+Cw\). Put
\[
 \begin{split}
 Q(h)&=C^\top H C=rI+\tfrac14 C^\top DND C,\\
 v(h)&=C^\top H f=\sum_i h_i a_i+\sum_{i<j}h_ih_j b_{ij},\\
 a_i&=(Bz)_i c_i/4,\\
 b_{ij}&=M_{ij}(f_j c_i+f_i c_j)/4 .
 \end{split} \tag{2}
\]
These follow from \(C^\top B=0,\ B^\top f=z,\ C^\top f=0\). The best adjustment is \(w=-Q^{-1}v\), saving conditional variance \(v^\top Q^{-1}v\) compared with ignoring the report. All gains in this note refer to the expected MSE saving. On trees the circulation space is empty and the saving is zero. A zero static-flow edge can help, since a cycle can measure a shared component of the *error* even though every constant field sums to zero on that cycle.

## Where timing can help, and at what order

Suppose a report independently mislabels each age with probability \(p\). Then \(h=d\varepsilon,\ d=1-2p,\ 0\le d\le 1\), with iid equiprobable signs \(\varepsilon_i\). Put \(L=Q(\varepsilon)-rI\), \(A=\sum_i \varepsilon_i a_i\), \(J=\sum_{i<j}\varepsilon_i\varepsilon_j b_{ij}\). Opposite sign masks preserve \(L,J\) and negate \(A\). Pairing them gives the gain
\[
 G(d,s)=\mathbb E\left[
 d^2 A^\top(rI+d^2 L)^{-1} A+
 d^4 J^\top(rI+d^2 L)^{-1} J\right].
 \tag{3}
\]
For fixed \(s>0\) this is strictly increasing for \(d>0\) if positive anywhere. Indeed for each eigenvalue \(\lambda\) of \(L\), \(r+\lambda\ge s\), and \(x/(r+x\lambda), x^2/(r+x\lambda)\) increase strictly on \(0<x\le1\). For fixed \(d>0\) a positive gain is strictly decreasing in \(s\), going to zero as \(s\) increases. At \(s\downarrow0\) use the limit of (3), dropping terms in zero-denominator eigenspaces. Their numerators vanish by positive semidefiniteness of the full conditional covariance (a null direction has zero covariance with every vector). The limit is bounded by the untagged MSE.

**Proposition.** On a connected loopless multigraph, consider any simple path from reference to target. The following exhaustive cases hold.

1. If either endpoint lies on a circuit, \(G(d,s)\sim d^2\sum_i\|a_i\|^2/r\) as \(d\to0\).
2. If neither endpoint lies on a circuit but an interior vertex of that path does, \(G(d,s)\sim d^4\sum_{i<j}\|b_{ij}\|^2/r\).
3. If no vertex of that path lies on a circuit, age reports have no value to these linear readers.

Here a circuit may use parallel edges. The graph test does not depend on which path is used. Perfect tags help in both of the first two cases.

**Proof.** Orthogonality of distinct products of independent fair signs gives \(\mathbb E\|A\|^2=\sum_i\|a_i\|^2\) and similarly for \(J\). The expansion follows from (3) at fixed positive \(s\). A row \(c_i\) is nonzero exactly when edge \(i\) belongs to a circuit, since bridges have zero circulation and a circuit gives a signed unit circulation. Also \((Bz)_i\ne0\) exactly when the edge touches a query endpoint. Thus the first coefficient is nonzero in precisely case 1.

If an edge with nonzero flow is on a circuit, take the mask with that edge alone old. In \(v=C^\top Hf\) the drift contributes \(2 f_i c_i\ne 0\). If no such edge exists but a circuit touches a flowing bridge, choose the bridge and one adjacent circuit edge as the only old records. The off-diagonal term is nonzero since they share exactly one site. Conversely, if all flowing edges are bridges disjoint in vertices from every circuit, then \(v=0\) for every mask. To translate to paths, when a path touches no circuit all its edges are bridges, its routed unit flow is orthogonal to all circulations, and hence equals \(f\). If a path first reaches a circuit at an internal vertex, the preceding edge is a bridge carrying unit flow, by summing the divergence on one side of its cut. Together with the endpoint case this proves the criterion. ∎

These orders are for the fixed error model. Even when gains are strictly positive, the fourth-order case makes very unreliable timing almost useless. Against synchronous acquisition the MSE difference is \((R-1)/2-G(d,s)\). For \(R>1\), a reversal relative to the blind ranking at fixed \(d\) can occur only once in \(s>0\), and occurs exactly when the zero-noise gain limit exceeds \((R-1)/2\).

### The cost of trusting every label

An erroneous reader might use \(w=-(rI+L)^{-1}(A+J)\) even when \(d<1\). For each eigenvalue \(\lambda\) let \(a,b\) here denote the corresponding components of \(A,J\). Pairing signs as above, that coordinate contributes the following to the expected gain, averaged over masks and summed over coordinates.
\[
 \frac{2(da^2+d^2b^2)}{r+\lambda}
 -\frac{(r+d^2\lambda)(a^2+b^2)}{(r+\lambda)^2}.
\]
This is a quadratic in \(d\) with a negative value at zero and a positive value at one after averaging whenever timing helps. Therefore precisely one sign change occurs in the interior. Availability of additional data improves the mathematical optimum weakly. Its use with a wrong error model can substantially increase the loss.


## Comparing two observations under the same posterior variance reduction

Require each posterior distribution to be symmetric under \(h_i\mapsto-h_i\). A channel with \(u_i=\mathbb E h_i^2\) reduces the expected variance of its raw age by \(u_i/4\). This is one measure of the timing information, restricted to binary ages. Two ways of producing it are:

- Always give a noisy date with error probability \((1-\sqrt{u_i})/2\). Then \(|h_i|=\sqrt{u_i}\).
- Independently reveal the exact date with probability \(u_i\). Otherwise leave a blank. Then \(|h_i|\) is 1 or 0.

**Proposition.** At fixed \(u_i\) for each edge, the always-noisy design gives the largest expected optimal MSE, and the date-or-blank design the smallest, among independent symmetric reports. If every \(0<u_i<1\), the two extremes differ strictly whenever dates have positive value.

**Proof of the weak inequalities.** Fix all other reports. Write \(x=h_i\). By (1), \(H=H_0+xH_1\) is affine in \(x\) because \(N\) has zero diagonal. Let \(g\) be the best flow for \(x=0\). In circulation coordinates let \(U=C^\top H_0 C,\ W=C^\top H_1 C,\ y=C^\top H_1 g\). Relative to using \(g\), observing \(x\) saves \(x^2 y^\top(U+xW)^{-1}y\). The average loss of \(g\) is unchanged, since \(\mathbb E x=0\). Conditional on \(|x|\), average over the two equally likely signs. Diagonalizing \(U^{-1/2}WU^{-1/2}\) gives a sum
\[
 \sum_j \eta_j^2 \frac{t}{1-\lambda_j^2 t},\qquad
 t=x^2,\quad |\lambda_j|<1,
\]
where \(\eta\) represents \(U^{-1/2}y\) in that basis. Strict eigenvalue bounds follow from \(U\pm W\succ0\). The expression is convex in \(t\) and strictly convex unless \(WU^{-1}y=0\). Jensen's inequality gives the lower extreme of the gain, and the secant through 0 and 1 gives the upper. Replace each channel successively under independence. ∎


**Strictness.** Replace a selected channel \(i\) last. All other edges can now exhibit any chosen pattern of blanks and exact times with positive probability. It suffices to find a pattern with \(WU^{-1}y\ne0\). For adjacent circuit edges \(i,j\), write
\[
 W_{ij}=\tfrac14 M_{ij}(c_i c_j^\top+c_j c_i^\top).
\]
It is nonzero, is invertible on the span of \(c_i,c_j\) (including the collinear case), and \(\|W_{ij}\|<r\), since with just those two reports the restricted covariances are \(rI\pm W_{ij}\). The following patterns use \(U=rI\).

- Suppose some \(a_i\ne0\). Choose \(i\) maximizing \(\|a_i\|\) and an adjacent edge \(j\) on its circuit. Give \(j\) the only other nonblank report, of sign \(\epsilon\). Then \(W=\epsilon W_{ij}\) and \(y=a_i+\epsilon b_{ij}-W_{ij}a_j/r\). The part independent of the sign is nonzero by the strict norm bound. For at least one sign the resulting \(y\) is nonzero in the indicated span.
- If all \(a_i=0\) but some \(b_{ij}\ne0\) for two circuit edges, the same pattern gives \(y=\epsilon b_{ij}\) and suffices.
- Otherwise some \(b_{i\ell}\ne0\) pairs circuit edge \(i\) with bridge \(\ell\). For this bridge choose \(i\) maximizing \(\|b_{i\ell}\|\). Along the circuit choose adjacent edge \(j\). Give only \(\ell,j\) nonblank reports, both positive. All matrices \(W_{k\ell}\) vanish because \(c_\ell=0\). Then \(W=W_{ij}\) and \(y=b_{i\ell}-W_{ij}b_{j\ell}/r\) is again nonzero in the span. Subscripts of \(b\) can be interchanged here.

These cases exhaust (2). They give strict inequality on a positive-probability event at the last replacement, with weak inequalities at the earlier ones. ∎

This is a comparison of information for **one particular prediction problem**, under the constraint of equal posterior variance reduction. It is not a dominance order for arbitrary decision problems. For example, at wrong-date probability .25 the noisy channel's mutual information in bits is \(3\log_2(3)/4-1<.19\). A reveal-or-blank channel with equal mutual information thus dates fewer than 19% of records. Its benefit cannot exceed that of dating 19%, since any reader can discard some known dates. On the four-site triangle attached at the reference, \(s=1/8\), the latter gain is \(5035247/343750000\), below \(5/256\) with noisy dates, while revealing a quarter of the dates gives \(67/3344>5/256\). [Exact checks](../../results/ages/tags_exact.csv) and [the effect of repeated records](channels.md).
