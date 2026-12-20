# First contact between independent assemblies

[Question](../../research/design/G-contact.md) · [Assembly law, timing and notation](assembly.md)

Take the matched service of G1 at \(\rho>1,\Lambda>0\), with its one-round marks and optional circuits. An origin is the **first child with both circuits along an uninterrupted chain of complete carriers**, as in G1. Distinct origins can share an earlier unequipped ancestor. A public read here means only that the current reader and previous writer at the same position both have complete circuits and have different origin labels. It says nothing yet about whether the information helps the reader.

Extend G1 by drawing the reading offset on **acquisition** from a fixed probability vector \(\theta=(\theta_1,\ldots,\theta_d)\), keeping writer offsets independent uniform. No learning from previous contacts is built into this distribution. In the proof of [assembly](assembly.md), reading offsets among R-only controllers now have limiting proportions \(\theta\), and the ordered pair at an origin consists of a uniform writer and an independent \(\theta\)-reader. The probability of matching therefore remains \(1/d\), and the law of arrival times, entry types, survival and unlabelled martingale amplitudes for matched origins is unchanged. Their matching offsets are independent with law \(\theta\), also independent of these unlabelled quantities. Uniformity of the **matching** offsets was used only for the final one-offset probability there. For general \(\theta\) that probability given at least one establishment is \(\sum_k(e^{\Lambda\theta_k}-1)/(e^\Lambda-1)\).

## A conditional Poisson law on a new scale

Let \(H=\sqrt K\) and take any sequence with fractional parts
\(\{\log_\rho H\}\to\phi\in[0,1]\). Write \(n_K=\lfloor\log_\rho H\rfloor\). The comparison process has a finite random list of surviving complete origins. Use its weights \(D_i>0\), matching offsets \(s_i\) and total \(D=\sum_i D_i\) from the G1 result. When the list is empty \(D=0\). Define
\[
 r_*=\lambda(\pi_0 r_0+\pi_1 r_1),\qquad
 B_*=(\rho-r_*)(1-r_*),\qquad
 y_{ij}=D_i \rho^{j-\phi}.
\]
Here \(\pi\) is the unit-mass left Perron vector. The symbols \(r_0,r_1\) are the two probabilities of at least one viable ticket. In particular \(B_*>0\), even when \(\lambda=1\), because each old position can lose all tickets.

**Claim.** On any finite window of integer j, the complete census indexed by origin at round \(n_K+j\), divided by H, converges jointly in law to \(y_{ij}\pi\) by blank and matching mark. The number of nonmatching valid marks in that census is negligible on the H scale. Conditional on the limiting list and weights, counts of public reads in the limiting process are independent Poisson across rounds and ordered pairs. For a mark left by origin k at round \(n_K+j\) and read by a child of origin i at round \(n_K+j+1\), \(i\ne k\), the limiting mean is
\[
 B_*\,y_{ij} y_{kj}.
 \tag{1}
\]
The statement includes convergence of the cumulative number of reads from the beginning **through** any one of these observation rounds. Thus the limiting mean through round \(n_K+j\), for this ordered pair, is
\[
 L_{ik}(j)=\frac{B_*}{\rho^2-1}\,\rho^{2(j-\phi)}D_iD_k .
 \tag{2}
\]
At \(D=0\) there are no such reads. The statements are mixture laws. Conditioning on the future outcomes of the original finite process can change contact probabilities. We condition on the early comparison variables in the limit only.

### Entering the window

The coupling below the square-root scale intentionally avoided pooled hits on informative sites. It cannot be extended unchanged through this window. First stop at \(n_K-L\), where L is a large integer independent of K, and retain only to a fixed finite arrival round T in the comparison. Use a provisional envelope \(J_t\le A_0\rho^t\) before this cut, where \(A_0\) is a large constant. Also stop at \(W_t+R_t>A_1 H\) for a second large constant \(A_1\). Suppress losses by J parents provisionally. As before, impose the high-probability bare ticket bound. Up to these stops the scaled bookkeeping inequality (4) of [G1](assembly.md) still holds with the uniform small correction \(O_{A_0,A_1}(K^{-1/2})\) or smaller. In particular

* single-circuit excess has probability at most \(C/A_1\) by a union bound over the geometrically decaying expectations,
* omitted arrivals after T have probability at most \(C r^T\) with \(r<1\),
* for each fixed L, on paths reaching the cut without an earlier stop the bare fraction and the single-circuit counts in H units vanish in probability. That is, \(U/K,W/H,R/H\to0\) on these paths.

For the following bounds take K to infinity before varying the constants. The total probability of a loss on a descendant of J up to the cut is bounded by \(C A_0\rho^{-L}\) by summing the envelope times \(1/H\). The chance of an informative pooled hit for such a descendant is bounded by
\[
 \frac C K \sum_{t<n_K-L} A_0\rho^t(A_0\rho^t+A_1 H)
 \le C(A_0^2\rho^{-2M}+A_0 A_1\rho^{-L}).
\]
Newly complete arrivals have bounded total expected count up to the stops, so their analogous probability vanishes for fixed constants. The envelope can only be crossed on a coupled path if the ideal process crosses it. Its total divided by \(\rho^t\) has an almost surely finite supremum by the G1 result. Thus we can choose \(A_0,A_1,T\) large, then L large, to make the probability of any discrepancy before the cut arbitrarily small. A failure probability for finitely many early arrival couplings also vanishes as K grows.

On this comparison the complete census divided by H at the cut converges to the stated origin weights at \(j=-L\). Doomed origins have disappeared with probability tending to one. Use the unconditioned approximating list and stop only for the error estimates. In particular the comparison is not a conceptual selection of a population that “will survive”. For a formal joint construction one can continue the independent branching trees after the cut with fresh draws separate from the finite dynamics. Their martingale limits are approximated by the projections at the cut in probability. Nothing in the next-window dynamics is conditioned on later finite-system draws.

### Inside the window

For fixed L and any fixed number of rounds after the cut, total complete counts are \(O_p(H)\). Bare and single stocks initially are \(o_p(K)\) and \(o_p(H)\) respectively. They stay so by the one-step bounds, even with J losses restored. The latter losses occur \(O_p(1)\) times per step, and the number of new origins has probability tending to zero by the acquisition rates. The total active fraction is \(o_p(1)\), so the number of free places after reservations divided by K tends to one and all tickets are seated with probability tending to one. A finite number of exceptional pooled marks in a step and circuit losses can only give \(o_p(H)\) perturbations of the complete census through a fixed window. To see tightness of the exceptional count use the \(O_p(H)\) proposals and \(O_p(H)\) marked destinations with the first factorial moment below. The conditional variances of the offspring totals before routing are \(O_p(H)\). Thus the population on the H scale advances by the mean matrix M of G1, multiplying the limiting mass in each established origin by \(\rho\).

At a step starting with masses \(y_{ij}\), count pooled complete tickets by source origin i, writing the totals as \(a_i\). Count unreserved positions bearing new marks left by complete origin k as \(b_k\). The limits of \(a_i/H\) and \(b_k/H\) are respectively \((\rho-r_*) y_{ij}\) and \((1-r_*) y_{kj}\), by the same conditional laws of large numbers. Circuit loss can be drawn at the ticket stage, independently of routing. It affects the child identity but not the old writer's mark at a position. Conditional on these margins and on the free count F, any given finite array of cell counts \(X_{ik}\) in a uniform matching has joint falling-factorial moments
\[
 E\left[\prod_{i,k}(X_{ik})_{m_{ik}}\ \middle|\ \text{margins}\right]
 =\frac{\prod_i(a_i)_{\sum_k m_{ik}}\ \prod_k(b_k)_{\sum_i m_{ik}}}
             {(F)_{\sum_{i,k}m_{ik}}}.
\]
Count ordered tuples of disjoint tickets and destinations. The probability of each specified collection of distinct assignments is the reciprocal denominator. This identity also allows other ticket categories and unused free positions. The displayed moments converge to those of independent Poisson variables with rates (1), since \(F/H^2\to1\). For deterministic converging margins all orders have this convergence and the limit is moment-determinate. The same conditional limit holds in probability on bounded converging margin sequences. It applies successively across finitely many steps because each new set of margins on this scale depends only on the leading census, whose transition is deterministic in the limit. The number of origins can be truncated with arbitrarily small error. A public read can change the descendants of the actual reader, but these changes do not enter any of the limiting margins for a **fixed** time window.

The buffer argument justifies making this convergence joint with the limiting list. For clarity, for each fixed L one may extend every failed coupling by initializing an auxiliary window with integer approximations to its ideal masses at the cut, all other positions empty. On paths without failure use the actual census. Both satisfy the scaled initial conditions in probability, and the discrepancy probability from the original path is bounded by the preceding errors. Send those errors to zero by enlarging the buffer after the finite-window limit. There are no earlier public reads on a successful coupling, and in the ideal law the omitted sum of (1) before the buffer vanishes as L grows for each finite list. Summing the geometric series now yields (2).

## Two stopping conventions

Conditional on the comparison list, the probability of no public read through \(n_K+j\) tends in the mixture description to \(\exp(-\sum_{i\ne k}L_{ik}(j))\). Restrict the sum to \(s_i=s_k\) for no compatible public read. A positive limit of the no-contact probability as j increases reflects the chance of zero or one established origin, or no pair sharing a sign in the restricted version. This order of limits does not cover new origins generated over a very long subsequent history at high density.

Instead let \(\tau^z_K\) denote the first census containing \(\lceil zH\rceil\) complete controllers, \(z>0\). The limiting chance of ever reaching this census is \(1-e^{-\Lambda}\), and on \(D>0\) the limiting offset of this first round from \(n_K\) is
\[
 j_z=\left\lceil\phi+\log_\rho(z/D)\right\rceil .
\]
Indeed a hit this early before the window becomes negligible as the buffer is enlarged, by the coupled geometric envelope. For bounded j the event is decided by the limiting positive masses except on exact equality, which has probability zero by the positive non-atom result. The late tail on \(D>0\) vanishes upon increasing the endpoint j. The G1 eventual probability, an upper bound by inclusion of thresholds, excludes additional late hits of nonvanishing probability. Cumulative counts **including reads made by the hitting census** therefore have the same conditional Poisson law (2) with \(j=j_z\), on the event of reaching the threshold. The conditional mean is proportional to the square of the actual rescaled hitting size \(D\rho^{j_z-\phi}\in[z,\rho z)\). Replacing this random size by z can bias the result even at arbitrarily large K. No post-read ticket or later history is used to decide this census event.

## Reading helps or hurts

Use one extra independent blank at each public read, leaving the original trajectory unchanged. For that encounter only, compare thermal work under the real and alternative input with the same contact and bath draw. With probability R the working group is reset. If it resets, the final thermal state cancels in the difference. Let \(B\) denote the work difference in units of one activation. Conditional on the two offsets, define
\[
 m_{ik}=\begin{cases}p&s_i=s_k,\\(1-p)/(d-1)&s_i\ne s_k.\end{cases}
\]
Then
\[
 \Pr(B=+1)=R m_{ik}(1-q),\qquad
 \Pr(B=-1)=R(1-m_{ik})q,\qquad E B=R(m_{ik}-q).
 \tag{3}
\]
The alternative high event is independent of the actual one since the blank is independent uniform even given the fresh input. The marks and current readers are fixed before the fresh increments are drawn. Across finitely many observation rounds, marking each rare contact by this outcome gives independent thinnings of (1) conditional on the limiting labels. To check the conditioning in this statement, generate the outcomes when that census reads. The resulting bounded number of altered offspring contributions does not change the conditional limit at later rounds, as in the window proof. Independence conditional on **all realized future finite counts** is not assumed.

Use \(W\) here for the sum of B over the public contacts through either cutoff and \(M_*=\sum_{i\ne k}L_{ik}\), with the appropriate argument j in (2). Conditional on D and the individual origin weights but **without** observing their offsets, the limiting expected gain is
\[
 E[W\mid(D_i)_i]
 =R(p-q)\,\frac{d\sum_s\theta_s^2-1}{d-1}\,M_* .
 \tag{4}
\]
Zeros for histories without contact are included. The identity follows by averaging \(m_{ik}\) over two independent \(\theta\)-draws. It also holds conditional on just the unmarked contact graph, replacing \(M_*\) by the realized contact count. At a general fixed deadline (4) describes the limiting distribution's expectation, not an exchange of expectation and weak limit for all possible large finite paths.

For uniform \(\theta\) this mean is exactly zero. There is a nonzero **between-history** term in the variance even when the mean is zero:
\[
 \operatorname{Var}(W\mid(D_i)_i)
 =2 R q(1-q) M_*
 +\frac{R^2(p-q)^2}{d-1}
     \sum_{i<k}(L_{ik}+L_{ki})^2 .
 \tag{5}
\]
Given labels, a compound Poisson sum has variance equal to the rate times the raw second moment of its mark. The first term averages this conditional variance, since \(E m_{ik}=q\). For the conditional means, the normalized offset score \((m_{ik}-q)/(p-q)\) takes values \(1,-1/(d-1)\), with variance \(1/(d-1)\). Different unordered edges have uncorrelated scores even when they share a vertex. Conditional on its label, the other independently uniform label gives zero expected score. Both directions of the same edge share a score, yielding the square in (5). Redrawing the offsets at every contact would lose this variance.

The same unlabelled emergence law can thus coexist with zero or positive expected use of others' marks by changing **only the distribution of a circuit setting at assembly**. In the positive case the preference is supplied by the physical architecture and there is no copying from a public mark to a circuit choice. No controller in either scenario needs to recognize a counterpart, reason about conventions or choose a shared sign. Conversely, actual helpful transfers in the uniform scenario do not imply a positive average effect across histories. These are one-use work comparisons. Replacing every transferred mark for the entire future changes the process and requires a separate intervention.
