# Assembly during a finite opportunity

[Design](../../research/design/G-assembly.md) · [Physical operation](conventions.md) · [Previous critical problem](joint-limit.md)

This model asks how a previously absent pair of capacities could become common among active components. It stipulates a repertoire of possible circuits, blank external supply, a copying service and rules for adding or losing a circuit. All conclusions are conditional on those choices. In particular, a probability of activating a circuit cannot be inferred from an extraterrestrial sample here. We distinguish reaching a diverging but small occupied count from maintaining a macroscopic state and from actually reading a mark left by another origin.

## The mechanism

Use K sites, one-round marks, additive inputs on d symbols with independent increments, and the [thermal operation](conventions.md). Take \(q=1/d\), increment persistence \(q<p<1\), thermal high mass \(q<x<1\), partial reset \(0<R\le1\), local priority \(0\le\lambda\le1\). An occupied site can be bare (U), a writer only (W), a reader only (R-type) or equipped with both (J). A circuit is either absent or has one of d offsets. Only controllers with a writing circuit leave a valid mark. It is left whether or not the writer has offspring. In all other cases the next mark is blank, meaning an independent uniform symbol with no flag for the next reader.

Without a reading circuit an activation issues exactly one attempt, funded by the same external unit as before. With that circuit it makes zero, one or two attempts with probabilities \(R(1-m)x,\,1-R[(1-m)x+m(1-x)],\,Rm(1-x)\), respectively. Here m is q on a blank, p on a match of the reader to a valid mark, and \((1-p)/(d-1)\) on any other valid mark. The current writing offset does not have to agree with the current reader. The rule is still physically interpretable when one circuit is missing. A read-only operation discards the transformed output mark to the environment. A write-only operation stores the permuted fresh input without trying to use the separate working symbol.

Each attempt succeeds independently with probability \(\gamma\in(0,1)\) for a nonwriter or \(g=\gamma(1-\zeta)>0\) for a writer, \(0\le\zeta<1\). The optional penalty is **delivery reliability**, not a derived thermodynamic bound on recording. Reserve one place at the same site with probability \(\lambda\) if there is any viable ticket. Uniformly match pooled tickets without replacement to all remaining available places, dropping only any excess. This includes the possibility of pooled return to the same site. In particular early success is helped by assuming this coordination service. The separate case of collisions is not part of this theorem.

After seating, copy circuits to each child independently. Retained offsets are exact copies. Each newly acquired circuit takes an independent uniform offset, even if two circuits are acquired in one operation. Let
\[
 \theta_w=u/\sqrt K,\quad \theta_r=v/\sqrt K,\quad
 \pi_K=(\beta uv+\ell)/K .
\]
A child of U acquires only writing with probability \(\theta_w(1-\theta_r)\), only reading with probability \(\theta_r(1-\theta_w)\), both with probability \(\pi_K\) and otherwise neither. The case \(\beta=1,\ell=0\) is independent acquisition. Forbidding simultaneous acquisition returns its probability to the bare case. A linked acquisition event contributes \(\ell/K\), still with independent offsets. All parameters are nonnegative fixed constants with probabilities valid for large K. A missing single circuit is acquired with the corresponding \(\theta\). An existing circuit is lost with probability \(\omega/\sqrt K\), independently by circuit and of additions. If retained it cannot change offset. These rules are intended to define an asymptotic experiment, not a physical dependence of invention on capacity. At ordinary finite K each test fixes its own per-copy probabilities.

As a one-use intervention only, retain the mark seen by a newly complete child of a W-only parent taking its **reserved** seat with probability \(\chi\in[0,1]\). Otherwise replace it by a blank. The baseline has \(\chi=1\). The intervention does not erase any subsequent mark, and does not change whether the child is placed. We do not interpret it as a choice by a controller.

Initially K sites have bare controllers, all marks are blank and there are no external arrivals thereafter. Let \(J_i\) count all complete pairs (both circuits) in census i, regardless of their offsets. An **origin** is a transition from U, W or R-type to J in a single child. Two children of the same parent can be distinct origins. A pair descended without interruption from a J inherits its origin. If a circuit is lost, reacquiring a complete pair initiates a fresh label. Thus distinct origins need not have independent remote ancestry.

## A single complete origin in the dilute regime

Use subscripts 0 and 1 for an incoming blank and a useful mark left by a writer with the retained reading offset. The high probabilities are \(m_0=q,\ m_1=p\). For a J on input s define
\[
 a_s=g[1+R(m_s-x)],\qquad t_s=g^2 R m_s(1-x),\qquad r_s=a_s-t_s .
\]
Here \(t_s\) is the probability of two viable tickets and \(r_s\) of at least one. A complete pair with **matching offsets** that seats all its descendants on blanks except for explicit local reservations has two-type mean offspring matrix, with parent rows and child columns,
\[
 M=\begin{pmatrix}
 a_0-\lambda r_0&\lambda r_0\\
 a_1-\lambda r_1&\lambda r_1
 \end{pmatrix}.
\]
The joint offspring generating functions are
\[
 f_s(z_0,z_1)=1-r_s+(r_s-t_s)(\lambda z_1+(1-\lambda)z_0)
 +t_s z_0(\lambda z_1+(1-\lambda)z_0).
\]
A mismatched pair, with its own returned mark, sees a high probability below q instead of p. Both its mean counts are then at most \(a_0<1\). For matching pairs let \(\rho\) be the Perron root of M. If \(\lambda>0\) the matrix is positive even at \(\lambda=1\). If \(\lambda=0\) the growth rate is \(a_0<1\).

For matched pairs the probabilities \(s_0,s_1\) of indefinite continuation in this comparison process can be written without a matrix iteration. Set
\[
 z=\frac{[r_0(1-\lambda+\lambda t_1)-(1-\lambda r_1)(1-t_0)]_+}
              {(1-\lambda r_1)t_0+r_0\lambda t_1},\qquad
 s_0=\frac{r_0 z}{1-t_0+t_0 z},\qquad
 s_1=r_1 z+t_1s_0(1-z).
 \tag{1}
\]
Indeed the survival equations require \(z=\lambda s_1+(1-\lambda)s_0\) and \(s_i=r_i z+t_i s_0(1-z)\). A positive root must be the one displayed. The numerator before truncation equals \(-\det(I-M)\), and subtracting the denominator gives \(r_0(1-\lambda)-(1-\lambda r_1)<0\). The smaller eigenvalue is below one because it is at most \(M_{00}<1\). Hence the positive solution exists exactly for \(\rho>1\) and is in the unit square. The extinction vector is the smallest generating-function fixed point, by iteration from zero. This proves (1), including critical extinction. These are branching-process probabilities. No finite-capacity system survives forever here.

## Reaching a small growing count

Take \(m_K=\lceil K^\xi\rceil,\ 0<\xi<1/2\), and \(\tau_K=\inf\{i:J_i\ge m_K\}\), with infinity allowed. Define
\[
 A=\gamma[1+R(q-x)]<1,\qquad C=\frac{\gamma}{1-\gamma}.
\]
**Claim.** With the matched service and the assumptions above,
\[
 \lim_{K\to\infty}\Pr(\tau_K<\infty)=1-e^{-\Lambda},
\qquad
 \Lambda=\frac{C}{d}\left[
   (\beta uv+\ell)s_0+
   uv\,\frac{A}{1-A}s_0+
   uv\,\frac{g}{1-g}\{(1-\lambda\chi)s_0+\lambda\chi s_1\}\right].
 \tag{2}
\]
The three terms are simultaneous, reader-first and writer-first. No change to the subsequent growth law is made by the one-use filter \(\chi\). The established origins in the limiting comparison are independent Poisson counts by route, first mark and offset. Their trail through the finite system is specified below. For \(\rho>1\) the same limiting probability holds by round \(\lfloor L\log K\rfloor\) for any \(L>\xi/\log\rho\). If \(\rho\le1\) the right side is zero. The result for the infinite horizon requires a separate tail argument, given below. Even on the event of reaching this threshold, eventual extinction at each fixed K has probability one.

### Arrival process

Call the numbers of U, W and R-only controllers at round j \(U_j,W_j,R_j\), respectively. For each fixed number of rounds their census, in probability, has the following limiting components:
\[
 \frac{U_j}K\to b_j=\gamma^j,\qquad
 \frac{W_j}{\sqrt K}\to w_j,\qquad
 \frac{R_j}{\sqrt K}\to e_j,
\]
where \(w_0=e_0=0\) and
\[
 w_{j+1}=g w_j+u\gamma b_j,\qquad e_{j+1}=A e_j+v\gamma b_j .
\]
For a child entering at \(j+1\), the limiting means of new J counts before selection on offsets are
\[
 \lambda_{j+1}^{\rm simultaneous}=(\beta uv+\ell)\gamma b_j,\quad
 \lambda_{j+1}^{\rm reader}=u A e_j,\quad
 \lambda_{j+1}^{\rm writer}=v g w_j .
 \tag{3}
\]
Split each by the independent ordered pair of offsets, uniform over \(d^2\) choices. The first two routes enter on blanks. A fraction \(\lambda\chi\) of writer-first arrivals enter with the old writer's mark, the rest on blanks. All resulting counts converge jointly to independent Poisson variables, independently between arrival rounds and independently of the draws governing the descendants of earlier complete origins.

To see this, induct on fixed j with \(J_j\) tight. Initially this holds. With high probability all viable tickets are seated. Bare operations alone have expected number at most \(\gamma K\), and other sources contribute \(O_p(\sqrt K)\). A positive fraction of positions stay unreserved. The bare count therefore has the asserted limit by the law of large numbers and the vanishing change probabilities. Among new single circuits arising from bare controllers, counts for each offset divided by \(\sqrt K\) converge to the corresponding uniform share, by conditional means and binomial variances. With an R-only parent a reserved child sees a blank. In the pool, only \(O_p(\sqrt K)\) of the free positions can have an informative new mark. Of \(O_p(\sqrt K)\) placed R-only children the number reaching such a mark is tight, by the uniform matching and bounded conditional expectation on truncated high-probability sets. Exceptional reserved switches from W or J to R-only are also tight. Thus \(o_p(\sqrt K)\) readers of this group see an informative mark. The single-circuit recursions follow with the same uniform shares by offset. The \(O(K^{-1/2})\) loss rates have no effect at this order.

Conditional on ticket numbers, reservation identity, initial offsets and placement, acquisition is independent per seated child. The number of opportunities for each category divided by its scale converges to a constant, also after splitting off the reserved W-only children. The product of the small probabilities and these opportunities tends to (3) with the indicated marks, and the sum of their squared event probabilities tends to zero. Equivalently expand the product of the conditional generating functions about one. The limiting Poisson law is constant given the previous history, establishing the independent increments. Inherited offsets among each single-circuit stock already have uniform limiting shares, which gives the uniform ordered pairs. A newly complete pooled child reaches an informative position with probability tending to zero. Existing J controllers have independently generated tickets and reservation indicators. With high probability they transmit unchanged and receive only their own explicit reserved marks or blanks. This proves the finite-time assertion, including tightness at the next round.

Summing (3) over all rounds gives finite Poisson means \(C(\beta uv+\ell), Cuv A/(1-A), Cuv g/(1-g)\). Only one pair in d matches. Thinning by (1) gives (2) as the probability of at least one unbounded family in the comparison. The number of complete pairs ever born and the number contributing to growth are different random variables. The Poisson calculation concerns **originating transitions**, excluding ordinary copies of J.

### Why a finite-time approximation controls an eventual hit

Here are details of the coupling and the tail at the end of the opportunity. Fix \(0<\epsilon<1/2-\xi\). Stop upon reaching \(m_K\), exceeding \(K^{1/2+\epsilon}\) single-circuit controllers, or completing \(\lfloor L\log K\rfloor\) rounds. Before these stops we may provisionally suppress losses by J parents. At most \(2m_K\) such children per round can incur loss, so the probability of a changed history is \(O((\log K)m_K/\sqrt K)=o(1)\).

On the stopped range, with probability \(1-O(e^{-cK})\) per step the bare controllers leave at most \((1+\gamma)K/2\) tickets. The other controllers contribute \(o(K)\) even at maximum output, so all tickets are seated and at least \(cK\) seats are available to the pool. For an individual pooled child, even after fixing its copied circuits, the chance of landing on a new informative mark is bounded by \(C K^{-1/2+\epsilon}\). This bound conditions on source tickets and reservations and uses uniform matching, not independence of destinations. Provisionally kill the bookkeeping variables on failure of the ticket bound. The total probability of this extra stop by the time cap tends to zero.

Let \(B_j\) count R-only controllers on informative marks, and consider the scaled vector
\[
 X_j=(U_j/K,\ W_j/\sqrt K,\ B_j/\sqrt K,\ R_j/\sqrt K)^\top .
\]
Set this vector to zero after stopping. From a live state bound the next expected vector **before** checking the J and single-circuit stops again. The bound is
\[
 E[X'_{\rm pre}\mid\text{current}]\ \le\
 \left[
 \begin{pmatrix}
 \gamma &0&0&0\\
 u\gamma&g&0&0\\
 0&0&0&0\\
 v\gamma&0&2&A
 \end{pmatrix}
 +o(1)\,\mathbf1\mathbf1^\top
 \right] X_j .
 \tag{4}
\]
The small positive correction is uniform. Specifically, a single-circuit parent must lose that circuit to become bare and must both lose and gain to switch to the other single type. Contributions of these switches are \(O(K^{-1})\) per child, and J cannot contribute to any of the four counts under the provisional rule. The total viable R-only output is bounded in mean by \(A R_j+2 B_j\). To put an R-only child on a valid mark requires a pooled hit as above, or a switch from W at a reservation. The expected number of pooled R-only children is at most a constant times \(U_j/\sqrt K+R_j+W_j/K\), so even the third row tends to zero. The good ticket event can be imposed with an indicator, dropping the complementary nonnegative contributions.

The matrix at zero correction is triangular with diagonal strictly below one. A fixed sufficiently small positive perturbation also has spectral radius below one. By its geometric power bound, \(E\|X_{j,\rm pre}\|\le C r^j\) for some \(r<1\) independent of K (increase C if needed). Killing earlier only reduces this bound. Consequently

* the probability of leaving by the single-circuit stop by the time cap is \(O(K^{-\epsilon})\), by summing Markov bounds over all j,
* the expected number of origins born from round T onward up to the stop, including its last step, is at most \(C r^{T-1}\) by the acquisition probabilities,
* for \(L>1/|\log r|\), on paths not yet stopped the probability that any bare or single-circuit controller remains at the cap is bounded by \(C K r^{\lfloor L\log K\rfloor}=o(1)\).

For existing complete families the probability of any informative pooled hit before stopping is at most \(C (\log K)m_K K^{-1/2+\epsilon}=o(1)\). The same holds for newly originating children using their bounded total expected number. There is therefore a coupling to the comparison with all offspring of J receiving their retained marks or blanks until the first stop. Their offspring counts and reservation draws may be taken from independent branching trees indexed by origin. To justify coupling the arrivals as well, first restrict their births to a fixed number T of rounds. The joint finite-time convergence proved above for the discrete arrival counts, labels and descendant counts through T is in total variation on a countable state space (fixing a deterministic order within each category). From T forward use fresh independent trees and the pooled-hit bound. The probability of later origins, including those in the ideal process, tends to zero uniformly as T grows. This proves a stopped coupling with discrepancy probability tending to zero, without requiring independence of the entire finite histories.

In the limiting immigration and branching process there are almost surely only finitely many origins. On the event of no unbounded family they all disappear at finite rounds, and their total counts have finite pathwise maximum, even at \(\rho=1\). Thus with probability tending to one on that event no threshold is crossed and no J remains at the time cap. The bookkeeping bound then leaves no controller of **any** kind for a sufficiently large L, ruling out unaccounted late hits when losses are restored. On the complementary event, the growth result below gives threshold crossing by \(L\log K\) for any \(L>\xi/\log\rho\). We can use a larger L for the upper bound and any such smaller L for the lower bound. This proves (2) including the eventual statement. Extinction at each fixed K follows from the uniform per-round probability at least \((1-\gamma)^{2K}\) that all attempts fail.

## When and in whose descendants

Suppose \(\rho>1\). Choose a positive left Perron row \(\pi\) of M with \(\pi\mathbf1=1\), and right column h with \(\pi h=1\). For one matched origin in type i, let \(Z_k\) be its two-type descendant row at age k in the comparison. Then
\[
 \rho^{-k}Z_k\longrightarrow H_i\pi\quad\text{almost surely and in }L^2,\qquad
 E H_i=h_i,\quad \Pr(H_i>0)=s_i.
\]
Indeed \(\rho^{-k}Z_k h\) is a nonnegative martingale whose increments have second moments bounded by \(C\rho^{-k}\), since each parent's bounded output is independent and expected total counts are \(O(\rho^k)\). The recursion for the row orthogonal to h has a linear factor strictly smaller than one after scaling, and each scaled innovation has expected squared norm \(O(\rho^{-k})\). Summing the geometric convolution gives convergence to zero in mean square and almost surely by summability. Finally the zero probabilities for \(H_i\) solve the generating function equations by branching. They cannot both equal one since the means are positive, so (1) gives the asserted probabilities.

There is no atom at any positive value of \(H_i\). To check this, condition on the first k rounds. The limit is a scaled sum of independent limits from the current parents. On a nonzero population that eventually survives, its count tends to infinity by the proved convergence and equivalence with \(H_i>0\). On paths dying out it eventually vanishes. Each type's limit has finite positive variance because it is zero and positive with nonzero probability. For a large count of a given type the maximum point mass of its independent sum tends to zero by the central limit theorem and continuity of the normal distribution function. Adding the other independent summands cannot increase the maximum point mass. Apply this bound for the most numerous type and take expectations, using zero probability of a positive limit when already extinct.

For each matched origin k arriving at round \(j_k\), with initial type \(i_k\), assign independent contributions
\(D_k=\rho^{-j_k} H_{i_k}^{(k)}\).
Let \(D=\sum_k D_k\), zero for an empty list. Mismatched pairs have finite families almost surely and vanish in this scaling. The normalized total count at round t in the comparison tends almost surely to D, which has no atom off zero and \(\Pr(D=0)=e^{-\Lambda}\). This gives a calendar-time statement with a non-negligible rounding effect. Put
\(a_K=\log_\rho m_K\). Along any subsequence with \(a_K-\lfloor a_K\rfloor\to\theta\in[0,1]\), for each integer j,
\[
 \Pr\{\tau_K\le\lfloor a_K\rfloor+j\}\to\Pr\{D\ge \rho^{\theta-j}\}.
 \tag{5}
\]
To prove it the maximum total through round t divided by \(\rho^t\) also tends to D. A fixed finite initial segment contributes zero in the limit, and eventually all counts lie between \((D\pm\epsilon)\rho^i\) at round i. The last round supplies the lower bound and geometric growth supplies the upper. The coupling through the first hit gives (5), and gives the time cap used above. This need not converge to a single smooth distribution under real-valued centering.

At a hit the normalized contributions of the origins converge, conditional on a hit, to \(D_k/D\) on \(D>0\), with the corresponding offsets. This follows from convergence for each of the finitely many comparison families, divergence of the hitting round there, and coupling truncated first at a late fixed last arrival time. In fact the origin labels still present at this hit agree with the surviving ones with probability tending to one. Doomed families have finite extinction times. The same statements hold if only matching pairs count toward the threshold, since by this time all surviving complete families are matched with high probability. In particular for \(\Lambda>0\), conditional on a hit, the limiting probabilities are

| Property of complete pairs at first hit | Probability |
|---|---|
| One originating child only | \(\Lambda/(\exp(\Lambda)-1)\) |
| One shared offset value | \(d(\exp(\Lambda/d)-1)/(\exp(\Lambda)-1)\) |

Indeed the Poisson counts of established origins for the d matching offsets are independent with means \(\Lambda/d\). Agreement and descent therefore need not be equivalent. **Yet on this scale the probability that any J has consumed a valid mark from a different complete origin before the hit tends to zero.** The only valid marks available to J on the coupling event arise at explicit reservations. They are from the same J parent, or from a single writer at the instant the pair is first equipped. Thus even apparent agreement among several successful origins, here, cannot demonstrate public exchange. The argument does not rule it out at a larger scale.

For later numerical work a transform version is useful. For \(t\ge0\), let \(\psi_i(t)=E\exp(-t H_i)\). Then \(\psi_i(t)=f_i(\psi_0(t/\rho),\psi_1(t/\rho))\) with \(\psi_i'(0)=-h_i\). For the independent arrival means \(\nu_{ji}\) in (3) after thinning to matches and mark type i but **before** thinning on survival,
\[
 E[e^{-t D}]=\exp\left[\sum_{j\ge1,i=0,1}\nu_{ji}
                 \big(\psi_i(t \rho^{-j})-1\big)\right].
\]
This representation records the weight of early and late origins. Arrival means alone suffice for the two discrete origin properties above, but not for the share of activity each origin supplies.
