# When erasure and finite size act together

[Fixed-error absorption](offer-time.md) · [Slow deterministic signs](slow.md) · [Global score](offers.md) · [Research question](../../research/design/F-slow.md)

This note gives a proposed mathematical derivation for review. The limiting equation is a symmetric two-type stochastic competition model with exchange. Related equations predate this study ([comparison](../../literature/notes/conventions.md)). Here the exchange and interaction parameters are derived from two independently copied settings and a third coordinate left at a physical location. The result is about the stipulated process with independent offers. No exchange between planets is assumed.

## The joint limit

Let K tend to infinity, \(H=\sqrt K\), and follow \(\lambda=\lambda_b(\mu)\) with
\[
 \mu\sqrt H\longrightarrow h\in(0,\infty).
\]
Set \(d=9785461426875/984178734662,\ \eta=d h^2\). Use the constants of [the deterministic reduction](slow.md) and put
\[
 a_*=C_0(1/2-\alpha)>0,\qquad b_*=C_0(1/2+\alpha),\qquad
 \sigma_0^2=\lim_{\mu\downarrow0}\sigma^2(\mu).
\]
In the F1 family \(a_*\simeq .02397,\ b_*\simeq .20380,\ \sigma_0^2\simeq .31487\). The variance is computed per type, before averaging over the dilute mixture. Denote by \(Z_j\) the column of 12 counts. On time \(t=j/H\), write
\(X^K(t)=Z_{\lfloor tH\rfloor}/H\).
The limiting process is \(P\pi_++N\pi_-\), where the two nonnegative amplitudes satisfy
\[
\begin{aligned}
 dP&=\left[-a_* P^2-b_* PN+\tfrac\eta2(N-P)\right]dt+\sigma_0\sqrt P\,dB_+,\\
 dN&=\left[-a_* N^2-b_* PN+\tfrac\eta2(P-N)\right]dt+\sigma_0\sqrt N\,dB_- .
\end{aligned}\tag{1}
\]
The two Brownian drivers are independent. The origin absorbs. Single-type faces are not absorbing for positive \(\eta\).

We claim convergence in law of the linearly interpolated census on compact subintervals of \(0<t<\infty\). We also claim joint convergence of \(\tau/H\) to the hitting time T of the origin in (1), with convergence of every positive moment. The following three initializations are covered.

* **Finite scaled census.** If \(Z_0/H\to z_*\) in probability for fixed nonnegative \(z_*\), use \(P(0)=L_+(z_*), N(0)=L_-(z_*)\) of [the sign calculation](slow.md). Projection removes incompatible types in this limit. An initial boundary layer in the original census may persist for a few rounds.
* **Common.** All K positions start with both settings positive and no marks. Select the entrance of (1) satisfying, at small positive t,
  \[
     P(t)=1/(a_* t)+O_p(1),\qquad N(t)=\eta/(2 b_*)+o_p(1).
     \tag{2}
  \]
  Swapping signs interchanges P and N.
* **Fair.** All K positions have independent fair settings, independent between positions and no marks. Use the entrance
  \[
     P(t)=1/(C_0 t)+O_p(1),\qquad N(t)=1/(C_0 t)+O_p(1).
     \tag{3}
  \]
  The assertions of boundedness and convergence in probability in (2) and (3) apply also to the supremum of the respective errors on \([t,Lt]\) for each fixed \(1<L<\infty\). They specify probability laws, not deterministic solutions at positive time.

No claim about arbitrary dense mixtures is needed. The unequal singular initializations are important even though the dilute growth factor is exactly one for every K. Below, lower-case \(c,C\) stand for positive bounds that may change from line to line. They are uniform in the current census and large K but may depend on fixed bounds on h away from zero and infinity.

## A weighted estimate through the last few operations

Use \(z=Z/K,\ m=\mathbf1^\top Z,\ n=m/K\). Let \(A=\ell_e z,\ B=\ell_o z\) with the analytic functionals from [the two-mode calculation](slow.md) and write \(W=K e^{.23n} A\). In particular \(\ell_e=p/P_0\) from [the allocation inequalities](offers.md) with \(\theta=1\). Denote by \(m_\parallel\) the number of operations with matching settings. Then
\[
 W\asymp m_\parallel+\mu(m-m_\parallel).
 \tag{4}
\]
At zero error the weights of matched types are positive and those of unmatched types vanish. Analyticity gives the upper estimate. The strict Bernstein bound on the last difference in (2) of the allocation inequalities, after division by \(\mu\), supplies the lower estimate for the minimum weight \(p(-1,-1)\).

Let \(F_\mu\) be the fluid update on z. For \(V(z)=e^{.23 n}A\), we will use
\[
 V(F_\mu(z))-V(z)\le-c n V(z),\qquad
 E(W'-W\mid Z)\le-c\,mW/K+C W/K .
 \tag{5}
\]
For the first, strengthen (4) of the allocation inequalities at equality of the retention and its threshold. The gap there is bounded below by a positive multiple of \(50\mu+m_\parallel/m\) for \(m>0\). In the exact Bernstein computation set \(\theta=1\) and compare the scaled polynomial with the affine function
\[
 50\mu+\big[(1+x_+)Y+(1+x_-)(1-Y)\big]/2 .
\]
At degrees (8,10) all coefficients of the former are nonnegative, strictly positive wherever the corresponding coefficients of the latter are positive. The latter coefficients are the function values on the grid of Bernstein indices. The [rational check](../../experiments/offer_uniform.py) records [all 24 minima](../../results/offer_time/weighted_margin.csv) over positive denominators. Division by bounded positive factors, interpolation in R and mixtures conditional on mark agreement preserve a common lower bound. Resolving blanks into equal fractions also preserves \(m_\parallel/m\). The exponential step of the allocation proof now loses at least \(c n^2(\mu+m_\parallel/m)\), enough by (4).

To prove the second estimate, the \(O(m/K)\) error in the drift of W for fixed error is too large. Instead sum the expected contributions to \(W'\) from individual tentative children. Condition on a focal parent's ticket and reservation outcomes. Average a child's settings changes first. Its expected weight, before the exponential, is bounded by C for a matched parent and \(C\mu\) otherwise, **uniformly over the mark**. Neither routing nor coverage depends on those changes.

Let j be the number of pooled proposals and d the number of free positions after reservations. Conditional on all tentative outcomes, write U for coverage. With probability \(1-O(e^{-cK})\) even after fixing the focal outcomes, \(d\ge cK\), since each reservation probability is bounded away from one. Conditional on U the probability of winning for each proposal is \(U/j\), with the destination distributed as a uniform free position. For a reserved child omit \(U/j\) and use its known destination. Thus the factor to average is
\[
 e^{.23(K-d+U)/K}\quad\text{or}\quad
 (U/j)e^{.23(K-d+U)/K}.
\]
In the second case \(j\ge1\). For both expressions replacing U by \(j c(j/d)\), \(c(q)=(1-e^{-q})/q\), costs \(O(1/K)\) in expectation. Indeed the error in mean coverage is \(O(j/K)\), its variance is \(O(j)\), and the second derivatives on \([0,j]\) are \(O(K^{-2})\) and \(O(1/(jK)+K^{-2})\), respectively. These replacements depend smoothly on tentative totals divided by K, including at zero load. Multiplying by free mark fractions keeps first and second derivatives bounded on \(d\ge cK\).

Replacing all normalized tentative totals by their unconditional means therefore costs \(O(1/K)\) times the focal weight bound. Conditioning on one parent's outcomes shifts the means by \(O(1/K)\), and variances are \(O(m/K^2)\). The exceptional small-d event contributes exponentially little. The resulting sum over focal parents is exactly \(K V(F_\mu(z))\) with error \(O(W/K)\) by (4). This proves (5).

### Variance and a uniform bound on the time to zero

Let \(w=W>0\), and restrict now to \(w\le\epsilon H\) for a sufficiently small fixed \(\epsilon>0\). We have \(n\le C w/(\mu K)\le C\epsilon/\sqrt H\). Compare \(W'-w\) to the dilute increment
\[
 J=\ell_e\bigg(\sum_{\rm parents} C_i-Z\bigg)
\]
with the same reservation and copying draws as in [the fixed-error proof](offer-time.md). Here \(C_i\) refers to a fresh independent vector for each parent, with zero mark after pooling in the dilute law. Its centered scalar contribution has variance comparable to one for matched parents and to \(\mu\) for unmatched parents. Indeed the no-child event has uniformly positive probability. For an unmatched parent a child reaches a matched pair with probability of order \(\mu\), and otherwise its score is \(O(\mu)\). The probability of producing a ticket is bounded below. The fourth moments are bounded by the same respective orders. By independence,
\[
 E J=0,\qquad E J^2\asymp w,\qquad E J^4\le C(w+w^2).
 \tag{6}
\]

Assign independent continuous priorities and expose offers in priority order, so only later duplicates are rejected. Hits on previously active positions and duplicates have conditional probability at most \(Cn\) per offer, also conditional on ticket and reservation outcomes. Couple settings changes on the two sides. A hit costs at most C in weight for matched parents. For unmatched parents it costs \(C\mu\) plus C times an independent indicator of a switch to matching. For any fixed positive integer k the sum of absolute discrepancies due to routing has k-th moment at most
\(C_k[wn+(wn)^k]\).
To see this, expand the power by distinct offers. For each distinct offer even its first power has conditional expectation bounded by \(Cn\) times its parent's weight bound. The same controls powers through k up to constants by boundedness. Sum successively over ordered tuples, using at most two offers per parent. The exponential factors add an error bounded by \(Cn\) times w plus \(Cn\) times the sum of the tentative child weight bounds including the switch indicators (\(m'\le 2m\)). The same power bound follows. In particular
\[
 E|W'-w-J|^2/w\le C(n+wn^2)\le o(1)+C\epsilon^3.
\]
Choosing \(\epsilon\) sufficiently small gives
\[
 E(W'-w)^2\ge c w,\qquad E(W'-w)^4\le C(w+w^2).
 \tag{7}
\]
In the latter inequality use \((wn)^4\le C w^2\). This argument avoids dividing a crude count error by the smallest weight in the entire population.

Put \(w_*=\epsilon H\), and use the increasing concave function
\[
 f(w)=\sqrt{1+w}-1\quad (w\le w_*),\qquad
 f(w)=f(w_*)+f'(w_*)w_*^2(1/w_*-1/w)\quad (w>w_*).
\]
When \(w\le w_*\), restrict the second-order term in the tangent bound to
\(|W'-w|\le L(1+w)\) with L fixed and sufficiently large. By (7) the omitted second moment is at most \(Cw/L^2\). On the retained interval the magnitude of the negative second derivative is bounded below by \(c_L(1+w)^{-3/2}\) on both sides of the join. Thus (5) gives
\[
 E[f(W')-f(w)]\le Cw/(K\sqrt{1+w})-c w/(1+w)^{3/2}\le -c'/\sqrt H .
\]
The last step uses \(w\ge c\mu\ge c'/\sqrt H\) while nonempty. For \(w>w_*\), (5), \(m\ge c w\) and the tangent alone give the same negative bound. Since \(f(w)\le C\min(\sqrt w,\sqrt H)\), optional stopping first at bounded times gives
\[
 E_Z[\tau/H]\le C\min(1,\sqrt{W/H}).
 \tag{8}
\]
Consequently all positive moments of the scaled time are uniformly integrable by geometric tails in blocks of order H. In particular, incompatible remnants with very low score cannot keep the original process alive on the H scale with appreciable probability.

## From bounded scaled counts to two noisy amplitudes

Write \(Y^K=HA,\ D^K=HB,\ P^K=(Y^K+D^K)/2,\ N^K=(Y^K-D^K)/2\). These coordinates have the correct linear dynamics without a first-order tilt of the slow plane. The approximating P and N can be slightly negative, with negative parts at most \(C\mu m/H\), by the zero-error functionals. Put \(r=z-u_e A-u_o B\), using the analytic right vectors from [the two-mode calculation](slow.md).

On \(m\le R H\) with R fixed, the unweighted estimates of [the fixed-error proof](offer-time.md) apply uniformly to counts. With \(\Delta\) denoting a one-step increment,
\[
 E[Z'-MZ]=Q_\mu(Z/H)+O_R(1/H),\qquad
 E\|Z'-MZ\|^4\le C_R H^2.
 \tag{9}
\]
The mean squared norm of the discrepancy from independent dilute offspring (that is, \(E\|\text{discrepancy}\|^2\)) is bounded by \(C_R\) by the exceptional-offer argument. Consequently a covariance divided by H can be evaluated on independent dilute children, with uniform error \(O_R(H^{-1/2})\), by Cauchy–Schwarz.

Until and including the step across the stopping level, the complementary projection \(H r\) obeys a linear contraction with forcing
\((I-u_e\ell_e-u_o\ell_o)(Z'-MZ)/H\).
Over any T H steps the maximum norm of this forcing is \(o_p(1)\) by (9) and a union bound. The norm of the initial projection decays geometrically, so
\[
 \|H r_j\|\le C q^j\|H r_0\|+o_p(1)
\]
uniformly up to the stop, with \(q<1\). In particular its sum divided by H vanishes in probability. For tight initial \(m/H\) the stops can be removed as \(R\to\infty\). Indeed by (5) \(W_j/(1+C/K)^j\) is a nonnegative supermartingale, bounding the maximum of \(Y^K\) on bounded time intervals in probability. Use \(m/H=Y^K+\mathbf1^\top H r\) and first truncate the starting norm to handle the complementary term. The remaining \(o_p(1)\) is taken for fixed R before increasing R.

On the stopped set the drift rates of \(Y^K,D^K\) are
\[
 H E
 \begin{pmatrix}\Delta Y^K\\ \Delta D^K\end{pmatrix}
 =
 \begin{pmatrix}
 -C_0\big(\tfrac12(Y^K)^2-\alpha(D^K)^2\big)\\
 -gH D^K-a_* Y^K D^K
 \end{pmatrix}
 +O_R\left(\mu+1/H+\|H r\|\right).
 \tag{10}
\]
This uses precisely the projected quadratic coefficients of the deterministic calculation. Here \(gH\to\eta\). To compute the limiting covariance of P and N, take \(\mu=0\) in the dilute increment moments. A matched parent's descendants contribute only to its own sign, and an unmatched parent contributes zero. On the limiting plane the type proportions **within each sign** are \(\pi_\pm\), so the variance per unit of either amplitude is \(\sigma_0^2\). We obtain, writing \(U=(P^K,N^K)^\top\) in this display,
\[
  H E[\Delta U\,\Delta U^\top]
  =\sigma_0^2\,\operatorname{diag}(P^K,N^K)
     +O_R(\mu+H^{-1/2}+\|H r\|).
\]
The extra products of one-step means are negligible. By (9) the conditional fourth moment of the increment is \(O_R(H^{-2})\).

For clarity, the compactness step uses the following standard stochastic-process arguments. The stopped drift per step is bounded by \(C_R/H\) and the centered increments have conditional variance bounded by \(C_R/H\). Over any interval of at most \(\delta H+1\) steps starting at a stopping time, the drift is thus bounded by \(C_R(\delta+1/H)\) and the martingale difference has second moment at most the same order. This gives Aldous tightness. The fourth moments give vanishing maximum jumps. Taylor expansion of smooth compactly supported test functions has third-order error \(O_R(H^{-3/2})\) per step. The integrated errors from (10) and the covariance tend to zero. Passing the bounded stopped martingale identities to subsequential limits (localize at continuity radii, then increase the radii) gives the continuous martingale problem of (1) with nonnegative coordinates. Equivalently, take the local martingale parts of each component, divide by its diffusion coefficient where positive, and supply independent Brownian increments on the zero sets. The resulting pair has identity quadratic covariation per unit time. This gives a weak solution.

Solutions from finite nonnegative states are nonexplosive because their sum has nonpositive drift. They are unique in law. To see the pathwise estimate, drive two solutions with identical noises and localize at bounded size. The diffusion difference for coordinate i has square at most \(\sigma_0^2|\Delta_i|\), with \(\Delta_i\) now the difference of solutions. In the absolute-value formula the local time contribution vanishes. For example, approximate absolute value by integrating twice even nonnegative curvatures of mass one on each half-line, supported on \(e^{-k(k+1)/2}<|x|<e^{-(k-1)k/2}\) and bounded by \(2/(k|x|)\). The Itô correction is \(O(1/k)\) per unit time and the first derivatives converge to the sign function taking value zero at zero. Local Lipschitz continuity of the drift and Gronwall give pathwise uniqueness. Weak existence and pathwise uniqueness give uniqueness in law and strong solutions by the Yamada–Watanabe theorem. Every finite nonnegative initial pair is attainable by approximating its mixture of \(\pi_\pm\) with integer counts. The origin stays at zero. This proves convergence for finite scaled starts, including time zero for the projections and away from zero for the full census.

## Controlling the initially dense period

We cannot apply (9) at time zero for either dense launch. We first establish the entrance estimates and tightness for positive times, then prove uniqueness there. In small-time bounds below take \(K\to\infty\) first and then \(t\downarrow0\). For example \(U^K(t)=O_p(t)\) means
\(\lim_{M\to\infty}\limsup_{t\downarrow0}\limsup_{K\to\infty}
 \Pr\{|U^K(t)|>Mt\}=0\).

### Initial contraction, inverse size and the cone

At each fixed number of steps the random fractions deviate from the corresponding deterministic iterates at the same error by \(O(1/H)\) in root mean square. This follows from the mean and variance estimates for counts in [the finite update](offer-time.md), Lipschitz continuity on the census simplex and, in the fair case, the variance of the initial multinomial. In fact the centered fluctuations in a single update of counts have sub-Gaussian tails on the \(\sqrt m\) scale up to constant factors. Conditional on tentative counts use bounded differences for routing and priorities. For the conditional mean use bounded differences for the smooth formula on normalized tentative totals extended with bounded first derivatives below a fixed fraction of free positions, with count error \(O(m/K)\) off an event of exponentially small probability in K. For \(m<K/2\) the exception is absent. Otherwise \(\exp(-cK)\) is absorbed in the sub-Gaussian estimate up to the maximum possible fluctuation \(O(m)\).

Choose a late fixed round J of the deterministic **zero-error** trajectory. From [the deterministic entrance estimates](slow.md), \(A_J\asymp1/J\) and \(\|r_J\|/A_J\) is as small as desired there. Both launches enter this region in probability at J for the varying-error processes, by the preceding bound and continuity at fixed J. Stop the estimate below upon exit from
\[
 \|r_i\|\le\delta A_i,\qquad l/i\le A_i\le u/i,\qquad J\le i\le tH
 \tag{11}
\]
where \(\delta,l>0\) are small, \(u<\infty\) large, and \(J\) is large compared with \(u/\delta\). Constants l,u can be chosen independently of sufficiently large J. Within this set \(n\asymp A\), \(x=B/A\) satisfies \(|x|\le1+C\mu\) by positivity of the census, and \(m\ge cH\) for \(t\le1\). Before exit, with probability tending to one, all single-step deviations of z from the fluid step are at most \(C A H^{-\gamma}\) for any fixed \(0<\gamma<1/2\), by the tail estimate and a union bound. Since \(A'/A=1+O(A+H^{-\gamma})\) and the complementary direction contracts strictly, the cone is preserved, with
\[
 \|r_i\|/A_i\le C(q_1^{i-J}\delta+A_i+H^{-\gamma})
 \quad (q_1<1).
 \tag{12}
\]
Here the quadratic forcing is summed against the geometric contraction using \(A'/A\) bounded below as close to one as needed. This estimate includes the first step across an A boundary. Choose a Hilbert norm invariant under sign reversal with strict contraction on the complement. For example sum squared Euclidean norms of successive powers of the zero-error complementary matrix with a geometric weight slightly above one.

For inverse amplitudes use increments with \(A'\) clipped from below at \(A/2\) to avoid division by zero. This has no effect on the preceding high-probability event. Taylor expansion of the inverse about the deterministic next value gives conditional drift and variance bounds
\[
 \begin{aligned}
 E\Delta(1/A)
 &=C_0(1/2-\alpha x^2)
   +O\big(\mu+A+\|r\|/A+1/(K A^2)\big),\\
 \operatorname{Var}[\Delta(1/A)]&\le C/(K A^3).
 \end{aligned}\tag{13}
\]
Indeed the conditional bias and variance in \(A'\) relative to the fluid map are \(O(A/K)\) and \(O(A/K)\), respectively. Clipping has exponentially small cost on the stopped set, and the second derivative costs \(O(A^{-3})\). At small \(\delta\), large J and small t the drift in (13) lies between two positive constants since \(1/2>\alpha\). More explicitly one can first bound the drift by such constants omitting \(O(1/(KA^2))\), choose l,u with slack for the zero-error entry and for these two drift bounds enlarged by fixed small margins, then take t small relative to l.

Let M denote the cumulative centered noise in (13), stopped after the first exit step. Doob's inequality up to \(j\le tH\) gives
\[
 E\max_{J\le i\le j}|M_i|^2\le C j^4/K .
 \tag{14}
\]
On each dyadic interval \([s,2s]\) starting at \(s=J,2J,\ldots\), the chance of a deviation exceeding a fixed small multiple of s is at most \(Cs^2/K\). The sum is \(O(t^2)\). Hence the inverse cannot leave its linear bounds except with probability \(O(t^2)+o_K(1)\), by the slack at entry and in the drift and by (12). In particular (11) lasts until \(tH\) with at least this complementary probability. In any estimate ending at \(L t H\) for fixed L the same argument applies with \(Lt\) in place of t.

### Common entrance

For the clipped ratio \(x'=B'/\max(A',A/2)\), the conditional drift of x is
\[
 -g x+C_0\alpha A x(1-x^2)
 +O\big(A^2+(\mu+g)A+\|r\|+1/(KA)\big),
\]
with conditional variance \(O(1/(KA))\), by the same expansion and boundedness of \(n'/A\) on the stopped step. The maximum of the cumulative centered term up to \(tH\) is \(O_p(t)\) by Doob. While \(x\ge0\) the second term is at least \(-C\mu A\). The other possible downward displacement before any first crossing is at most
\[
 C\big[g tH+1/J+(\mu+g+H^{-\gamma})\log H+t^2\big]
\]
by (11)–(12). At J we have \(x_J\to1\) in probability for fixed J. For each small t take J fixed sufficiently large, for example \(J\ge t^{-2}\), before increasing K. The constants above are uniform in large J. Thus a crossing by \(tH\) has probability tending to zero in the sequential limit, and \(\max_{J\le i\le tH}|1-x_i|=O_p(t)\).

Divide the sum of (13) by H, using (12) and (14). The initial term vanishes, the integrated fluctuation is \(O_p(t^2)\), and the \(1/(KA^2)\) contribution is \(O(t^3)\). The x term gives \(a_* s+O_p(t^2)\) uniformly for \(s\in[t,Lt]\). Consequently
\[
 1/Y^K(s)=a_* s+O_p(t^2),\qquad
 N^K(s)=O_p(1),\qquad P^K(s)=1/(a_*s)+O_p(1).
 \tag{15}
\]
Integer time rounding in these estimates has vanishing effect at each fixed t. We will sharpen the bound on N in the limiting process.

### Fair entrance

An estimate of absolute rather than relative imbalance is useful here. Write \(r_o\) for the odd part of r under sign reversal. The deterministic map in the odd variables vanishes at \((B,r_o)=(0,0)\) by symmetry. Its derivative along the slow odd mode has leading nonlinear correction \(-a_* A\) from the same quadratic projection. By analyticity and (11), for a fluid step,
\[
 \begin{aligned}
 B'&=\big[1-g-a_*A+O((\mu+\delta+A)A)\big]B+O(A\|r_o\|),\\
 \|r'_o\|&\le q_2\|r_o\|+C A|B|,\qquad q_2<1 .
 \end{aligned}
\]
The quadratic contribution to the first line at zero error and \(r=0\) is exactly \(-a_* A B\), with no \(B^2\) term. Define \(V_i=H^2(B_i^2+\|r_{o,i}\|^2)\). Absorb the cross terms by the strict contraction of \(r_o\) and a fraction of the loss in \(A B^2\), taking \(\delta\) and A small. Conditional biases of order \(A/K\) and variances of order \(A/K\) then give for the random step
\[
  E[V_{i+1}\mid Z_i]\le(1-c A_i)V_i+C A_i .
 \tag{16}
\]
For example a cross term \(C A |B|\|r_o\|\) costs at most \(\epsilon A B^2+C_\epsilon A\|r_o\|^2\), and a bias cross term \(C|B| A/K\) costs \(\epsilon A B^2+C_\epsilon A/K^2\) before multiplication by \(H^2\).

Here fix one sufficiently late J. The odd part of the deterministic fair solution vanishes identically, so \(E V_J=O_J(1)\). Kill V at violation of (11), counting a failed entry as killed. Its expectation stays bounded by iterating (16) with \(1-c l/i\) and \(C u/i\). On \([tH,LtH]\) the supremum of the killed V is tight as well, by the maximal inequality for the nonnegative supermartingale obtained by adding the remaining sum of \(C u/i\) over that window. On paths still in (11), \(x_i^2\le i^2 V_i/(l^2 H^2)\). Therefore \(H^{-1}\sum_{i=J}^{\lfloor LtH\rfloor}x_i^2=O_p(t^3)\) by the killed expectation bound and the vanishing failure probability. Summing (13) gives
\[
 1/Y^K(s)=(C_0/2)s+O_p(t^2),\qquad
 D^K(s)=O_p(1)\qquad (t\le s\le Lt).
 \tag{17}
\]
In particular spontaneous imbalance in a finite sample is present on the H count scale even when the deterministic odd component remains identically zero. The estimates here are upper bounds on that imbalance.

### Identifying the dense laws

For any compact positive interval, start slightly earlier at a small positive s. With probability at least \(1-O(s^2)-o_K(1)\), (11) bounds the scaled count there by \(C/s\). Apply the compactness and martingale argument for bounded starts from that time, first truncating on the known entry event. Let s decrease to zero to remove the discarded probability. For instance every sequence has tight restrictions to each compact positive interval by choosing s sufficiently small at each tolerance. In any limit, bounded localized martingale identities on the interval hold with error at most a constant times the discarded probability, which can be made arbitrarily small. A diagonal subsequence gives a solution on all positive times, and (15) or (17) transfers to those positive-time windows. This proves (3) and the bounded-error version of (2).

For the common start write \(n_0=\eta/(2 b_*)\). The SDE for \(N-n_0\) has drift
\(-b_*P(N-n_0)-\eta N/2-a_* N^2\).
On \([\delta t,Lt]\) with fixed \(0<\delta<1<L\), P is at least \(1/(2a_* s)\) at times s there with probability tending to one. The supremum of N there is tight, so the last two drift terms integrate to \(O_p(t)\), and the maximum of the stochastic integral of \(\sigma_0\sqrt N\) relative to its initial value is \(O_p(\sqrt t)\) by localization. In variation of constants these errors remain \(o_p(1)\). Indeed the dissipative kernel from an earlier time to the current time is increasing in the earlier time and bounded by one. Integration by parts bounds the noise contribution by twice the maximum unweighted increment, without using a nonadapted Itô integral. By the start of \([t,Lt]\), the initial difference at \(\delta t\) has been multiplied by at most \(\delta^{b_*/(2a_*)}\) on this event. Its distribution is tight uniformly as \(\delta t\downarrow0\). First take t to zero, then \(\delta\) to zero. This gives the sharper convergence of N in (2).

For uniqueness, couple any two candidate laws at time t by choosing their states there with the prescribed marginals and then using common Brownian noises. For
\(D_1=|P-\widetilde P|+|N-\widetilde N|\)
the preceding absolute-value argument gives a nonpositive drift bounded above by
\[
 -a_*[(P+\widetilde P)|P-\widetilde P|
       +(N+\widetilde N)|N-\widetilde N|].
 \tag{18}
\]
Indeed linear exchange is contractive in this norm. Cross loss contributes
\(-b_*(\operatorname{sgn}\Delta P+\operatorname{sgn}\Delta N)
(PN-\widetilde P\widetilde N)\),
which is nonpositive for equally ordered components or a tie and zero for opposite orderings. Thus \(D_1\) is a nonnegative supermartingale forward from bounded initial distance, using localization and Fatou.

On \([t,Lt]\), require both P coordinates to exceed \(c/s\) at times s there. In the fair case require the same for both N coordinates. In the common case require \(|N-\widetilde N|\le\epsilon\). For fixed L, small enough fixed c and any \(\epsilon>0\), the probability of violating these conditions vanishes as t decreases to zero. Also restrict to \(D_1(t)\le M\), which loses arbitrarily little probability for large M by (2) or (3). Kill the distance at failure. Before failure (18) bounds its drift by \(-c_1(D_1-\epsilon)/s\). Applying the product rule with \(s^{c_1}\) and discarding the downward killing jump gives
\[
 E[D_1(Lt)\,;\text{all conditions hold}]\le M L^{-c_1}+\epsilon .
\]
Nonexpansion and the supermartingale maximum inequality carry this small discrepancy to any later finite window. Choose M large, L large, \(\epsilon\) small, and then t small. The laws on each fixed positive interval coincide. This proves convergence without subsequence extraction. No independence of the two entrance coordinates is asserted.

## Absorption and interpretation

For any of the three starts the unscaled extinction step divided by H is tight by (8). Couple any joint subsequential limit with the census paths, using almost sure convergence on positive compact intervals via a representation theorem. Denote the candidate time limit by \(T'\). If \(T'<s\), both coordinates must vanish at s, for each fixed rational \(s>0\). Thus the limiting hitting time \(T\le T'\) almost surely. Conversely on \(\{T\le s\}\) the projection \(W_{\lfloor sH\rfloor}/H\) tends to zero. For all \(\delta,\epsilon>0\), by the Markov property and (8),
\[
 \limsup_K\Pr\big\{\tau/H>s+\delta,\ W_{\lfloor sH\rfloor}/H\le\epsilon\big\}
 \le C\sqrt{\epsilon}/\delta .
\]
Let \(\epsilon\downarrow0\) and use a countable set of rational s and \(\delta\) to get \(T'\le T\). For an entrance from infinity the early estimates imply \(T>0\) almost surely. For zero projected finite start the solution is identically zero, giving \(T=0\). The uniform tail bound implies convergence of every positive moment. This argument avoids assuming continuity of the hitting-time map at a path that stays at zero.

The predicted scale \(\mu K^{1/4}\) comes from a *specific* symmetry of the two copying channels and the population-dependent variance of the stipulated ticket law. For example a simultaneous flip of both settings at independent rate proportional to \(\mu\) would permit a first-order exchange of the two matched components. The proof does not transfer to that mechanism or to a model where the signs carry a direct meaning or a preference for coordination.
