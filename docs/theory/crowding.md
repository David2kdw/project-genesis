# A declining background can permanently change establishment

[Question](../../research/design/G-routing.md) · [Original rules](assembly.md) · [Timing](passage.md) · [First public reads](public-use.md) · [Implementation](../../genesis/crowding.py)

The G1 service placed every viable ticket if there was enough room. Here any unreserved ticket independently chooses one of the free positions. In each nonempty position a uniform winner is seated. The initial background consists of K bare controllers. Viable delivery from each occurs with probability \(\gamma<1\). All G2 assumptions remain, including a fresh reading setting from \(\theta\) and uniform writing setting on acquisition. Loss is \(\omega/H\) with \(H=\sqrt K\). Constants are fixed as K increases. A **pair** here means a carrier with both circuits. An **origin** is the start of an uninterrupted chain of such copies.

## Statement and schedules

Take \(\rho>1\), the growth root of an isolated agreeing pair with no congestion, matrix M, left proportions \(\pi\), right reproductive weights h normalized by \(\pi h=1\). The onset, timing and public-contact laws of G1–G2 still hold, including the lattice effect and the contact coefficient. Replace their early arrival intensities and growth from a single arrival by the following time-dependent ones. This changes the establishment rate, origins and time distribution. It leaves the isolated growth test unchanged.

Write \(U_j,W_j,L_j\) for the limiting bare count divided by K, and the writer-only and reader-only counts divided by H at fixed time j. Begin at \((1,0,0)\). Write \(r_R\) for the probability of at least one viable ticket from a reader-only carrier on a blank, and A for its mean number of tickets before routing. For routing from j to \(j+1\), let
\[
 z_j=\frac{(1-\lambda)\gamma U_j}{1-\lambda\gamma U_j},\qquad
 c_j=\frac{1-e^{-z_j}}{z_j},\qquad
 k_j=\lambda+(1-\lambda)c_j,\qquad
 A_j=\lambda r_R+(A-\lambda r_R)c_j ,
 \tag{1}
\]
using \(c_j=1\) at zero load. Then
\[
 U_{j+1}=\gamma k_j U_j,\quad
 W_{j+1}=g k_j W_j+uU_{j+1},\quad
 L_{j+1}=A_j L_j+vU_{j+1}.
 \tag{2}
\]
In particular \(U_j\le\gamma^j\), the two single stocks decay at least geometrically (possibly with a polynomial prefactor), and \(c_j\uparrow1\). At round \(j+1\) take independent Poisson counts for each route and first mark, using the means below **before** requiring an offset match.
\[
\begin{array}{c|cc}
 &0\ \text{blank}&1\ \text{writer's own mark}\\\hline
 \text{joint acquisition}&(\beta uv+\ell)U_{j+1}&0\\
 \text{reader first}&u A_j L_j&0\\
 \text{writer first}&v g(k_j-\lambda\chi) W_j&v g\lambda\chi W_j
\end{array}\tag{3}
\]
The mark is useful exactly when the two offsets match. As in G2, the probability of matching is \(1/d\), independent across these arrivals. A successful match gives an offset with law \(\theta\). Denote the array in (3) divided by d by \(b_{j+1,ri}\) with route r and mark i. Contacts between different complete origins are asymptotically absent at each fixed round.

For an agreeing lineage the generating function for its children in the next round is
\[
       f_{i,j}(x,y)=f_i(1-c_j+c_jx,y)
       \quad\text{with mean matrix } M_j=M\,{\rm diag}(c_j,1).
       \tag{4}
\]
Use the G1 functions \(f_i\), since pooled tickets give blanks and a reservation sees a useful mark. A mismatched lineage remains subcritical. Let \(s_{ji}\) be the probability of continued survival from a matching founder at round j, mark i. Then
\[
 \Lambda_r=\sum_{j\ge1,i} b_{j,ri}s_{ji},\quad
 \Lambda=\sum_r\Lambda_r,\qquad
 P(\text{ever reach the growing target})\ \longrightarrow\ 1-e^{-\Lambda}.
 \tag{5}
\]
This holds for \(\lceil K^\xi\rceil,\ 0<\xi<1/2\), and \(\lceil aH\rceil\) for any fixed \(a>0\). If \(\rho\le1\), the comparison tree dies by domination by G1. The fixed-time and late-origin arguments below give zero probability in the limit for either target. At any fixed K eventual extinction remains certain.

For a matching arrival at j of type i let \(D_{ji}\) be the limit of its count at round n times \(\rho^{j-n}\). The total amplitude D is the sum over matching arrivals of independent contributions \(\rho^{-j}D_{ji}\), each given its own independent tree. This is the replacement for D in the [round forecast](passage.md), [origin integrals](origins.md) and [window predictions](public-use.md). Thus for a target m as above and first passage \(\tau\),
\[
       \sup_{k\ge0}\left|\Pr(\tau\le k)-\Pr(D\ge m/\rho^k)\right|\to0 .
       \tag{6}
\]
At \(\lambda=1\) the entire limiting law agrees with matching. For \(\lambda<1\), \(\rho>1\) and positive potential arrival volume, both effects reduce (5) compared with G1. In (3) the entries decrease weakly with at least one strict decrease, since \(k_j<1\). In (4) a single viable pooled child can be lost with positive probability, and would have positive probability to establish under full service. This also strictly reduces each survival probability. Coupling by thinning gives stochastic order of the amplitudes, without ordering the relative contributions to D. Switching (2)–(3) and (4) separately gives two intermediate predictions. These are diagnostic comparisons and need no claim of physical realizability.

## Why the schedule applies at fixed rounds

At a fixed early round the law of large numbers gives free fraction \(1-\lambda\gamma U_j>0\) after reservations and unreserved viable volume per initial site \((1-\lambda)\gamma U_j\). Given F free positions and B pooled proposals, the number of winners is the number of nonempty boxes. Its mean is \(F[1-(1-1/F)^B]\), and its fluctuations are \(O_p(\sqrt B)\) by bounded differences. By exchangeability, conditional on that number the winners are a uniform subset and their destinations form an independent uniform injection. Hence any fixed tagged set has asymptotically independent service of probability \(c_j\). With B sublinear, a given proposal loses with probability at most \((B-1)/F\). Uniform subsets also yield convergence of the accepted fraction for any growing category by sampling without replacement. Neither the ticket count moments nor the small number of arrivals on an old writer require independence of all service indicators.

These observations prove (2) by induction. Single-circuit parents have at most order H proposals in probability, so their pooled assignments to the \(O_p(H)\) writer positions affect only \(O_p(1)\) readings per round. Bare children gaining a circuit at such a position also number \(O_p(1)\). These events do not affect the scaled single stocks. A new pair needs one further rare acquisition from a single parent, or an order \(1/K\) event from a bare parent. Consequently a pooled nonblank at first acquisition is negligible there too. The sole order-one exception is the reserved W-to-pair route, with the one-use filter \(\chi\). Conditional independent rare acquisition after seating yields (3) by Poisson thinning, with deterministic intensities. Independent settings conditional on the route follow as in G2. Retained complete lineages are tight at every fixed time by bounded children and tight immigration. For their tickets the finite tagged result gives (4), independent of (3) in the limit. The assumptions concern fixed calendar times so far.

## The limiting trees and their atoms

For a tree starting at j couple the process to the free one by independent thinning of every pooled child. For a cutoff T first impose thinning only up to census T, with none afterwards. Increasing T gives nested subtrees, hence decreasing nonnegative Perron limits \(D_{ji}^{(T)}\) dominated by the free square-integrable limit. Their limit is \(D_{ji}\). In the free tree, conditional on an ancestry of length n, retention of the whole path has probability at least \(\prod_{k=j}^{j+n-1}c_k\). Thus
\[
 E D_{ji}\ge h_i\prod_{k=j}^\infty c_k>0,\qquad
 \sum_{k\ge T}(1-c_k)
 \le \frac{(1-\lambda)\gamma^{T+1}}{2(1-\lambda\gamma)(1-\gamma)} .
 \tag{7}
\]
Use \(1-c\le z/2\) in (1). For each n after T, the expected difference in normalized Perron counts between the cutoff and entire process is at most \(h_i\sum_{k\ge T}(1-c_k)\) for initiation by round T. The difference in each normalized count is bounded by the Perron difference divided by \(\min h_i\). For each fixed T the cutoff tree has the population-vector convergence of G1 by independent continuation. These estimates prove \(L^1\) convergence of the full normalized count vector to \(D_{ji}\pi\). The projected normalized count itself is a nonnegative supermartingale, so has the same almost sure limit. The free process bounds all normalized second moments. At the level of the limiting random variables the coupling gives \(L^2\) convergence as T grows by domination. Starting later and later, the entire \(D_{ji}\) law also tends to that of the free tree in \(L^2\) under a coupling, by nesting in j using monotonicity of \(c_k\).

At every j and for both input types this gives a lower bound on the probability of a positive limit by a common constant, from the first and second moments. On survival the size tends to infinity almost surely, since every visit below a fixed size offers a uniformly positive chance of simultaneous failure next round. Given any generation, future subtrees are independent. Their normalized limits sum with a strictly positive discount, so a zero limit on surviving trees has probability zero. More explicitly, for size above B at generation n the conditional probability of zero limit is at most \((1-\eta)^B\) for fixed \(\eta>0\). Let n and then B grow. This also identifies \(s_{ji}=\Pr(D_{ji}>0)\).

There are no positive atoms. In a large census take the more frequent of the two input types. The normalized sums of its independent descendant limits obey the central limit theorem along **any** sequence of diverging census sizes and generations. Indeed their second moments are uniformly integrable by the coupling, and the variances approach the strictly positive free variances. This gives the Lindeberg condition after centering and scaling. Hence the largest atom of such a sum goes to zero, by uniform convergence of the standardized distribution functions to a continuous distribution function. Independent addition and positive rescaling cannot increase the maximum atom. Small nonzero census sizes have vanishing probability by extinction or divergence. The finite Poisson immigration law then gives a single possible atom, at zero with probability \(e^{-\Lambda}\).

## From fixed rounds to a growing target

We detail this step because eventual high service does not imply that all late children are seated. In particular the expected number of collisions with the old stock of bare users may keep growing when \(\rho\gamma>1\). We need small **normalized descendant loss**, not absence of all such collisions.

Let \(n=\lfloor\log_\rho H\rfloor\). In this paragraph \(\widehat U_j,J_j\) denote finite counts, S the weighted single count of [G3's estimate (7)](recovery.md), and \(X=\widehat U/K+\epsilon_0 S/H\) for a sufficiently small fixed \(\epsilon_0>0\). At \(j\le n+j_0\) for fixed \(j_0\), the [calendar moment argument](calendar-moments.md) gives
\[
 E J_j^r\le C_r\rho^{rj},\qquad E C_{n+j_0}^r\le C_r,\qquad
 E X_j\le C(a^j+\rho^j/K),\quad a<1,
 \tag{8}
\]
where C with a time subscript counts public reads. To verify the changes, stop at the same \(H^{1+\epsilon}\) and proportional single bounds. A provisional law counts **all** viable tickets with the prescribed reservations and blanks for the pool. Actual routing can only delete positive provisional weights, except for the mark correction already allowed in that proof. With an exponentially unlikely exception there are at least \(c K\) free positions after reservations for a fixed positive c, by binomial concentration of bare deliveries. Given winners, the same hypergeometric bounds apply and the winners are a subset of the provisional tickets. Thus the stopped moment estimates and the superpolynomial exit bound hold, including the contact moments. For the last estimate the conditional bounds on the next X before this stop are as in G3, with an improvement. A single child of an existing J requires a circuit loss, so the \(C J\) term for new singles can be replaced by \(C J/H\). The contribution \(C J/K\) in the bare fraction already suffices. Consequently \(E_j X_{j+1}\le a X_j+C J_j/K+O(K e^{-c' K})\) while unstopped. Geometric summation and the first bound in (8) remove the stop.

For the comparison at the cut \(n-L\), take an early T and a positive integer L, both fixed initially. The probability of a new origin after T up to the cut is at most \(C(a^T+\rho^{-L}/H)\) by (8). Loss from complete copies in this interval has probability \(O(\rho^{-L})\). By (8) and a geometric sum the probability to cross a fixed J bound \(B H\) before the cut is \(O(\rho^{-L}/B)\). Up to this bound the stronger proportional single bounds \(B' H\) hold with exponentially small exception as in [stopped counts](contact-moments.md). Thus pooled nonblank assignment to existing complete offspring also has probability at most \(O_B(\rho^{-L})+o(1)\) by summing \(C J_j/H\). All of these errors vanish in the iterated limits. The mismatch survivors from time T disappear in probability by the subcritical comparison. They cannot become agreeing descendants without interruptions.

After the fixed-round limit at T couple to a continuation with perfect service. One can use the very same reservations, viable ticket draws and independent hypothetical offspring trees. Up to the exceptional events just listed, the only discrepancy is from dropped pooled tickets. A particular viable proposal from J has probability at most \(C(\widehat U_j+S_j+J_j)/K\) of being lost conditional on the current counts, plus the exponentially small free-count exception (use a union bound on hitting its position). The conditional future normalized count of each deleted subtree in the free continuation has bounded expectation on its own time scale by the positive weights. Therefore its expected contribution to the normalized **cut** discrepancy, summed over deletions at step j, is at most
\[
 C E\left[\rho^{-j}J_j(\widehat U_j+S_j+J_j)/K\right]+o(K^{-1})
 \ \le\ C\left[(a^j+\rho^j/K)^{1/2}+\rho^j/K\right]+o(K^{-1}).
 \tag{9}
\]
Here use the second moment of \(J_j\), bounded fractions, (8) and Cauchy–Schwarz. This deletion estimate is applied up to failure of the coupling, without conditioning on absence of future errors. Sum over \(T\le j<n-L\) to get \(O(a^{T/2}+H^{-1/2})\). In the limiting inhomogeneous process (7) bounds the corresponding expected normalized tail deletion, and the remaining immigrants after T have vanishing total mean as T grows. Conditional on the finite census at T the perfect continuations converge as in G1. Together these estimates compare the cut masses per origin, in units of \(\rho^{n-L}\), with the limiting list. One may first restrict to immigrants through an earlier fixed horizon and then let this horizon grow by the summable tail. A positive limit for any retained label cannot disappear with appreciable probability as the normalized errors vanish. Conversely a doomed free continuation from a fixed T dies by the cut with probability tending to one. For a given initial arrival the probability that its free-after-T continuation survives but its actual comparison tree does not tends to zero. Indeed the events decrease with T, and survival of every finite-cut continuation requires a nonzero population at every finite time in the whole thinned tree. This proves convergence also of the living origin set at the cut.

At and after the cut, for each fixed L through any fixed \(n+j_0\), \(\widehat U/K,S/H\) tend to zero by (8). Thus further new origins have vanishing probability there. The complete counts are tight on scale H. Since the free fraction tends to one and the pooled volume divided by K tends to zero, the *fraction* of J proposals lost to collision tends to zero. The number lost need not vanish. Reservation counts, pooled winner counts and free J-marked positions still have the conditional limits in G2. Conditional on the winners the injection is uniform. The falling-factorial moments in [G2](public-use.md) give the same conditionally independent Poisson contact limits. Fresh increments for the work comparison have the same conditional law. To pass errors from the cut through this iteration, first fix T and L, truncate to bounded initial scaled counts and finitely many labels, then take the finite-step limits. Each step advances the masses by M, up to vanishing error, and the contact rates are continuous in the resulting masses. A perturbation of size \(\epsilon\rho^{-L}\) on the H scale at the cut changes the masses at offset j by at most \(C\epsilon\rho^j\), since \(\|M^k\|\le C\rho^k\). On bounded normalized mass sets the resulting total change of contact rates is \(O_{j_0}(\epsilon)\) by the geometric sum. By (7)–(9) the error \(\epsilon\) can be made small in probability. Exceptional probabilities and missing early contact contributions tend to zero as L and T grow. This proves the joint window statement. The analogous argument centered on \(\log_\rho\lceil K^\xi\rceil\) gives the smaller threshold with vanishing contact rates.

For the upper tail of (6), on failed comparison histories the probability of a pair still living at a large fixed T goes to zero as T increases. This uses finite immigration and actual death on extinction. For finite histories with \(J_T=0\), stop before the next new origin or at the single-stock boundary. The contraction of X with J zero gives an \(O(E X_T)\) bound on the chance of any new origin or boundary exit, summing the geometric expectation until that event and including the exit step. As in [G3](recovery.md), absorb the exponentially small error into X on nonempty states. The bound vanishes as T increases, directly from (2) for the fixed-time stocks and uniform integrability of S/H at fixed T (bounded by sums of descendants of binomially rare acquisitions). This argument also works with a subcritical or critical comparison. A hit by a fixed T has vanishing probability. The growing-window law gives the opposite bound, using that the limiting mass is positive exactly on establishment. The compact-phase argument in [round forecasts](passage.md) now yields (6). It also applies with a deterministic cap to observations up to that cap.

For stopped contact moments up to an \(O(H)\) cap in [the occupation estimate](contact-moments.md), first choose a small constant \(\eta>0\). After a sufficiently large fixed time the bare count stays below \(\eta K\) until the single or J stop, with failure probability exponentially small in H up to a factor proportional to the cap. Indeed direct bare descendants are bounded by binomial thinning with probability \(\gamma\); choose a fixed initial time with \(\gamma^t<\eta/4\) and count at most \(O_t(H)\) additional bare children from nonbare ancestors before this time under the stops. After that the conditional bound \({\rm Bin}(\eta K,\gamma)+O(H)\), with integer rounding, preserves the boundary by concentration. Introduce a stop at its first violation after this time. The conditional expected loss per agreeing parent from pool competition is then \(O(\eta+H^{-1})\), so choosing \(\eta\) small preserves the positive growth drift of the agreeing weight. Deleting proposals does not increase the bound for mismatched weight. Up to the initial fixed time the sum of J/H before the hit is bounded deterministically. The remaining exponential moment argument for occupation, and the hypergeometric contact bound given winners, are unchanged. Rare boundary events cost at most a polynomial in K for any fixed moment. Thus the stopped finite-mean conclusions extend under the same cap conditions as G2. As there, the archive's operational caps have large **fixed** slack in rounds over the centering time. Strictly, convergence of hit-normalized means to the full uncapped mixture is proved for diverging slack with \(O(H)\) cap. For fixed slack the limit must retain the corresponding calendar cutoff. We report censoring instead of assuming equality.

## Computing the predictions

For constant service c write \(z=(1-\lambda)c s_0+\lambda s_1\). Survival obeys \(s_i=r_i z+c t_i s_0(1-z)\). For \(c>0\) this gives
\[
 z=\frac{[c r_0(1-\lambda+\lambda t_1)-(1-\lambda r_1)(1-c t_0)]_+}
 {c[(1-\lambda r_1)t_0+\lambda r_0t_1]},\qquad
 s_0=\frac{r_0 z}{1-c t_0(1-z)} .
\]
At zero take both probabilities zero. This is G1 with the first column thinned, using the same fixed-point argument. To bracket survival at T, use \(c_{T-1}\) and one forever, then recurse backwards by (4) up to the first arrivals. Remaining route means are bounded by starting (2) at time T, taking free placement and summing the three geometric series. Include them in the upper rate using survival at most one.

Truncate immigration through T and use full service thereafter. All amplitudes in this approximation use the same \(\rho,h\). Means and second cumulants come from (4) by backward conditioning with the free single-tree moments at T. For the truncated law with amplitude \(\widetilde D\), total omitted matching arrivals bounded by B and free mean \(m_0\) as in [G2](passage.md), a joint construction gives
\[
    E|D-\widetilde D|\le
    B\max_i h_i\,\rho^{-T-1}
    +m_0\sum_{j\ge T}(1-c_j)=:\mathcal E,
 \tag{10}
\]
where in computation the sum is replaced by its upper bound (7). For transforms use \(u_i=1-\psi_i\), where \(\psi\) is the transform of the discounted contribution from a founder. With data for census \(j+1\), set \(a=c_j u_0,\ b=(1-\lambda)a+\lambda u_1\), then replace \(u_i\) by \(r_i b+t_i a(1-b)\). Sum \(b_{j,ri} u_i\) at each entry time j for the negative log transform of D. The [relative size integrals](origins.md) use the real argument with the first two derivatives propagated by this same rule. Their quadrature is checked numerically.

For the integer clock use bands \(h_*/4<x\le h_*\) with \(x=m/\rho^k\). Invert the law of \(D/h_*\) with boundary \(x/h_*\) on a common grid per band. Use [the G2 smoothing proof](passage.md) with the upper boundaries \(x/h_*\pm w\) in place of \(1\pm w\). Here \(w<1/4\). The same alias and frequency-tail bounds apply. At \(s_a=1-2\pi i a/L\) start at \(N\ge T\) with \(u_i=h_i s_a \rho^{-N}/h_*\); impose \((\max_i h_i)|s_a|^2\rho^{-N}/h_*\le2\). As in G2 the PGFs in (4) have componentwise Lipschitz matrix at most M on the unit polydisk. Thus the two additional error contributions to each Fourier sum are bounded by
\[
 \frac{m_0\rho^{-N}}{2h_*^2}
      \max_i\frac{h_i^{(2)}}{h_i} \sum_a |C_a||s_a|^2
 \quad\text{and}\quad
 \frac{\mathcal E}{h_*}\sum_a |C_a||s_a| ,
\]
using the free second moments \(h_i^{(2)}\), Fourier coefficients \(C_a\) and (10). The implementation majorizes the numerator of each unsmoothed coefficient by \(e^{1+w}+e^{-w}\). Monotonicity and (5) extend the resulting bounds to the rest of the time axis. They are analytical truncation bounds in exact arithmetic, with no enclosure for floating-point or serialization errors. There is no bound here for the discrepancy in (6) at any specified K.

No part of this result requires a physical claim that positions in an ecosystem or stellar region really use either queue. It shows how a thin observed group can retain a timing signature of a much earlier, crowded background in these rules.
