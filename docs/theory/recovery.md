# Loss, reacquisition and the definition of agreement

[Motivation](../../research/design/G-recovery.md) · [First acquisition](assembly.md) · [First public use](public-use.md) · [Calculation](../../genesis/recovery.py)

G1 and G2 count an uninterrupted possession of both circuits as one origin. A count of such origins, unanimity of all current users, and the agreement of two randomly chosen users need not have the same sensitivity to loss. This note changes per-copy loss, retains the matched placement law and distinguishes origins by the time of acquisition. Without a separate assumption, independent assembly events need not have independent remote ancestry or distinct social identities.

## What is varied

Use the [G1 notation](assembly.md), with [G2 reading law](public-use.md) \(\theta\), initially bare. Write \(H=\sqrt K\). Each existing circuit independently survives copying with probability \(w_K=1-\delta_K\) after assignment. New single-circuit acquisitions still have probabilities \(u/H,v/H\), and the bare-to-pair probability remains \((\beta uv+\ell)/K\) with independent offsets. The alternative intervention, **stop**, disallows every new acquisition on copies made from the first census with \(J\ge\lceil K^\xi\rceil,\ 0<\xi<1/2\), onward. It leaves all existing circuits, operation, placement and loss intact. The ordinary law, **open**, retains all acquisition pathways. This cutoff on new access is a deliberate system intervention.

Suppose \(w_K\to w\in(0,1]\), \(b=w^2\), \(\lambda>0\), and
\[
         \sigma=b\rho>1,\qquad \sigma_K=w_K^2\rho .
\]
The strict supercritical margin is fixed in the limit. Use the unaltered matched G1 mean M and Perron vectors \(\pi,h\) before retention. In a dilute complete family each child remains complete with probability b. The offspring PGF becomes \(f_i(1-b+bz_0,1-b+bz_1)\), the mean becomes bM, and the eigenvectors are unchanged. Write \(s_i^{[w]}\) for survival from input type i with the two offsets matching. For a family whose offsets disagree replace input 1 by 2 (the parent's returned mark mismatches the reader). Its survival probability is zero.

With \(x=\lambda\chi,\ A=\gamma[1+R(q-x_{\rm bath})]\) (the thermal setting is denoted \(x_{\rm bath}\) here), put
\[
\begin{aligned}
 z'&=\frac{[b r_0(1-\lambda+\lambda b t_1)-(1-b\lambda r_1)(1-bt_0)]_+}
 {bt_0(1-b\lambda r_1)+b^2\lambda r_0 t_1},\\
 s_0^{[w]}&=r_0 z'/[1-bt_0(1-z')],\qquad
 s_1^{[w]}=r_1 z'+bt_1s_0^{[w]}(1-z').
\end{aligned}
\]
Substitute \(z'=b[(1-\lambda)s_0^{[w]}+\lambda s_1^{[w]}]\) into the two survival equations. This gives the displayed nonzero solution by the same minimal extinction fixed-point argument as G1. The early matched establishment intensity is
\[
 \Lambda_w=\frac{\gamma}{d(1-\gamma)}
 \left[(\beta uv+\ell)s_0^{[w]}+
 uv\,\frac{w A}{1-w A}s_0^{[w]}+
 uv\,\frac{wg}{1-wg}\{(1-x)s_0^{[w]}+x s_1^{[w]}\}\right].
 \tag{1}
\]
The necessary retention on the copy that **completes** a single-circuit parent accounts for the leading w in each geometric factor. Assume \(\Lambda_w>0\). For the limits below \(D_k=\sigma^{-j_k}H_{i_k}^{[w]}\) are the surviving early-origin weights at arrival times \(j_k\) of the G1 comparison modified by the retention factors. Each has matching symbol \(s_k\), independently drawn from \(\theta\). D is their sum. In the [transform calculations](origins.md) use the thinned PGF, \(\sigma\) and lags \(L_\gamma,L_{wA},L_{wg}\). The raw second-moment system uses mean bM and cross term multiplied by \(b^2\).

## The two scales

For either policy the limiting probability of ever reaching \(\lceil K^\xi\rceil\) or a fixed \(\lceil zH\rceil\), \(z>0\), is \(1-e^{-\Lambda_w}\). For the latter use
\[
 n_K=\lfloor\log_{\sigma_K}H\rfloor,\qquad
 \{\log_{\sigma_K}H\}\to\phi .
\]
On a fixed window of integer offsets j around \(n_K\), the scaled complete sizes at \(n_K+j\) converge jointly in law by early origin to \(y_{kj}\pi\), \(y_{kj}=D_k\sigma^{j-\phi}\). The count from all other origins divided by H tends to zero. On \(D>0\) the hitting offset and size in the limit are
\[
     j_z=\lceil\phi+\log_\sigma(z/D)\rceil,\quad
     y=D\sigma^{j_z-\phi}\in[z,z\sigma).
     \tag{2}
\]
For the smaller target replace H in the timing by \(m=\lceil K^\xi\rceil\) and z by 1. At that threshold the surviving origin labels themselves agree asymptotically with the early survivors. At the larger one their **shares** still agree asymptotically. The exact set of labels need not.

The cumulative first-use law of G2 remains valid for the early origins with \(\rho\) replaced by \(\sigma\) and contact constant
\[
       c_w=\frac{b(\rho-r_*)(1-r_*)}{\sigma^2-1},
       \qquad r_*=\lambda\sum_i\pi_i r_i.
       \tag{3}
\]
A reserved ticket takes the position even if it loses a circuit on copying. Consequently the number of unreserved old J marks uses \(1-r_*\), not \(1-b r_*\). Only the placed complete-ticket factor is thinned. Contacts involving late complete origins have vanishing probability through this hit. Formulas for the fixed-date means of [G2](calendar-moments.md) carry over with \(\sigma_K\) in the date conversion, \(c_w\) and the new limiting D. A moment argument is given below.

## How many new origins are visible?

Write \(A_1=\gamma[1+R(p-x_{\rm bath})]\), and \(e=w(1-w)\rho\). In the growth window a scaled mass y' of early J with offset s is accompanied by single-circuit carriers with this same retained offset, of masses \(W y',B y',V y'\) for writer only, reader only with blank, reader only on a compatible mark. Their coefficients satisfy
\[
 W=\frac{e}{\sigma-wg},\qquad V=\frac{e\pi_1}{\sigma},\qquad
 B=\frac{e\pi_0+w A_1 V}{\sigma-w A}.
 \tag{4}
\]
Indeed a fraction \(w(1-w)\) of potential J offspring lose just one specified circuit. The mark mix for newly reader-only children is \(\pi\), since their parents have distribution \(\pi\) and \(\pi M=\rho\pi\). Reader-only parents themselves do not leave a mark.

For one age-n branch let \(s^+_{ni}\) denote the probability that an initially agreeing complete family still has a complete member after n rounds under the thinned dilute law. Use \(s^-_{ni}\) for disagreeing offsets, with \(i=1\) then denoting a returned mismatching mark. Use the survival iteration with initial values all one at age zero. Define \(T_i^\pm=\sum_{n\ge0}\sigma^{-n-1}s^\pm_{ni}\), truncation after terms \(0,\ldots,L-1\) costing at most \(\sigma^{-L}/(\sigma-1)\). Let
\[
\begin{aligned}
 a_\pm &=vwg W [(1-x)T_0^\pm+xT_1^\pm],\\
 d_\pm &=uw(A B+A_1 V) T_0^\pm,\\
 m_s &= (1-\theta_s)a_-+(1-q)d_-,\\
 l_s &= m_s+\theta_s a_+ + qd_+ .
\end{aligned}
\tag{5}
\]
Condition on the limiting early weights and matching offsets, and use (2). Put \(y_k=yD_k/D\). In the open case the number of **additional uninterrupted origins alive** at that first census is Poisson with mean \(\sum_k y_k l_{s_k}\). Of these a Poisson subset with mean \(\sum_k y_k m_{s_k}\) have mismatched settings. Its complement is independent conditional on the early list. Every additional internally matching origin has the same setting as its source in the limit. In the stop case set all these intensities to zero.

A writer with surviving offset s acquires a matching reader with probability \(\theta_s\) given acquisition. It can return to its own mark at this copy. A reader with surviving offset s acquires a matching writer with probability q and always starts this new assembly on a blank to leading order. For each age n the arrival means carry a factor \(y_k\sigma^{-1-n}\) because copy opportunities precede the census by one round. Thinning by survival to that age and summing gives (5). The term attributed to an early origin can be defined by tracking the parent that shed a circuit, regardless of whether two early origins share a setting.

Consequently the following conditional probabilities given a root-scale hit have lower and upper limits bounded by evaluating the functions below at \(z\sigma\) and z, respectively,
\[
\begin{aligned}
 F_{\rm one}(Y)&=\frac{\Lambda_w e^{-\Lambda_w}}{1-e^{-\Lambda_w}}
                \sum_s\theta_s e^{-l_sY},\\
 F_{\rm common}(Y)&=\frac{\sum_s e^{-\Lambda_w(1-\theta_s)}
                    (1-e^{-\Lambda_w\theta_s})e^{-m_sY}}{1-e^{-\Lambda_w}} .
\end{aligned}
\tag{6}
\]
For one uninterrupted origin, require exactly one early survivor and zero additional living origins. For strict common use, require all early settings identical and all additional ones internally matching. The late count intensity in each selected case depends only on the one early setting and y. The brackets thus require no independence of y and the selected case. For the absence of *any* mismatched complete pair the interval \([e^{-z\sigma\max_s m_s},e^{-z\min_s m_s}]\) is valid even for several early settings. In contrast, the fraction of mismatched carriers converges to zero under both policies. These are bounds on limits and do not include a finite-size confidence allowance.

There is a further caution. For fixed positive loss, if an additional agreeing route has positive intensity, the limiting additional **number of controllers**, unscaled, is finite almost surely but has infinite mean conditional on a contributing early origin. There are finitely many additional arrivals almost surely by geometric discount. For age n the expected population of a new agreeing family, including its possibility of failure, grows as a positive multiple of \(\sigma^n\). Its expected number of arrivals falls as a positive multiple of \(\sigma^{-n}\), so summing the expected contributions diverges. This statement uses the limiting construction, with the early list held fixed. It does not assign an infinite count to any finite machine.

## Limit argument

This section provides the estimates needed when loss is no longer of order \(H^{-1}\). In particular one cannot assume all the late single-circuit carriers are negligible on the H scale.

**Early rounds.** For each fixed horizon the G1 arrival argument applies. The limiting bare fraction is \(\gamma^j\) since single counts are only \(O_p(H)\). The recursions for the limiting W-only and R-only counts in units of H have linear factors \(w g,w A\) and forcings \(u\gamma^{j+1},v\gamma^{j+1}\). Switching directly between two single types needs a new acquisition and is negligible after scaling. Newly complete Poisson means from these sources use \(vwg\) and \(uwA\) respectively. The reservation and first-exposure mixture for W is unchanged. This proves the modified early arrival law and (1) for the comparison process. At fixed horizon, D is not used to condition the finite histories. It is defined by continuing the ideal branching trees.

**Uniform estimates.** Work up to \(n_K+j_0\) with \(j_0\) any fixed integer. Apply the stop and weighted moment proof of [calendar moments](calendar-moments.md), with the J boundary \(H^{1+\epsilon}\), \(0<\epsilon<1\), and the stated proportional boundaries on both single groups. The single-group bounds there already allow *all* possible offspring of J as new singles. In the provisional weight estimate replace the factor \(\rho\) for continued J by \(\sigma_K\) and keep the \(O(1/H)\) cost of allocating single weight to its incomplete offspring. The single parent bounds still hold with the same large weight multiplier, since \(\inf_{K\ {\rm large}}\sigma_K>1\). Only contacts involving retained complete children count, and thinning cannot increase their number in one fixed assignment. Thus for \(0\le j\le n_K+j_0\),
\[
         E J_j^r\le C_r \sigma_K^{rj},\qquad E C_{n_K+j_0}^r\le C_r .
\]
For the open rule use the argument literally. For the stop policy use it up to the trigger with actual acquisition, and the same upper bounds with acquisition zero thereafter. The rule to apply is known at the start of each copy step. These bounds control also the passage maximum by a geometric sum and give the asserted fixed-date uniform integrability.

For a finer estimate let U be the bare count and let S be the number of W-only plus the weighted R-only count with each input s weighted by \(a_s^{(R)}/A\) as in the fixed-date proof. S is comparable to the total single count. Put \(X=U/K+\epsilon_0 S/H\) for a small fixed \(\epsilon_0>0\). Before the auxiliary stop the conditional mean next U is at most \(\gamma U+C(S+J)\). The mean next S is at most
\[
       (a_0'+O(H^{-1+\epsilon}))S + C U/H + C J
\]
with \(a_0'=\max(g,A)<1\). Indeed the provisional single-circuit weights contract when access to new pooled marks is ignored. Gains of a different single type require one new acquisition. The expected mark correction per reader is at most \(O(H^{-1+\epsilon})\) by the count of nonblank positions, except for the exponentially unlikely placement event. Exceptional terms of order \(K e^{-cK}\) may be added to the bound. Choosing \(\epsilon_0\) small gives \(E_j X_{j+1}\le a X_j+C J_j/H+O(K e^{-c K})\) for some fixed \(a<1\). Killing at exit or using the superpolynomial exit estimate gives
\[
         E X_j \le C(a^j+\sigma_K^j/H).                  \tag{7}
\]
In particular the expected number of fresh origins from round T through \(n_K-L\) is \(O(a^{T-1}+\sigma_K^{-L})\) by the bound \(C X_j\) on new acquisition counts. These estimates do not discard incomplete descendants of J.

**Before the growth window.** Existing complete offspring can receive pooled nonblanks with conditional expected count bounded by \(C J_j(J_j+S_j)/K\) outside the rare placement event. The single-group concentration proof with **fixed** boundary \(B H\) for J gives proportional single bounds \(B' H\) up to that exit, except with probability \(O((1+\log K)e^{-cH})\). For \(j\le n_K-L\) the probability of such a J exit is \(O(\sigma_K^{-L}/B)\), and the expected number of pooled nonblanks to existing complete offspring up to the exit or the cut is \(O_B(\sigma_K^{-L})\), by the first moment estimate. The same truncation bounds apply to the earlier \(K^\xi\) window. At early fixed times new origins' marks have the G1 mixture. For later ones use (7) to exclude additional births up to the cut. There is no other deviation from the thinned branching law affecting complete descendants while every ticket is seated. This supplies the comparison to the cut by taking first a large T, then a large L after the fixed-window limits. The error estimates are unconditional.

Branching from time T onward can use \(w_K\) instead of w. To see convergence of the resulting rescaled families, the martingale tail in [G1](assembly.md) has second moment bounded uniformly by \(C(\inf\sigma_K)^{-j}\) after j generations for large K. The second eigenvalue after scaling is independent of \(w_K\). Thus projection onto the Perron vector holds in mean square uniformly at large ages. At each fixed age one couples the finite trees as the parameters converge. The martingale limits therefore converge in law jointly with their positive indicators, using the explicit continuous survival probabilities and absence of negative values. More explicitly, truncate the indicator outside \([0,\varepsilon]\), use convergence of the atoms at zero, then let \(\varepsilon\downarrow0\) through continuity points. Finite-age survival of eventually doomed trees at a diverging age vanishes in probability by comparing to each fixed age and then increasing it. The absence of positive atoms follows by the same independent-sums argument as G1.

**No missed late establishments.** At a sufficiently large fixed T the probability that the limiting comparison has no surviving family but has some complete carrier at T is arbitrarily small. For finite K on a path with \(J_T=0\), apply the contraction for X before the next origin or the single-group exit. At all future times with J still zero, the exceptional bound can be absorbed into \(C e^{-c' K} X\), since X vanishes only at extinction and otherwise is at least a fixed multiple of \(1/K\). Sum the stopped geometric bound. The expected number of first new origins up to the exit, and the probability of crossing either single-group boundary before such a birth, are bounded by a constant times \(E X_T\), up to the negligible probability of an earlier exit. For the exit use the next-step expectation **including** the exit census, whose X is bounded away from zero there. The bound vanishes by (7) after sending T to infinity. A hit before fixed T has vanishing probability since J is tight. This excludes a nonzero extra probability from the infinite future on failed comparisons.

**Single groups and late births.** On each fixed window offset the bare fraction tends to zero by (7). Single groups divided by H are tight by the same bound. A bounded number of new acquisitions, public contacts or informative pooled marks cannot affect the scaled J evolution over finitely many rounds. The thinned mean matrix propagates each early mass deterministically. The scaling at the cut, finite-window approximation with fresh future draws and subsequent removal of the cut are as in [G2](public-use.md). In particular (2) follows by looking on a fixed window, using absence of positive atoms, and widening the window. The smaller threshold is handled identically, with no late origins in its fixed window by (7). On paths with a growing family that threshold precedes every fixed offset at root scale with probability tending to one.

To justify (4), mark a single group by its most recent early complete source, if any. On a fixed window, switches between singles and bare-to-single inputs are negligible after dividing by H. The remaining recursions have bounded conditionally independent outputs per parent before placement corrections. The latter change \(o_p(H)\) counts, by truncating J and singles at fixed large multiples of H and using the conditional marked-position bound. The resulting linear single-group recursions have factors \(wg\) and \(w A\) on their persistent components. The forcing from the scaled J population is \(e y_{kj}\) for W and \(e y_{kj}\pi\) for the two reader components. Substitution gives (4). Equivalently truncate these recursions a fixed number L of steps back in the window. The initial single mass there has limiting expected size at most \(C\sigma^{-L}\) times a fixed offset factor, by (7), so no homogeneous component remains as L increases. Single sources outside the early families have vanishing scaled contribution. Descendants of origins newly born in a fixed window are tight before scaling and cannot form further new origins there with appreciable probability.

Conditional on leading margin counts in each fixed round, the rare new completions by these singles converge to Poisson arrivals by independent acquisition. Reserved and pooled W acquisitions have the appropriate proportions, and the identity of an R-origin reader is retained. Fresh complete-origin marks arriving by pool are blank with probability tending to one. For finitely many such arrivals, later complete descendants can be run as independent b-thinned trees over this bounded period. Their events can use independent limits even jointly with the G2 Poisson contacts. Conditional on placement marginals, the latter use the uniform matching factorial identity with scaled margins \(b(\rho-r_*)y_{ij}\) and \((1-r_*)y_{kj}\). The subsequent independent acquisition of a rare new pair among singles has conditional limiting intensities unaffected by any bounded number of such matches. The probability of a contact using a new complete origin on that fixed window tends to zero. As in G2 the future scaled counts do not depend on the bounded interactions. This proves the finite-window thinning calculation. Widening the window is justified by (7) and the geometric tail of immigration in the comparison. The stop rule removes all those new acquisitions. This completes the argument for (3)–(6).

## Three loss regimes

* If \(\delta_K=\omega/H\), then \(\sigma_K^{\lfloor\log_\rho H\rfloor}/H\) and \(\rho^{\lfloor\log_\rho H\rfloor}/H\) have the same subsequential limits. Using the literal \(\sigma_K\), single retentions and moment formulas at finite K is a proposed correction only. No second-order accuracy is asserted.
* If \(\delta_K=1-\exp(-\beta_L/(2\log_\rho H))\), then \(\sigma_K\to\rho\) and at the original date \(t=\lfloor\log_\rho H\rfloor\) the limiting amplitude relative to the no-loss case is multiplied by \(e^{-\beta_L}\). The date differs from the modified center by a bounded number of rounds. Thus the mean number of public contacts acquires the factor \(e^{-2\beta_L}\) and the centered repeated-use moment \(E(W^2-N)\) for uniform offsets the factor \(e^{-4\beta_L}\). The probability of attaining the root target is unchanged in the limit. This distinction follows from the calendar scale. It is not an assumed effect of loss on communication.
* If \(\delta_K\equiv\delta>0\) within the stated growing regime, (1)–(6) all use \(w=1-\delta\). Despite convergence of relative sizes the terms in (5) need not vanish. The claim concerns the two stated acquisition rules, a diverging capacity and a one-round common substrate. It does not identify loss or natural recovery rates from empirical data.
