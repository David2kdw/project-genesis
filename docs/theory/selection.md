# What a collection of successful histories can and cannot identify

This chapter gives mathematical results about a sampling scheme. Success is a first visit to a chosen set. The word carries no claim about moral value, complexity, typicality, observer identity or extraterrestrial frequencies.

## 1. A constructive ambiguity on graphs

Let a finite time-homogeneous jump process start from a fixed state s. Stop it on first entry into A (target). Let B include all states from which A is unreachable. Any closed class avoiding A lies in B. The remaining states V are transient in this stopped process. Assume \(0<p_s<1\), with \(p_i=P_i(\tau_A<\infty)\). Use row generator Q and distinguish channel labels even for parallel edges. On A, p is one. On B, p is zero. On V,

\[
Q_{VV}p_V=-Q_{VA}{\bf 1}.
\]

For any \(k>0\) define \(h_i=1-p_i+kp_i\) and multiply each channel rate \(r_{ij}\) by \(h_j/h_i\). Harmonicity \(Qh=0\) implies that the total rate out of each state is unchanged. Thus the likelihood ratio between the new and original process, for a path starting at s and ending at x, is

\[
 \prod_{i\to j\text{ along path}}\frac{h_j}{h_i}=\frac{h_x}{h_s}.
\]

The exponential waiting factors, including a last right-censored interval, cancel. **Every** successful path has likelihood ratio \(k/h_s\). For paths ending in B it is \(1/h_s\). Hence the eventual hit probability becomes \(kp_s/(1-p_s+kp_s)\), ranging over (0,1), while the complete path law given success is unchanged. For every finite deadline t the probability of success by t is also multiplied by \(k/h_s\). Its odds at t are generally **not** multiplied by k. These conclusions include branching, losses, loops, repeated origins and arbitrarily precise dates.

This is an application of the **Doob h-transform**, not a newly discovered stochastic identity. See Chetrite & Touchette, [arXiv:1405.5157v3](https://arxiv.org/abs/1405.5157v3), §IV, Eqs. 78, 85 and 88–94. The broader question of walks sharing bridges is discussed by Conforti & Léonard, [arXiv:1505.01323v2](https://arxiv.org/abs/1505.01323v2). Their endpoint-bridge setting is not required for this proof.

**Observation.** Any additional common sampling weight on successful paths, including choosing only early arrivals, and any common probabilistic measurement of them preserve the equality after renormalization. A recorded transition *rate*, rejected transition clock or random draw in a simulation log is privileged information. Inhabitants are not assumed to observe these. Selection by a different event, a known denominator of failures, a measurement of a hazard, or subsequent evolution governed by different laws can break the result. Earlier histories still agree if the same continuation is attached at first hit.

**Scope.** There is no proof that every pair of evolutionary models is equivalent. If paths start from a known mixture \(\pi_i\), selected origins are weighted by \(\pi_i p_i\). The transformation also weights each component by \(k/h_i\). The resulting distribution can change. If transition rates are externally tied across states, the transformed model may violate those ties. The transformation of competing risks can make environmental closure depend on capabilities. Section 2 addresses that objection in one restricted setting.

## 2. What if there is one external clock?

Consider successful histories without a retrospective time cutoff. In the absence of closure let U be the first hitting time, possibly infinite. The independent closure time C is exponential with rate d. Write p for \(P(U<C)\), q for \(P(U<\infty)\), and g for the law of \(\tau=U\mid U<C\). The observation equation as measures is

\[
p\,g(dt)=e^{-dt}\,P(U\in dt),\qquad
p=\frac{q}{M(d)},\quad M(d)=E_g[e^{d\tau}].
\]

An independently calibrated survival curve \(S_C(t)>0\) gives the same identity with inverse weights \(1/S_C(t)\). For q=1 and known S this recovers the probability in principle. **Both assumptions matter.** An unknown fraction of worlds with no possible hit can shrink p arbitrarily. Conditioning additionally on \(U\le T\) replaces q by \(P(U\le T)\) and p by the probability of timely success, not eventual success. Unknown late mass is then invisible. An exposure curve with zeros has the same problem beyond its support.

### A family that keeps closure state-independent

Let K be the generator observed in successful trajectories, stopped at A, where all starts in V reach A almost surely. It can be obtained from Q by restricting to positive-p states and using h=p. Let R be its subgenerator on V and \(b=K_{VA}{\bf 1}\). For

\[
0\le d<\alpha=-\max \operatorname{Re}\operatorname{eig}(R),
\quad
m_V(d)=-(R+dI)^{-1} b,\qquad m_A(d)=1.
\]

These components are the exponential moments from each start, by integrating \(\exp[(R+dI)t] b\) from zero to infinity. For the threshold at a particular start use its reachable transient block. Within the implementation the bound is for all viable states. The matrix identity gives \(\sum_{j\ne i}K_{ij}m_j/m_i=-K_{ii}-d\). Restore all viable rates as \(K_{ij}m_j/m_i\) and add a single edge of rate d from every viable transient state to a failure sink. No additional sterile subpopulation is used. The total exit rate is unchanged. Along successful paths the product telescopes to \(1/m_s\), so the successful process remains K, yet p varies. If the slow block is accessible, \(m_s\to\infty\) as d approaches the boundary. Common closure rates **within** a model thus do not by themselves restore identifiability **between** models.

There is also a uniqueness statement within this tightly specified class. For any viable i the path identity above implies \(p_i=1/m_i\) when q is one there. The conditional transition rates are \(K_{ij}=Q_{ij}p_j/p_i\). Therefore knowing d and K on all visited states recovers all viable transition rates plus total closure hazard. It cannot recover the split among unobserved failure mechanisms, labels of invisible states or transitions after the mark. A known d but **unknown** q generally gives only the upper bound \(p\le1/M(d)\).

### Statistical cost of calibration

The empirical inverse \(\widehat p=1/\overline{w}\), \(w=\exp(d\tau)\), is consistent for q=1 with full uncensored successful observation. Jensen's inequality makes the finite-sample estimate upward biased except in degenerate cases. For an accessible slow block the weight's second moment diverges when \(2d\ge\alpha\), even for \(d<\alpha\). The estimator itself stays in [0,1], but a routine standard error derived by treating the weights as finite-variance samples then lacks its justification. A correct parametric model for the tail can help. It is extra information. Moment estimates from a finite retrospective collection should not be mistaken for exact recovery.

## 3. Ordered events and permissive conditions

A deliberately different illustration uses n ordered events and a common deadline T. A pure-birth sequence with successive rates \(nr,(n-1)r,\ldots,r\) has the same jump times as the order statistics of n independent exponential clocks of rate r. This follows from the exponential race and memorylessness. The probability of completing by T is \((1-e^{-rT})^n\). Among completions the clocks have the distribution of n independent draws truncated at T, sorted. Another model can draw n permissive thresholds with precisely this truncated law, with an immediate change when each opens. Its completion probability is one. The equality of conditional histories is exact by construction. This particular threshold law is chosen to exhibit ambiguity, not inferred from geophysics.

For the more restrictive comparison of **equal** sequential rates r to independent uniform threshold times, equality is only asymptotic. Scale time to [0,1], put \(z=rT\), and write x for the final normalized time. Relative to the uniform ordered law G, the successful equal-rate law H has density

\[
\frac{dH}{dG}=\frac{e^{-zx}}{Z(z)},\qquad
Z(z)=n\int_0^1 u^{n-1}e^{-zu}\,du.
\]

The common conditional distribution of the earlier n−1 events given x holds all their dates uninformative for this **specific pair**. The success probability is \(z^n Z(z)/n!\). The single-history total variation distance is the difference of the two final-time CDFs at \(x_*=-\log Z/z\), where the likelihood ratio crosses one. The KL divergence \(D(H\Vert G)=-z E_H[x]-\log Z\) tends to \(z^2\operatorname{Var}_G(x)/2+O(z^3)\). With m independent histories and equal prior odds the best classification accuracy is bounded by \((1+\min(1,\sqrt{mD/2}))/2\) by Pinsker's inequality. This is an upper bound, not achieved accuracy. The final-time distribution has mean n/(n+1) under G. The n+1 gaps including boundaries are uniform on a simplex, so any one has coefficient of variation \(\sqrt{n/(n+2)}\). Regularity of the mean positions is a weak visual guide to individual histories.

These toy arguments do not decide between the specific planetary scenarios of [Watson and Mills et al.](../../literature/notes/selection.md). They identify where to look for information outside selected dates.
