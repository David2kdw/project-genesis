# Extinction scales in a self-written environment

An asymptotic result for the [finite renewal law](finite.md). The word "environment" below includes the **relative sign of the last record**, which depends on the cohort's decisions. These are model-specific mathematical arguments for scrutiny, not peer-reviewed claims of priority. Random logistic growth subject to demographic and environmental noise has a substantial literature. See [comparisons and reading levels](../../literature/notes/extinction.md).

## Claim and domain

Keep the monomorphic, one-record, one-context process with fixed finite \(H>L>0\), \(1/2<u<1\), \(0\le x\le1\), writing by output, uniform action or external reference and \(0<\alpha=q+e-2qe<1\). All parameters except capacity K and starting size are **independent of K**. There is no seeding, policy change, external catastrophe or perfect backup. Write \(j=G,B\), \(p_G=u+(1-u)x,\ p_B=(1-x)u,\ y_j=L+(H-L)p_j\), and \(\eta=\min(\alpha,1-\alpha)>0\). Every next sign has probability at least \(\eta\) even conditional on the current actions and recruitment.

Let \(P_{jG}=\alpha+(1-2\alpha)b(p_j)\), \(P_{jB}=1-P_{jG}\), where \(b(p)=Hp/(L+(H-L)p)\), p or 1 respectively. P is the transition matrix in the **large, rarefied** cohort limit. In a finite cohort it need not describe the sign process. Write \(\pi P=\pi\), \(g=\sum_j\pi_j\log y_j\). Let \(\tau\) denote first loss from \(N_0\ge zK\), any fixed \(z>0\) for feasible starting sizes, and either initial sign. A fresh empty register is also admissible.

For \(g>0\) there are three regimes.

| If the bad-sign multiplier is | Expected lifetime | Condition on typical times |
|---|---|---|
| \(y_B>1\) | \(\log E\tau=\Theta(K)\) | \(\log\tau\) lies between positive constant multiples of K with probability tending to one |
| \(y_B=1\) | \(\log E\tau=\Theta(K^{1/3})\) | same assertion with \(K^{1/3}\) |
| \(y_B<1\) | \(E\tau=K^{s_*+o(1)}\) | \(\log\tau/\log K\to s_*\) in probability |

The exponent is the unique positive solution of
\[
\rho\!\left(\operatorname{diag}(y_G^{-s},y_B^{-s})P\right)=1.
\]
Here \(\rho\) is spectral radius. The statements about the **order of the mean** also hold for a single founder, with no high-probability assertion in that case. If \(g\le0\) and \(y_B<1\), the polynomial exponent of the mean is zero. The latter bound does not resolve logarithmic factors. The degenerate case \(y_B=y_G=1\) is outside these claims.

For example, the boundary \(x=(\mu-1)/[(H-L)u]\), where \(\mu=L+(H-L)u\), is meaningful if it is in [0,1] and g is positive there. It can lie **below** both infinite-cohort benchmarks. An entire class of high-reliance strategies can maximize neither longevity nor resistance to a rare mutant at the same time. No cosmic frequencies follow.

## Ingredients

Constants below may depend on fixed parameters but not K. Consider a transition from \((n,j)\) to \((M,J)\), with correct count c and intensity A. Generate the next sign even on the last transition to zero. The extra sign is only a bookkeeping device. Conditional on c the sign and recruitment are independent.

1. \(A\) is a sum of n independent bounded variables of mean \(y_j\), and \(M\mid A\) is binomial with mean \(K(1-e^{-A/K})\). For large n with \(n/K\to0\), \(M/n\to y_j\) in probability. For all \(1\le n\le K\) the conditional mean of M is at least \(n(1-e^{-L})\), by concavity. A multiplicative binomial tail bound gives \(\Pr(M<cn)\le e^{-c'n}\) for suitable positive c and \(c'\) independent of j and K. Hence for any fixed \(s>0\) and positive vector h,
\[
 E[(M\vee1)^{-s}h_J]/n^{-s}\ \longrightarrow\ y_j^{-s}(Ph)_j
 \quad (n\to\infty,\ n/K\to0).
\]
Indeed the contribution on the small tail is bounded by \(n^s\max h\,e^{-c'n}\). Elsewhere bounded convergence in probability and convergence of \(b(c/n)\) suffice, without assuming independence of M and J given the starting state. For all \(n\ge\delta K\), any fixed \(\delta>0\), the unscaled expectation is \(O(K^{-s})\).

2. Any strict inequality from this limit holds uniformly on \(n_*<n<\delta K\) by taking \(n_*\) large and \(\delta>0\) small. Otherwise a sequence of violations with \(n\to\infty,n/K\to0\) could be chosen.

3. It is possible to force the next sign to be bad by a state-independent event of probability \(\eta\) on a fresh uniform random number, independently of all count innovations. Repeating this event for l steps costs \(\eta^l\). The coupling orders the bad interval first. It does **not** condition action counts on the actual occurrence of a bad sign. We may continue generating uniforms after loss.

4. For \(0<\lambda\le1\),
\[
 E e^{-\lambda M}
 \le \exp\{-\lambda n y_j + C(\lambda n^2/K+\lambda^2 n)\}. \tag{1}
\]
In fact, \((1-p+p e^{-\lambda})^K\le e^{-Kp(1-e^{-\lambda})}\) for \(p=1-e^{-A/K}\). Use \(Kp\ge A-A^2/(2K)\), \(Kp\le A\le Hn\), and \(1-e^{-\lambda}\ge\lambda-\lambda^2/2\). Averaging \(e^{-\lambda A}\) costs a term at most \((H-L)^2\lambda^2 n/8\) in the log by the bounded-variable moment inequality.

## Supercritical even with a wrong sign

If \(y_B>1\), choose \(0<d<z\) small enough that \(1-e^{-d y_B}>d\). For all \(n\ge dK\) and either sign, the next count stochastically dominates the result for \(\lceil dK\rceil\) carriers in B. Couple actions by a common uniform per carrier and add attempts monotonically. Bounded-sum and binomial concentration then give \(\Pr(M<dK)\le C e^{-c K}\). A union bound protects the process until \(e^{cK/2}\) with probability tending to one. The uniform one-step loss probability at least \(e^{-HK}\) gives the mean and upper-tail bounds.

## Boundary with critical bad growth

Suppose \(y_B=1<y_G\).

**Upper bound.** Let \(m=\lceil K^{1/3}\rceil\). Force the common bad state for 2m successive renewals, allowing one preparation step from any initial sign. Under this forcing, \(E[A\mid n]=n\). Concavity and the inequality
\[
 1-e^{-z}\le z/(1+z/2),\qquad z\ge0
\]
give \(E N_{t+1}\le E N_t/(1+E N_t/(2K))\). The inequality follows by differentiating \(z-(1+z/2)(1-e^{-z})\). Thus after m renewals, \(E N_m\le2K/m\). With probability at least 1/2 there are at most \(4K/m\) carriers.

For the next m forced renewals ignore crowding to dominate the counts by independent branching families, one per surviving carrier. Each parent has mixed Poisson offspring, with parameter V equal to H or L and \(EV=1\). The chance \(r_t\) that a single family survives t renewals satisfies
\(r_{t+1}=1-Ee^{-Vr_t}\le1-e^{-r_t}\le r_t/(1+r_t/2)\).
Consequently \(r_m\le2/m\). All families can die with probability at least \((1-2/m)^{4K/m}\) for large m. Including the forcing event, each block of \(2m+1\) steps has conditional loss probability at least
\(\eta^{2m}(1-2/m)^{4K/m}/2\ge e^{-C K^{1/3}}\).
Geometric domination proves the upper bounds.

**Lower bound.** Write \(b=K^{1/3}\). Use
\(f(n,j)=h_j e^{-\lambda n}\), with \(h_B=1,\ h_G=1/2,\ \lambda=\varepsilon/b\).
In the strip \(b^2<n<2b^2\), the ratio \(E f(M,J)/f(n,B)\) starting in B is at most
\[
 (1-\eta/2)\exp\{C(4\varepsilon+2\varepsilon^2)\}.
\]
Here the factor \(1-\eta/2\) holds even conditional on M and A. Take \(\varepsilon>0\) fixed and small enough to make this product less than one. Starting in G, (1) bounds the ratio by twice the same exponential term without \(1-\eta/2\) and with extra factor \(e^{-\varepsilon(y_G-1)b}\). It is below one for large K. For \(n\ge 2b^2\) compare monotonically to the bad-sign case at \(\lceil2b^2\rceil\) in (1). This gives \(E f(M,J)\le C'e^{-2\varepsilon b}\).

Stop on first reaching \(N\le b^2\). Up to any integer t the stopped expectation is bounded above by the initial value plus \(t C'e^{-2\varepsilon b}\), by conditioning one step at a time. On hitting, f is at least \(e^{-\varepsilon b}/2\). The initial value is at most \(e^{-2\varepsilon b}\) for large K. Hence the chance of hitting by t is at most \(C''(t+1)e^{-\varepsilon b}\). Take \(t=\lfloor e^{\varepsilon b/2}\rfloor\). This proves the matching order.

## Subcritical bad growth and positive average log growth

Suppose \(y_B<1\) and \(g>0\). Write \(R(s)=\rho(D_sP)\), \(D_s=\operatorname{diag}(y_j^{-s})\). Positive matrices have a simple positive leading eigenvalue with positive right eigenvector \(h(s)\). Here this also follows from the quadratic formula. The log of R is convex. Indeed \(\pi(D_sP)^t\mathbf 1\) is the moment generating function of \(-\sum_{k=0}^{t-1}\log y_{J_k}\) under the limiting stationary chain. Its log divided by t is convex by Hölder and tends to \(\log R(s)\) by comparison with a positive eigenvector. We have \(R(0)=1\), \(R'(0)=-g\) by differentiating at the stationary vector, and \(R(s)\ge P_{BB}y_B^{-s}\to\infty\). Thus exactly one positive root exists. In particular, the exponent depends on **transition probabilities**, not just the stationary mean.

Define \(f_s(n,j)=(n\vee1)^{-s}h_j(s)\) and stop on the first step at which \(n\le n_*\) or \(n\ge\delta K\). For any fixed pair \(0<r<s_*<s\), ingredients 1 and 2 give constants \(0<\beta<1<\gamma\) and a common strip \(n_*<n<\delta K\) where
\[
 E f_r(M,J)\le\beta f_r(n,j),\qquad E f_s(M,J)\ge\gamma f_s(n,j). \tag{2}
\]

**Upper bound on early loss.** Stop \(f_r\) only on \(n\le n_*\). From counts \(\ge\delta K\), \(E f_r(M,J)\le C K^{-r}\). From the intervening strip the expected increment is negative. Starting from \(N_0\ge zK\), the probability of reaching the low set by t is at most \(C'(1+t) K^{-r}\), since \(f_r\) there is bounded below by a positive constant. Let \(r\) approach \(s_*\) from below to obtain the lower lifetime bounds.

**Lower bound on the probability of a successful downward excursion.** Let U be the two-sided strip exit time. When starting inside, discarding paths on exit in (2) gives
\[
 \Pr(U>t)\le C K^r \beta^t.
\]
The stopped \(f_s\) is a bounded submartingale, so \(E f_s(N_U,J_U)\ge f_s(N_0,J_0)\). At the high exit the value is at most \(\max h(s)(\delta K)^{-s}\). Choose a fixed \(a\in(0,\delta)\) so small that \(\min h(s)a^{-s}\ge2\max h(s)\delta^{-s}\). For any starting point \(n_*<n\le aK\), the low exit has probability at least \(c K^{-s}\) by bounding its value by \(\max h(s)\). Choose \(t=C_1\log K\) large enough that the probability of still being inside is \(o(K^{-s})\). Starting at \(n\le n_*\) already suffices.

**Uniform preparation.** From anywhere, first force a preparation step yielding B, then enough bad-sign renewals l that \(y_B^l<a/2\). The required sign events have probability \(\eta^l\). Under this forcing count expectations contract by at least the factor \(y_B\) each of those l steps, since \(K(1-e^{-A/K})\le A\). Thus \(N\le aK\) with conditional probability at least 1/2. At a low exit one further step has probability at least \(e^{-Hn_*}\) of total loss. Combining the bounds, from every starting point there is probability at least \(c'K^{-s}\) of loss within \(O(\log K)\) steps. Repeated blocks give \(E\tau\le C K^s\log K\), with the same bound on order in probability by Markov's inequality. Taking s arbitrarily close to \(s_*\) proves the claimed exponents.

## Starting with one founder

When \(g>0\), there is a small \(r>0\) with \(R(r)<1\) in **all three** cases. The first inequality of (2) holds on an appropriate strip. Starting from a fixed sufficiently large count m within that strip, the chance of a low exit before reaching \(\delta K\) is at most \(C m^{-r}<1/2\) by the stopped nonnegative supermartingale. The strip is left almost surely by the finite-capacity absorption bound. From one carrier the probability of reaching exactly m in one renewal is bounded below for large K. The distributions given either action converge to Poisson laws with means H and L, both positive. Thus a fixed positive fraction of trajectories can enter the macroscopic regime, which suffices for the lower bound on the **mean**. The upper bounds in the three proofs were uniform over initial states. Early failure has nonvanishing probability. A statement about the median requires more information.

## Nonpositive g

If \(g\le0\) and \(y_B<1\), then \(R(s)>1\) for every \(s>0\) by convexity of its log, its divergence at infinity and analyticity (no constant interval). The second inequality of (2) holds for any small \(s>0\). On the strip, \(f_s\ge cK^{-s}\). Summing the expected increments until exit gives \(EU\le C K^s\) uniformly in starting points, since the stopped value is bounded. The previous low-exit probability bound and uniform preparation still apply. In each trial prepare, attempt a strip exit if needed from \(n\le aK\), and take a possible final loss step when low. Start a new trial on failure. Each trial has conditional expected length at most \(C' K^s\) and conditional success probability at least \(c'K^{-s}\). Summing over the probability of reaching each trial gives \(E\tau\le C''K^{2s}\). Since \(\tau\ge1\) and s is arbitrary, the log exponent is zero.

For a fresh register, a starting population of order K still has order K after its first renewal with probability tending to one by the uniform lower-tail estimate. The single-founder argument also allowed either initial action. This completes the treatment of the initial state.

## What would break the result?

A fixed independent probability d of complete destruction each visit gives \(E\tau\le 1/d\), overriding every growth regime above. A guaranteed reserve could make zero inaccessible. K-dependent noise or an ability to choose the policy after seeing the true state can invalidate the uniform bounds. Long registers need not have a strictly positive one-step probability of moving to an arbitrary sign configuration. Several adverse steps may lower the chance of a further adverse step, or make such a run impossible. With a growing number of independent subgroups the probability of collective failure may itself shrink with K. None of these alternatives is excluded for actual civilizations.
