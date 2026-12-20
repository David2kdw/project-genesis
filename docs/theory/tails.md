# Rare routes, truncated histories and sharp rates of estimation

The following arguments concern what can be learned from a specified sampling scheme. They give counterexamples and conditional statistical limits, **not** rates of alien life. They use standard weighted sampling, exponential clocks, total variation, truncation and two-point arguments. No priority is claimed for the mathematics. See [precedents and reading levels](../../literature/notes/selection.md).

## Setup

Time U to reach a predeclared mark in a world that would remain open indefinitely is nonnegative and finite almost surely. A known, independent exponential clock C of rate \(d>0\) closes the world. Observe **n independent successful worlds**, each drawn from the conditional law given \(U<C\). There is no count of the attempts that led to these n worlds. Unless explicitly stated, observation reaches the hit, with no further age cutoff. Write \(p=P(U<C)\). Let g denote the successful time distribution. As [derived earlier](selection.md), \(p^{-1}=E_g e^{d\tau}\). Identifiability with exact knowledge of g says little about accuracy uniformly over unknown dynamics.

## Proposition 1 · Even a known four-state graph is insufficient for a uniform guarantee

Use two transient states s and h, and absorbing success and closure states A and B. All transient states have the same known closure rate 1. For \(0<\varepsilon<1\), set the remaining rates to

| Process | s → A | s → h | h → A |
|---|---:|---:|---:|
| F | \((1-\varepsilon)/(1+\varepsilon)\) | \(2\varepsilon/(1+\varepsilon)\) | 1 |
| S | \((1-\varepsilon)/10\) | \((9+\varepsilon)/10\) | \(\varepsilon/9\) |

The label h is visible in every complete trajectory that visits it. Neither process requires an intrinsically sterile class. Direct conditioning gives \(p_F=1/[2(1+\varepsilon)]\) and \(p_S=1/20\). In both successful samples the first wait is exponential with rate 2, the probability of a detour through h is ε, and only the detour duration differs. Its rate is 2 in F and \(1+\varepsilon/9\) in S. These facts also follow by multiplying each viable transition by the ratio of target and source hit probabilities.

For n observed paths the no-detour component has exactly the same law and mass \((1-\varepsilon)^n\) under F and S. The total variation of the product laws is at most \(1-(1-\varepsilon)^n\). Even if both laws are given to the investigator, equal-prior testing accuracy is at most \(1-(1-\varepsilon)^n/2\). The minimax expected absolute error for estimating p is at least

\[
\frac{p_F-p_S}{2}(1-\varepsilon)^n.
\]

Indeed, integrate the sum of the two absolute errors against the common part of the two laws, use the triangle inequality and divide by two. Taking \(\varepsilon=o(1/n)\) leaves the lower bound tending to 0.225. This is a worst-case statement about a **sequence of alternatives**, compatible with consistency for each fixed ε. An external lower bound on rates or an informative record of failures changes the problem.

**Exact test.** Conditional on j detours the log likelihood ratio F versus S is \(j\log(a/b)-(a-b)W\), where \(a=2\), \(b=1+\varepsilon/9\), and W is the sum of their durations. W is gamma with shape j and the corresponding rate. With \(w_j=j\log(a/b)/(a-b)\), the distance equals

\[
\sum_{j=1}^n P(\mathrm{Bin}(n,\varepsilon)=j)\,[P(j,aw_j)-P(j,bw_j)],
\]

where \(P(j,x)\) is the unit-rate gamma CDF. The code sums up to a binomial upper quantile and reports the omitted mass as a bound on the residual before floating-point error.

## Proposition 2 · A tail bound yields an honest finite-sample interval

Suppose independent information gives \(P(U>L)\le\rho\) for a prespecified L. This is an **intrinsic** tail probability in worlds kept open. It cannot be read off the selected histories. Let \(W_L=e^{d\min(\tau,L)}\) and \(m_L=E_g W_L\). Then

\[
p m_L=P(U\le L)+E[e^{-d(U-L)}; U>L]\in[1-\rho,1].
\]

For error probability δ let \(r=(e^{dL}-1)\sqrt{\log(2/\delta)/(2n)}\). With probability at least \(1-\delta\), by the bounded-variable concentration inequality of Hoeffding,

\[
 \frac{1-\rho}{\overline W_L+r}\le p\le
 \frac{1}{\max(1,\overline W_L-r)}.
\]

For k prespecified caps use δ/k at each cap and intersect. The union bound requires no independence across caps. An empty intersection should be reported. It can indicate bad assumptions or a simultaneous coverage failure. Observations already truncated by a hard deadline require a different normalization.

## Proposition 3 · A nonparametric precision limit

Let \(\mathcal F(B,\gamma)\) contain **all** probability laws of U on \([0,\infty)\) with \(P(U>t)\le B e^{-\gamma t}\) for \(t\ge0\), where \(B\ge1,\gamma>0\) are fixed. Here the observations are just n selected times. Extra labels that are deterministic functions of those times cannot help. This larger class is not restricted to finite-state chains. Let

\[
R_n=\inf_{\widehat p}\sup_{F\in\mathcal F(B,\gamma)}
 E_{g_F^{\otimes n}}|\widehat p-p_F|.
\]

With B, d and γ held fixed, as n tends to infinity,

\[
R_n\asymp
\begin{cases}
 n^{-\gamma/(\gamma+d)}&\gamma<d,\\
 \sqrt{(\log n)/n}&\gamma=d,\\
 n^{-1/2}&\gamma>d .
\end{cases}
\]

The constants can depend on all three fixed parameters. The result requires a bound on the tail **before** selection. It is not an adaptive guarantee when γ is unknown.

### Upper bound

Take \(L=\log n/(\gamma+d)\) and estimate \(1/\overline W_L\). For \(t_0=\log(2B)/\gamma\), the uniform lower bound \(p\ge e^{-dt_0}/2\) follows by considering hits by \(t_0\). The reciprocal function is 1-Lipschitz on \([1,\infty)\). By the previous result the bias in approximating \(1/p\) by \(m_L\) is at most \(B e^{-\gamma L}/p\). Also

\[
E_g W_L^2\le \frac{E_F e^{d\min(U,L)}}p
  \le \frac{1+Bd\int_0^L e^{(d-\gamma)t}dt}{p}.
\]

The first inequality follows by multiplying the squared weight by the sampling probability \(e^{-dU}\). Bound the mean absolute sampling error by the square root of this second moment divided by n under the square root. Adding the two terms gives the three stated orders.

### Lower bound when γ is smaller than d

Compare U identically zero with a law putting mass \(a=e^{-\gamma L}/4\) at L and the rest at zero. Both obey the envelope even at B=1. The gap in p is \(a(1-e^{-dL})\). The second selected distribution puts mass \(ae^{-dL}/p\) at L. The product distance is at most \(nae^{-dL}/p\le1/3\) since \(p\ge3/4\). The same absolute-error bound as in Proposition 1 gives the required rate.

### Lower bound when γ is larger than d

Take the same two-point support but fix \(L=\log(2)/\gamma\), and compare masses \(a=1/4\) and \(a+c/\sqrt n\) for small fixed c. The envelope holds. The selected success-at-L parameter is \(u(a)=ae^{-dL}/(1-a+ae^{-dL})\). It is smooth and bounded away from zero and one in a small neighborhood of 1/4. Thus the one-sample chi-square divergence \((u'-u)^2/[u(1-u)]\) is at most \(C_1 c^2/n\). The n-sample divergence is at most \(e^{C_1 c^2}-1\) by independence. Taking c small gives distance strictly below one by Cauchy–Schwarz, while the gap in p is a positive constant times \(n^{-1/2}\).

### The logarithmic boundary γ=d

Rescale time so d=γ=1. Start with \(F_0=\mathrm{Exp}(1)\), so \(g_0=\mathrm{Exp}(2)\), \(p_0=1/2\). Under \(g_0\), \(W=e^\tau\) has tail \(x^{-2}\) for \(x\ge1\). Put \(b=\sqrt n\), \(V=\min(W,b)\), and \(\theta=c/\sqrt{n\log n}\), with \(c=1/4\). Let

\[
\frac{dg_1}{dg_0}=1-\theta(V-E_0 V),\qquad
dF_1=\frac{W\,dg_1}{E_1 W}.
\]

The first ratio is nonnegative for large n and integrates to one. Selecting \(F_1\) with probability \(1/W\) indeed gives \(g_1\). Since \(dF_1/dF_0\) is nonincreasing, \(F_1\) assigns at most as much mass to every upper tail as \(F_0\) (integrate on either side of the crossing at one). Both obey the envelope even at B=1. Direct integration gives

\[
E_0 V=2-1/b,\quad E_0 V^2=1+2\log b,\quad
\operatorname{Cov}_0(W,V)=2\log b-2+2/b.
\]

The one-sample chi-square divergence is \(\theta^2\operatorname{Var}_0(V)=O(c^2/n)\), so the product distance is bounded away from one by the same calculation as above. But \(p_1^{-1}=2-\theta\operatorname{Cov}_0(W,V)\). The gap in p is at least \(\theta\operatorname{Cov}_0(W,V)/4\), of order \(\sqrt{(\log n)/n}\). This completes the lower bound.

### Beyond an exponential clock

For a known, continuous, strictly decreasing survival function S with \(S(0)=1\), positive at every finite time and tending to zero, use cumulative hazard \(y=-\log S(t)\). This changes units without losing timing information. Independent closure now has unit exponential rate. The theorem applies to the tail in **cumulative hazard**, i.e. \(P(U>t)\le B S(t)^\gamma\) with the comparison made against 1. Unknown dependence of closure and onset, additional selection after the hit or zero exposure beyond a deadline invalidate this shortcut.

## Interpretation

The transition here is between rates of statistical learning about a probability, under an explicit sampling scheme. It is not a transition between kinds of civilizations. The nonparametric lower bounds do not show that any particular fitted, finite-dimensional, well-conditioned model is hard to estimate. The examples identify precisely what an assertion of precision buys by assuming a tail shape.

### Short checks of the inequalities used here

For a variable X in [a,b], the log moment-generating function of centered X vanishes with its first derivative at zero. Its second derivative is the variance under exponential tilting, bounded by \((b-a)^2/4\) since the mean minimizes mean square distance and the midpoint achieves that bound. Integrating twice gives \(\log E e^{u(X-E X)}\le u^2(b-a)^2/8\). Apply Markov's inequality to the product for n independent draws, optimize u on each side, and sum the tails to obtain \(2e^{-2nr^2/(b-a)^2}\). The zero-range case is deterministic.

For the Pinsker bound used in [the chronology comparison](selection.md), partition into the set where H's density exceeds G's and its complement. Jensen's inequality for \(x\log x\) shows that KL cannot increase under this partition. The resulting Bernoulli parameters differ by total variation. Bernoulli KL as a function of its first parameter x has curvature \(1/[x(1-x)]\ge4\) and a zero minimum at the second parameter, proving \(D\ge2\,\mathrm{TV}^2\). Endpoint cases follow by limits. KL adds under independent replication. Equal-prior testing accuracy is half the integral of the larger density, or \((1+\mathrm{TV})/2\).

For the chi-square bound, if r is the likelihood ratio under the first law then total variation is \(E|r-1|/2\le\sqrt{E[(r-1)^2]}/2\). For n independent observations \(E[(\prod r_i)^2]=(1+\chi^2)^n\).
