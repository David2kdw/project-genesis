# C1 · Counts and quiet intervals on the past light cone

Time is in years, length in light years and \(c=1\). Emissions propagate through flat static space. We ignore redshift, scattering, motion and amplification. One instrument receives an ideal class of signals from an exogenously selected region. An **origin** is a stochastic event, a **family** is a finite pattern of broadcasts attached to that event, and one count is one distinct broadcast detected. None of these is a definition of a civilization.

## 1. A first moment needs much less independence than a void probability

Write \(X_j(t)\) for the number of ongoing detectable signals at a fixed site j. If its one-time marginal is stationary then \(E X_j(t-r_j)=E X_j(t)\). Summing shows equality of simultaneous and retarded expectations, even with cross-site dependence, provided the same sources are eligible and the sum is integrable. Independence **across sites of their histories** plus stationarity makes the full one-time distributions equal. A sufficient weaker condition is invariance of the joint law under the particular shifts. Common time shifts alone do not imply it. At finite age, eligibility windows or a time-varying origin rate can change even the first moment.

Let \(N\) be the observed count, \(p_0=P(N=0)\), \(R=-\log p_0\), and \(\mu=EN\). For independent Bernoulli contributions of probabilities \(p_i\),
\[
  \mu=\sum_i p_i\ \le\ -\sum_i\log(1-p_i)=R .
\]
This is [Grimaldi 2017, Eq. 10](../../literature/notes/light.md). Additional information, for example equal probabilities and a fixed number of sites, can strengthen it. A Poisson count attains equality. In general \(1-p_0\le\mu\), with **no finite upper bound** at fixed \(0<p_0<1\), by putting all nonzero mass at any large integer. A measured null is one outcome, not knowledge of \(p_0\).

## 2. Families with Poisson origins

Origins form a homogeneous Poisson process of intensity \(\lambda\) on the real time axis. Each draws an independent mark F, a family, possibly including shared orientation, distance, failures and detection marks. Allow dependence within F. Broadcast i begins at age \(s_i\ge0\), lasts \(L_i>0\), and is at range \(r_i\ge0\). Relative to the origin its arrival interval is
\[
 I_i=[a_i,a_i+L_i),\qquad a_i=s_i+r_i.
\]
Keeping \(s_i\) unchanged and omitting \(r_i\) gives the simultaneous comparison. For visits at \(t_j\) count the pulse once if present on any visit. Its allowed origin dates form the union of \((t_j-a_i-L_i,t_j-a_i]\). Visits of length D with any positive overlap extend each right endpoint by D up to measure-zero boundary changes. A finite origin horizon intersects these sets. Let \(b_m(F)\) be the width of origin dates with exactly m distinct hits, \(m\ge1\). Assume \(E\sum_m m b_m<\infty\), and higher moments when used.

The marked Poisson process splits over disjoint sets of time and mark. Thus numbers of origins contributing m hits are independent Poisson variables of means \(u_m=\lambda E b_m(F)\). One can verify by conditioning on Poisson counts in finite time bins and assigning iid marks, then taking a time limit. It follows that
\[
 \log E z^N=\sum_{m\ge1}u_m(z^m-1),\qquad
 R=\sum_m u_m,\quad\kappa_j=\sum_m m^j u_m .
\]
Here \(\kappa_1=\mu\) and \(\kappa_2=\operatorname{Var}N\). Comparing coefficients after differentiating gives \(nP_n=\sum_{j=1}^n j u_j P_{n-j}\). This is a standard compound Poisson law. [Lacki (2024), §§2.4, 3.7 and 4.2](../../literature/notes/light.md) already treats hierarchical compound Poisson sampling, shared ancestry and null criteria in this setting. Here the mark is one entire time-resolved family. Within-family causal correlations can be arbitrary. For a deterministic inhomogeneous intensity replace each rate times width by its intensity integral. Conditioning on a shared random universe gives a **mixture of laws**, usually with a different void probability from averaging the marks independently.

For a single instant let \(W=|\bigcup_i I_i|\) and \(S=\sum_i L_i\) after any detection marks. Then \(R=\lambda E W\), \(\mu=\lambda E S\) and
\[
   \boxed{R\ \le\ \mu\ \le\ M R}
   \quad\text{if at most M broadcasts of one family can arrive together.}
\]
The lower bound follows term by term and reverses the independent-source inequality. Both ends are attained with disjoint pulses and synchronized arrivals respectively. This does not refute the independent-source result. Positive pairwise covariance alone is insufficient to justify assuming a Poisson family process. Even with no relay at all, a random common rate mixed over patches can yield \(R<\mu\) by Jensen's inequality. In finite interacting spatial systems **neither** ordering is guaranteed.

For independent pulse-level thinning with probability q of retention, use the substitution \(z\mapsto1-q+qz\) in the generating function. The new R is \(\sum u_m[1-(1-q)^m]\). With whole-family retention at the same q, R becomes \(q\sum u_m\), never larger, at the same new mean \(q\mu\). These marks are permanent across visits. A changing instrumental efficiency would require marking individual visits.

## 3. Causality constrains arrival crowding

Assume a chain of *emission starts*, with successive positions separated by \(d_i\), and information transport no faster than \(v<1\). The next start must wait at least \(\Delta_i=s_{i+1}-s_i\ge d_i/v\). By the reverse triangle inequality the observed gaps satisfy
\[
 g_i=a_{i+1}-a_i\ge d_i(1/v-1).
\]
If every \(d_i\ge d_0>0\) and \(L_i\le L\), at most \(\lceil L/[d_0(1/v-1)]\rceil\) consecutive pulses in this chain can coincide at a single instant. This follows by packing separated starts into an interval of length L open on one side. A partition of the family into w such chains gives w times this cap, also bounded by family size. Pulses with no common causal order can synchronize, including ones that wait deliberately after arrival. A chain of settlements by itself imposes no corresponding start-to-start bound.

If lengths are nondecreasing along the chain, ends are ordered as well. The portion of interval i before the next start contributes \(\min(L_i,g_i)\), and the last contributes \(L_n\), giving
\[
 W=L_n+\sum_{i<n}\min(L_i,g_i).
\]
Suppose \(E(r_{i+1}-r_i\mid \mathbf L,\boldsymbol\Delta)=0\) for each gap, and the eligible set is unchanged. Concavity gives \(E W_\mathrm{ret}\le E W_\mathrm{sim}\). This condition is exact for paired inward and outward radial chains with the same lengths and delays and enough range. It need not hold for random directions at finite distance, where range is curved. Equal-mean gaps across the truncation points give strict inequality. With iid family marks, one-time silence is at least as likely under retardation. The expectation over a common orientation also has this ordering when the simultaneous widths are fixed, by convexity of the exponential. It has a different magnitude.

The conditions matter.

1. Two causal emissions with lengths 15 and 2, synchronous gap 10, separated by 8 at speed 0.8. The second is nested, so \(W_\mathrm{sim}=15\). With equally likely gaps 2 and 18 the mean observed width is 16. Merely removing the ordering of lengths changes the sign.
2. Five equal coeval siblings at ranges 84, 92, 100, 108, 116 with length 10. A hidden origin at range 100 can reach each well before time 50. Width goes from 10 to 42 on reception. No superluminal influence is involved.
3. When even the smallest observed gap exceeds every duration, neither direction has an effect on one-time silence. Claims about rate or occupancy based solely on a finite light speed miss the relevant ratios.

## 4. What extended observation identifies

Let \(A=\bigcup I_i\) for a randomly marked origin, merging overlaps. In the stationary Poisson-family model two instantaneous looks separated by h satisfy
\[
 C(h)=\log\frac{P(N_0=0,N_h=0)}{p_0^2}
   =\lambda E|A\cap(A+h)|.
\]
This is the expected overlap of the two sets of admissible origin dates. It is nonnegative, tends to zero as \(|h|\) grows by dominated convergence, and need not decrease monotonically. For a single connected arrival interval of length W, \(C(h)=\lambda E(W-|h|)_+\). More generally, any k visits spanning T see width \(W+\sum_{j<k}\min(W,t_{j+1}-t_j)\) per connected family. Equal spacing maximizes the expected width for that case by concavity. For a disconnected family with \(A=[0,1)\cup[2,3)\), looks at 0, 2, 4 cover width 4. Moving the middle look to 1 gives width 6, the largest possible. Other design goals include signal confirmation, which can favor the opposite policy.

For **continuous monitoring** on \([0,T]\), a nonempty finite footprint with k connected components has internal gaps \(h_1,\ldots,h_{k-1}>0\). Extending each component backwards by T fills each gap by at most T. Write \(B(T)\) for minus the log probability of no reception anywhere in that interval. Then
\[
 B(T)=B(0)+\lambda P(A\ne\varnothing)T+
              \lambda E\sum_j\min(T,h_j),\qquad
 B'_+(T)=\lambda P(A\ne\varnothing)+\lambda E\#\{j:h_j>T\}.
\]
Assume a finite expected component count for the derivative at zero. The conditional survival function given silence now is \(\exp[-B(T)+B(0)]\). The hazard decreases weakly with prior silence. Its limit identifies the **detectable family rate** under these assumptions. Its excess above that limit identifies the rate-weighted gap tail. It does not identify which gaps come from the same family, how many physically independent sites are involved, or the rate of completely invisible origins. An independently mixed population of constant rates can also generate a decreasing hazard. No inference of genealogy follows from a decreasing hazard alone.

Even a full noiseless binary record of *every* instant cannot distinguish a single 18-year footprint from five ten-year arrivals offset by 2 years each from the same origin. Coupling origin times gives exactly identical binary data. A count-resolving instrument distinguishes them. In the other direction, perfect one-epoch count laws identify the nonzero intensities \(u_j\) from the Taylor series of the log generating function, but disjoint intervals leave no trace of their spacing in these coefficients. Distinct research instruments answer distinct questions.

An additional check on a proposed compound Poisson marginal with finite variance is
\(\mu^2\le R\operatorname{Var}N\)
by applying Cauchy–Schwarz with weights \(u_j\). Another is \(\operatorname{Var}N\ge 3\mu-2R\) from \((m-1)(m-2)\ge0\). In general for every positive integer k,
\[
 \operatorname{Var}N \ge (2k+1)\mu-k(k+1)R .
\]
For \(R>0\), take \(k=\lfloor\mu/R\rfloor\). This lower envelope is attained by mixing only multiplicities k and \(k+1\). For a known finite cap M, \(\operatorname{Var}N\le (M+1)\mu-MR\), attained by mixing 1 and M. Thus second moments can exclude some family models even if the mean and void alone do not. They require actual replicated measurements or a justified ergodic approximation.

## 5. Relation to a spatial void

[Grimaldi 2023](../../literature/notes/light.md) Eqs. 1–4 consider a test sphere of diameter \(cT\) *at one time*. For a constant-rate process of independent single signals the conditional temporal quiet probability above is exactly \(\exp(-\lambda T)\). To see the difference, place a source at distance r. A shell has entered the test sphere if its age is at least \(\max(0,r-T/2)\), and has left after \(r+T/2+L\). Its admissible age width is \(L+T-\tfrac12(T-2r)_+\). Averaging gives the spatial correction in that paper. Future origins within the sphere have yet to occur at the test instant. Counting all origins whose **arrivals** overlap a time window instead gives width \(L+T\) at every r under stationarity. Both calculations agree for sources beyond the sphere. The difference depends on the event specified, and is negligible for a small sphere with virtually no local origin rate. A time interval centered on a random silent instant and a gap sampled between consecutive busy periods are also different sampling schemes. No numerical survey constraint is inferred here.

Code in [genesis/coverage.py](../../genesis/coverage.py) and [experiments](../../results/coverage/README.md). Formulas use the usual marking and generating-functional properties of Poisson processes. The reasoning here is a self-contained application and makes no claim of priority.
