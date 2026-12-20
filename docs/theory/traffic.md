# A minimum predictive signal imposed by placement

[Question](../../research/design/H-public.md) · [Resource controls](../../research/design/H-budget.md) · [Thermal operation](conventions.md) · [Code](../../genesis/traffic.py) · [Numerical checks](../../results/traffic/README.md)

**Question.** Is there a minimum input information needed to maintain activity when no controller is assured of returning to a site? Even within a narrow class of one-round operations, the answer depends on the accounting for failed deliveries and the intended amount of sustained activity.

## Physical and statistical boundaries

Each of K sites sees a stationary uniform additive stream on d symbols with independent increments, as in F. Put \(q=1/d\), \(q<p<1\). The increment is zero with probability p and otherwise uniformly distributed over the other symbols. Consecutive signals in this stream have mutual information, in nats,
\[
 I(p,q)=p\log(p/q)+(1-p)\log[(1-p)/(1-q)].
\]
This is a property of the external source per site per time step, whether or not it is read. It does not measure information in a culture or the work of generating the input. Given the mark of the preceding operation at this site, a compatible receiver gets a high symbol with probability p, an incompatible one with probability \((1-p)/(d-1)<q\). A blank is an independent uniform mark. Writing is compulsory for the maximally aligned comparison, no matter how many tickets the writer later produces. Marks persist exactly one round.

Use the same external allowance of one unit \(L=\log[x(1-q)/(q(1-x))]>0\) per activation in thermal units, contact probability \(0<R\le1\), and viable delivery probability \(0<g<1\) per attempt. The high equilibrium mass is x. Completed work in units of L is added to one supplied unit. Thus the expected number of viable tickets from a blank is a, and the improvement on a compatible mark is b, with
\[
             a=g[1+R(q-x)]\in(0,1),\qquad
             b=gR(p-q)\in(0,1).
\]
One can hide a valid mark by sending an independent uniform blank to the operation. With independent visibility v, \(0\le v\le1\), use \(B=vb\) as improvement. All outcomes, including negative work, enter these averages. There is no local reservation (\(\lambda=0\)). Uniform placement is independent of content. The operation and the charge per placement attempt are **separate assumptions**. Copying, blank preparation, computational control and transmission are otherwise unpriced here.

## One shot and a blind retry

Every viable ticket draws a uniform position independently. At each nonempty site one ticket is taken uniformly. With probability \(\eta\in[0,1]\) each loser can try once again, uniformly over **all** K positions. At an already occupied position it fails. Else the same uniform rule applies to the second pass. No site takes two tickets. Each ticket can produce at most one successor.

In the large-K limit at viable load z per position, first coverage is \(1-e^{-z}\). There are \(z-1+e^{-z}\) unsuccessful tickets per position. With retries the total number of independent draws per position and final coverage are
\[
 G(z)=z+\eta(z-1+e^{-z}),\qquad S(z)=1-e^{-G(z)}. \tag{1}
\]
Indeed an empty site after the first pass remains empty with conditional asymptotic probability \(\exp[-\eta(z-1+e^{-z})]\). The occupancy mean and bounded-difference concentration used in [F](offers.md) apply conditionally on each batch size. By exchangeability the winning tickets, given their number, are a uniform subset, and conditional on that subset the assigned positions form a uniform injection independent of the old marks. This remains true after retries by permuting all ticket and site labels. This yields convergence of all finite category counts on any fixed horizon by hypergeometric concentration and induction.

Let \(n_t\) be the active fraction. Initially the previous marks may be blank (set \(n_{-1}=0\)), or given by an independent uniform placement on the previous active sites. In the homogeneous fully equipped, agreeing case the limiting recursion is
\[
             n_{t+1}=S\big(n_t(a+B n_{t-1})\big).            \tag{2}
\]
An arbitrary first active census can instead use its observed pair of successive densities to start (2) after reallocation. With other offsets among the same operations this is an upper comparison, using v as an upper bound on the fraction of potentially useful encounters that are exposed. The fraction reaching a marked site among uniformly placed successors is at most the previous occupied fraction in the limit. Any actual incompatibility can further lower returns. In particular the bound with \(v=1\) covers mixed interpretations without assuming they remain aligned. It concerns the given operation, without optional bypass, locally protected positions or access to future increments. The limiting order is first K large on fixed horizons, then the study of this deterministic law for long times. Finite systems eventually empty almost surely by a uniform positive probability of simultaneous failure.

### The cost of the service

At a given resulting coverage n, the total blind draw load is always \(G(z)=-\log(1-n)\). A retry saves **viable tickets**, not blind draws for the same coverage. Drawing new random destinations uses an external resource. If every blind attempt consumes a viable ticket, feedback on the outcomes does not in itself produce the extra draws in (1).

In fact suppose the total draw count each round is bounded by the viable ticket count. Blind destinations are independent uniform draws, even conditional on the past, with no means of steering the next draw to a vacancy. A controller can choose to stop or reject draws, and even select which visited places to use. In a coupling that pads the list to the whole available ticket count, occupied places are a subset of the visited places. The latter have limiting mass \(S_0(z)=1-e^{-z}\), and the visited places carrying a mark have limiting mass at most \(n_t S_0(z)\) after routing from time t. Assume the per-operation output bound above holds conditional on these placements, in particular that the new increments and blank masks remain fresh. Then \(n_{t+1}\le S_0(z_t)\) and \(z_{t+1}\le(a+b n_t)S_0(z_t)\). The upper comparison is consequently still the one-shot law with \(v=1\), by iteration of the two monotone bounds on \((n,z)\). Using the fraction marked **among selected positions** alone could give a false bound under selective rejection. This proof budgets blind visits. A registry of vacancies or destinations correlated with desirable marks invalidates its argument.

## Persistence in (2)

Here and below persistence means a strictly positive limiting occupied fraction for **some** initially populated histories. The point at zero is locally stable. Define
\[
 \phi(n)=S^{-1}(n)/n,\quad \phi(0)=1,\qquad
 B_c(a)=\min_{0<n<1}\frac{\phi(n)-a}{n},\qquad
 \alpha=(1-\eta)/2.
\]
Then the following classification is exact.

| Condition | Nonzero fixed points | Fate |
|---|---|---|
| \(B<B_c(a)\) | None | All trajectories tend to zero |
| \(B=B_c(a)\) | One double point \(n_*\) | Attracts from above, extinction for pairs strictly below |
| \(B>B_c(a)\) | \(0<n_-<n_+<1\) | \(n_-\) is a saddle, \(n_+\) attracts pairs strictly above \(n_-\), pairs strictly below it go to zero |

Pairs refer to consecutive densities. Initial mixed pairs can lie on either side of the basin boundary. Every solution converges to **some** fixed point. The result does not say a sparse population can originate the positive state.

**Shape.** Put \(u=G'>0,\ v_2=G''\ge0,\ G'''=-v_2\). Then \(S'>0\) and \(S''=e^{-G}(v_2-u^2)<0\) at positive z. Moreover
\[
  e^{2G}\{3(S'')^2-S'''S'\}=3v_2^2-3u^2v_2+2u^4+uv_2>0 .
\]
This implies a positive third derivative of the inverse. Thus \(\phi(n)=\int_0^1(S^{-1})'(tn)\,dt\) is strictly increasing and strictly convex on \((0,1)\). Its expansion is
\[
    \phi(n)=1+\alpha n+\beta n^2+O(n^3),\quad
    \beta=\tfrac13-\eta/3+\eta^2/2>0.
\]
It diverges at one. The derivative of \((\phi-a)/n\) has sign \(n\phi'-\phi+a\), strictly increasing from \(a-1<0\) to a positive value. This proves uniqueness of the minimum and the count of roots of \(\phi(n)=a+Bn\). In particular
\[
 B_c(a)>\alpha,\quad n_*\sim\sqrt{(1-a)/\beta},\quad
 B_c(a)=\alpha+2\sqrt{\beta(1-a)}+O(1-a)
 \quad(a\uparrow1).
 \tag{3}
\]
For numerical evaluation in load coordinates the minimum has \(n_*=S(z_*)\), \((2z_*/n_*-a)S'(z_*)=1\).

**Dynamics.** Denote the right side of (2) by \(F(x,y)\), with x current. F is nondecreasing in both arguments. For differences \(d_t=n_t-n_{t-1}\), the segment mean value formula gives \(d_{t+1}=A_t d_t+C_t d_{t-1}\) with \(A_t\ge0\) and \(0\le C_t\le B<1\). If two consecutive differences have weakly the same sign, the tail is monotone. Otherwise signs alternate, and \(|d_{t+1}|\le B|d_{t-1}|\) gives absolute summability. This proves convergence, including near tangency. To get the basin statements sandwich a pair by constant pairs at its minimum and maximum. For a constant pair the sign of \(F(x,x)-x\) is the sign of \(a+Bx-\phi(x)\). At a positive equilibrium the linearized characteristic equation is \(r^2=F_x r+F_y\), with \(0<F_y<1\) and \(F_x>0\). The negative root has magnitude below one. The positive root exceeds one exactly when \(F_x+F_y>1\), equivalent to \(B>\phi'(n)\), which holds at \(n_-\) only.

The lower delivery threshold over arbitrarily large finite alphabets at fixed L and \(R v=w_0\) is
\[
    g_{\inf}=\inf_{0<n<1} \frac{\phi(n)}{1+w_0 n}.
\]
This follows from \(a<g,\ B<gw_0\) for \(w_0>0\), with simultaneous approach as \(d\to\infty,\ p\to1,\ x= e^L/(d-1+e^L)\to0\). If \(w_0\le\alpha\), the ratio is at least one and persistence is impossible. Otherwise its minimum is interior and unique by the increasing derivative numerator \((1+w_0 n)\phi'-w_0\phi\). At full reset and visibility the infimum g is about .91149 without retries and .74264 with a blind retry. These figures are conditional on unbounded alphabets and the particular accounting for a ticket.

## What information can be necessary?

Set visibility to one unless specified otherwise. In (2), even with a perfectly shared convention, (3) requires \(p-q>\alpha\). The same is necessary under the upper comparison with compulsory one-use reading. For each finite d the limiting infimum of I, allowing parameters to approach ideal delivery and zero activation unit, is therefore \(I(q+\alpha,q)\) if \(q+\alpha<1\). It is sharp. Take \(p-q\) strictly above \(\alpha\), then sufficiently small fixed n satisfies \((\phi(n)-1)/n<p-q\). Choose \(R=1\), g close to one and x just above q. This makes \(F(n,n)>n\), providing a positive attracting solution. The parameters and sustained fraction in this example may depend on the distance from the infimum.

More generally if limiting density must be at least \(m>0\), replace \(\alpha\) by
\[
       \alpha_m=\frac{\phi(m)-1}{m}>\alpha.              \tag{4}
\]
The secant slope of a strictly convex function increases with its right endpoint. Thus (4) is necessary using any fixed point of size at least m and sufficient as an infimum by the same construction at m. If \(\alpha_m\ge1\) even infinite alphabet size cannot restore feasibility. For the perfect retry endpoint (\(\eta=1\)) the unrestricted floor vanishes, yet the floor at half occupancy is about .12584 nats per stream step. The underlying operator, attempt budget and source alphabet are stipulated. There is no general minimum amount of information for maintaining life here.

For completeness, solve the discrete minimization at unrestricted density. At fixed gap \(0<c\le1/2\) put \(J(q,c)=I(q+c,q)\). Its derivative with c held constant is
\[
 J_q=\log\left(1+\frac{c}{q(1-q-c)}\right)-\frac{c}{q(1-q)}
     =\int_0^c\left\{\frac1{(q+t)(1-q-t)}-\frac1{q(1-q)}\right\}dt.
\]
It is negative for \(q\le (1-c)/2\). For all the gaps up to 1/2 this excludes denominators d above four. Denominator four itself is worse than three. J is strictly convex in q by joint convexity of binary divergence, and \(J_q(1/3,c)<0\) for sufficiently small c, but the derivative can change sign before c reaches 1/2. A direct check valid throughout is to differentiate \(J(1/4,c)-J(1/3,c)\) in **c**. Its sign is that of
\[
 (1+4c)(1-3c/2)-(1+3c)(1-4c/3)
 = c(5/6-2c).
\]
The difference starts at zero, increases then decreases, and at \(c=1/2\) is still positive (about .01678). For 2 against 3 the corresponding derivative has sign \(c(3c-1/2)\). The difference is negative near zero and positive at \(1/2\), treating \(p=1\) by a limit. It has one crossing \(c_0\simeq.24695724\) on \((0,1/2)\). Thus the minimum is at 3 for \(\eta<1-2c_0\simeq.50608551\), at 2 for higher retry rates below one, and both at equality. At full retry all fixed d have infimum zero. For (4) with larger gaps one need only enumerate through \(\lceil 2/(1-c)\rceil\) by the sign of \(J_q\).

Without a retry this yields the one-high-symbol infimum
\[
       I(5/6,1/3)=\tfrac56\log(5/2)+\tfrac16\log(1/4)
       \simeq .53252655\ {\rm nats}.
\]
The binary case \(q=1/2\) cannot achieve persistence even for arbitrarily reliable delivery. If several high symbols are allowed, choose any nonempty proper subset of the d increments, \(q\) its uniform mass, and supply input increments uniform within each of the two groups with high-group probability p. The matched working symbol reads the increment, and its high-group event has the stated probability. The operation charges L with a degenerate high and low group and has the same work probabilities. In this extension the infimum over rational q equals the continuous minimum by density. For a gap of 1/2 it is .53229791 nats (at \(q\simeq.32462\)), slightly below the single-high-symbol infimum. The minimizer follows from \(J_q=0\) by strict convexity and the endpoint signs. For a compatible-mark event defined by any fixed high group, relative entropy of the increment law against uniform bounds this binary divergence from below by grouping the terms. For the aligned construction it equals it. This elementary information bound belongs to the classical tight divergence versus total variation problem, see [source notes](../../literature/notes/density.md). It is the necessary **gap** in this use that comes from congestion. This reasoning neither optimizes the physical operation over arbitrary devices nor pays for source generation.

## Fix the energy of an attempt

Now fix finite \(L>0,\ 0<g<1,\ 0<R,v\le1\). In the single-high-symbol model, for \(C=e^L-1\),
\[
 x-q=\frac{C q(1-q)}{1+Cq},\quad
 a(q)=g[1-R(x-q)],\quad
 p_*(q)=q+\frac{B_c(a(q))}{g R v}.                       \tag{5}
\]
For a given q feasibility requires \(p_*<1\). At \(p_*\) there is a tangent state, and above it a robust high state. Minimize \(I(p_*(1/d),1/d)\) over feasible integers. This minimum is attained if feasible, since \(p_*-q\ge r_0=B_c(g)/(g R v)>0\), giving a divergent tail as \(q\downarrow0\). Infeasibility is exactly \(r_0\ge1\) when d is unbounded, by the limit of (5). With \(\eta<1\) this positive information floor persists even as \(g\uparrow1\). With \(\eta=1\), sufficient growth of d can make the information requirement arbitrarily small in the same limit. That construction has shrinking occupied density.

**Integer algorithm.** Beyond any d with \(2/(d+1)\le1-r_0\), the tail objective is at least \(J(1/(d+1),r_0)\), by monotonicity in c and the derivative sign above. Increase the cutoff until this exceeds an observed feasible objective. To prune integer intervals before the cutoff, \(p_*(q)\) is concave. Indeed the threshold slope is the infimum of affine functions of \(x-q\), increasing and concave in that difference. The difference is itself concave in q. If both endpoints of an interval in q have \(p_*\ge1\), no interior point is feasible. Else take a supporting plane of binary divergence at any feasible endpoint. Its p coefficient is positive. Along the concave graph of \(p_*\) this plane takes its minimum at one of the endpoints, yielding a lower bound throughout the interval. The larger of two such bounds can be used when both are available. No unimodality of the objective is assumed. These arguments apply in real arithmetic. The [two implementations](../../experiments/traffic_precise.py) include ordinary floating arithmetic and a high-precision check with different interval subdivision and root calculation. Neither is a directed-rounding certificate.

### The limit of full retry with fixed L

For \(\eta=1\) let \(\epsilon=1-g\downarrow0\), \(s=\log(1/\epsilon)\), holding \(L,R,v\) fixed and strictly positive. At any optimal integer alphabet \(d_\epsilon\), with \(n_*\) the density at tangency, the predictions are
\[
 \begin{aligned}
 d_\epsilon&\sim\frac{R C\,s}{4\epsilon},\qquad
 n_*\sim\sqrt{2\epsilon},\\
 \min I&=\frac{\sqrt{2\epsilon}}{R v}
 \left[\frac{s}{2}+\log s+\log\left(\frac{C}{2\sqrt2 v}\right)+o(1)\right].
 \end{aligned}                                                  \tag{6}
\]
In particular this zero infimum at fixed L depends on an unbounded symbol set and vanishing population *fraction*. Sustaining a finite system of a given size takes a separate calculation.

**Proof.** Let \(y=RCq/\epsilon\) and \(b_0=\sqrt{2\epsilon}/(Rv)\). For \(q\to0\),
\(1-a=\epsilon+RCq[1+O(\epsilon+q)]\).
Equation (3) with \(\beta=1/2\) yields \(p_*=q+b_0\sqrt{1+y}[1+O(\sqrt{\epsilon+q})]\).
An integer rounded from \(RCs/(4\epsilon)\) has \(y\sim4/s\) and information \(O(\sqrt\epsilon s)\). Every minimizer therefore has \(q\to0\) since on compact q sets away from zero the gap is bounded below. Uniformly at small q,
\[
 I=p_*\log(p_*/q)-p_*+q+O(p_*^2),\qquad p_*\asymp\sqrt{\epsilon+q}.
\]
In particular \(I\ge c\sqrt q\) for some positive c as \(q\to0\), so first \(q=O(\epsilon s^2)\). Then \(\log(p_*/q)\ge s/2-O(\log s)\) improves this to \(q=O(\epsilon)\). The objective bound and \(p_*\ge c'\sqrt\epsilon\) also give \(\log(p_*/q)=O(s)\). We can now substitute uniformly at these minimizers.
\[
 \frac{I}{b_0}
  =\sqrt{1+y}\left[\tfrac12s+\log(\sqrt2 C/v)
           +\tfrac12\log(1+y)-\log y-1\right]+o(1).
\]
Comparison with the rounded integer first forces \(y\to0\) by the coefficient of s. Put \(t=ys/4\). The excess over \(s/2+\log s+\log[C/(2\sqrt2 v)]\) on the right is bounded below by \(c''t-\log t-O(1)\), since \(\sqrt{1+y}-1\ge c'''y\) and \(-\log y>0\) eventually. The candidate with \(t\to1\) has bounded excess. Thus t stays in a compact subset of \((0,\infty)\). Uniformly there, the excess is \(t-1-\log t+o(1)\), uniquely minimized at one in the limit. This proves (6) including integer rounding and the tangent density by (3).

This limit demonstrates how an apparently small minimum information can hide an increasingly demanding implementation. Finite precision also matters. The objective becomes extremely flat between adjacent integers in d. The archive gives neighboring objective gaps and lower bounds on the remote tail, separately from the limiting formulas.
