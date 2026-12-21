# I4l · How many exceptional fields can a return survey tolerate?

[Design and changes of direction](../../research/design/I-exceptions.md) · [Single-shift alternative](visit-stability.md) · [Reciprocal bound](visit-constants.md) · [Survey trials](../../results/visit_sharp/)

An exceptional field could stop after one report, repeat only after a long delay, or do something else entirely. When the exception probability is small, the capped second-hit rule alone can still incur substantial bias. Here an exception changes the **law of a whole field**, with no change of equipment or coordination across fields. This differs both from a fraction of corrupted observations and from the sum of shifted silence discrepancies studied in I4e.

## 1. Model and result

Visits have unit cost, with a hard budget B, and each obtains the next binary value on that field's own prescribed sequence. Fields are independent with a common law. Ineligible fields never report. An eligible field is drawn from a mixture of a stationary law and an arbitrary law with unknown weight \(\rho\le\epsilon\) on the latter. The supplied upper bound \(\epsilon\in[0,1]\) may depend on B. The aggregate eligible probability of no hits in the first j dates is at most \(H_j=1/(1+j)\) for \(j=1,\ldots,B\). We do **not** impose this same bound on both mixture components. There is no assumption about reported events after the first for the exceptional law. Allow all adaptive policies and estimators.

**Theorem.** With \(l=\log B\) and \(\log_+(x)=\max(0,\log x)\), put
\[
                    s=\min\{l,\ 1+\log_+(l/(\epsilon\sqrt B))\},
\]
using s=l at \(\epsilon=0\). The minimax squared risk for estimating the eligible proportion \(\pi\) satisfies
\[
                        R_B(\epsilon)\asymp\frac{l^2}{B s}.            \tag{1}
\]
The two constants can be chosen universally for all sufficiently large B. Consequences include

* For \(\epsilon\le B^{-1/2-\nu}\) with fixed \(\nu>0\), the fully stationary order \(l/B\) survives, with constants that may depend on \(\nu\).
* For \(\epsilon=B^{-1/2}\) the order is \(l^2/(B\log l)\).
* For \(\epsilon\ge c\,l/\sqrt B\) with fixed \(c>0\), even fully adaptive observation cannot improve the **order** \(l^2/B\) attainable from first hits alone.

These are worst-case effects. The same proportion of exceptions need not be harmful in a particular population. At fixed B the constants and the method of handling incomplete records matter.

## 2. Assigning a starting date to at most one gap

Index visits from zero for this argument. Let \(M=\lfloor\sqrt B\rfloor\). At a hit at t let \(K_t\) be the time to the next hit capped at M, using M for an infinite wait. At a miss set \(K_t=0\). In a stationary eligible sequence, I4d gives \(E K_t=1-h_M^{\rm st}\), where \(h^{\rm st}\) is stationary-component silence. We want to estimate this expectation while limiting the contribution from any one exceptional path. Direct credit \(K_0\) has a maximum as large as M.

Take a fixed integer \(q\ge2\). Partition \(\{2,\ldots,M\}\) into layers
\[
                      [a,\min(qa,M+1)),\qquad a=2,2q,2q^2,\ldots
\]
with \(a\le M\). All left endpoints are even. For layer a put \(d=a/2\). A hit at t with \(K_t\) in the layer has **demand** \(D_t=d\), otherwise zero if \(K_t=0\) or 1. Thus each t has one well-defined \(D_t\le K_t/2\).

Give each date one available slot. Process hits in chronological order. A positive demand at t takes the \(D_t\) **latest unused** slots no later than t. To define this construction on a sequence starting at zero one can supply all negative slots as initially unused. The point of this allocation is the following pair of facts.

* The assignment of slot u to a hit on or after u depends only on the observations starting at u. It goes to the first \(t\ge u\) for which
\[
                       \sum_{i=u}^t D_i \ \ge\ t-u+1 .             \tag{2}
\]
While u is free, no demand at date \(i\ge u\) can use a slot before u, by the latest-unused rule. Earlier dates cannot use u. This proves the criterion, even when the sum strictly exceeds the right side.
* If \(D_t=d\), the d slots it takes all lie in \([t-2d+1,t]\). Indeed demands at earlier dates in that interval total at most d, because the corresponding intervals from their starting hits to their next hits are disjoint in duration and end by t. Their demands are at most half their durations. Dates further back cannot take any of these \(2d\) slots. This argument also applies across the initial boundary where there were no earlier demands.

For each layer a define \(Y_a\) to be zero unless slot zero goes to a hit in this layer. If so let \(Y_a=K_t/d\) at that hit. Include a separate \(Y_1={\bf1}_{K_0=1}\). For **every path**,
\[
   \sum_a Y_a\le1+2q,\qquad
   Y_1^2+\sum_{a\ge2} (a/2)Y_a^2\le1+2qM .                         \tag{3}
\]
Here and below an unqualified sum over a includes the separate unit term. Only one assignment is possible across all nonunit layers. Neither inequality uses stationarity. This is why it is important to include the demands of other layers when evaluating (2), even in an experiment estimating just one layer.

Under stationarity the expected credit and expected squared credit for a given nonunit layer are
\[
 E_{\rm st}Y_a=E_{\rm st}[K_0{\bf1}_{K_0\in a}],\qquad
 d E_{\rm st}Y_a^2=E_{\rm st}[K_0^2{\bf1}_{K_0\in a}],              \tag{4}
\]
where membership denotes the interval indexed by a. To prove this fix a date \(t\ge 2d\) and sum over the \(2d\) possible slots immediately through t, weighting each assignment to this hit by \(K_t/d\) or its square. By stationarity and (2), each summand has the expectation of the corresponding assignment from slot zero **at that offset**. Summing over offsets gives the left-side expectations, before any multiplication by d. The number of assigned slots is exactly d on the specified layer and zero otherwise. This proves (4) using only one-sided observations.

### What the observer has to measure

Each layer is actually measured on **fresh independent fields**, with a different plan per layer. For the unit credit two visits suffice. For a nonunit layer, observe the first \(2d\) visits and, if needed, extend the wait after the last hit in them until its next hit or a wait of \(\min(qa,M)\) is reached. All earlier gaps are determined. If a final gap reaches qa below M it is outside this layer. No later hit can receive slot zero in this layer because of the second allocation fact. A gap capped at M is in the last layer even if no next hit is observed. Applying (2) now suffices. The joint pathwise bounds (3) may be integrated under the common law of a field despite estimating the terms on different fields.

## 3. Upper bound with a hard budget

If \(\epsilon\sqrt B>l\) use the first-hit rule of I4i. Otherwise put
\[
              x=l/(\epsilon\sqrt B),\qquad
              q=\min\{M,\max(2,\lfloor\sqrt x\rfloor)\},
\]
taking \(q=M\) when \(\epsilon=0\). The number of layers including the unit term satisfies \(G=O(l/s)\), by the geometric progression of a. We have \(\epsilon q\sqrt B=O(l)\) and \((\epsilon q)^2=O(l^2/(B s))\) since \((1+\log x)/x\) is bounded for \(x\ge1\). In the following expectations unmarked E includes the randomly chosen field's eligibility and mixture component.

The aggregate silence bound gives \((1-\rho)h_j^{\rm st}\le H_j\). Therefore the sum of the layer means differs from the target by at most \(H_M+(1+2q)\epsilon\). Use (3) and (4), with \(d_1=1,\ d_a=a/2\) otherwise, to get
\[
 \begin{split}
 \sum_a d_a E Y_a^2
 &\le (1-\rho)E_{\rm st}K_0^2 + \epsilon(1+2qM)\\
 &\le 2\sum_{j=0}^{M-1} H_j + \epsilon(1+2qM)=O(l).
 \end{split}                                                        \tag{5}
\]
This uses the stationary second-moment identity. It would overcharge exceptions to replace their term in (5) with G copies of the same bound.

The cost per nonunit observation is bounded by \(2d+M\) with mean at most \(4d+2\epsilon q d\le6d\) for large B. The expected extension in the stationary part is bounded by \(E_{\rm st}\sum_{t<2d}K_t\le2d\). In the exceptional part it is at most qa. Ineligible fields need no extension. Use \(n_a=\lfloor B/(12 G d_a)\rfloor\) fields in each layer, all independent. Before enforcing the hard budget, the sum of layer sample averages has variance \(O(G l/B)\) by (5), since \(G d_a/B\to0\) uniformly. Total expected expense is at most \(B/2\), each summand costs at most \(2M+2\), and Bernstein's inequality makes overflow probability exponentially small in \(\sqrt B\). Stop with estimate one half on overflow and otherwise project to the unit interval. This gives the upper bound of (1). The factor 12 is convenient in this existence argument. Much tighter use of the budget is possible in finite simulations.

## 4. Lower bound by correcting only the early phases

All masses below are unconditional over fields. A period k means a pulse every k visits with initial position j in \(1,\ldots,k\), returning here to one-based visit indices. Start with stationary mass \(1/4\) at period one and total mass \(1/4\) in periods k with probabilities \(2/((k+1)(k+2))\), phases uniform. This baseline has eligible fraction one half and unconditional eligible silence \(1/[4(j+1)]\). The remaining fields are ineligible.

Put
\[
       \gamma=\min(1/2,\epsilon\sqrt B/l),\qquad
       \alpha=\eta/\sqrt{B s},\qquad w_k=\alpha/k^2\quad(2\le k\le M)
\]
for a sufficiently small universal constant \(\eta>0\). Make two alternative worlds by transferring some of the ineligible mass to periodic fields.

* In world 1 add \(w_k\) to **each** phase of period k. This world is stationary.
* In world 0 add \(w_k\) only at early phases \(1\le j\le\gamma k\). Treat this added population as the exceptional component. Its total mass is at most \(\gamma\alpha l\le\eta\epsilon\), so its conditional weight is at most \(\epsilon\).

The definition covers \(\gamma=0\) with no exceptions. Both totals stay below one, even with fixed small \(\eta\) for large B. Each added mass in a single phase is at most a constant times \(\eta\) times the corresponding baseline mass, which is at least a constant times \(k^{-3}\). Thus the slack in the baseline silence curve gives feasibility uniformly for all j. This comparison uses the aggregate silence bound. The two eligible proportions differ by at least a constant times
\[
                         \alpha\log M\asymp\frac{l}{\sqrt{B s}} .    \tag{6}
\]

To bound information for **any** adaptive policy, also reveal k with a first hit. This only strengthens the observer, and later bits in that field are deterministic. Let \(p^v_{jk}\) be the unconditional first-hit and period masses in world v, \(R^v_j\) the probability of reaching date j without an earlier hit. After \(j-1\) misses the possible success symbols have probabilities \(p^v_{jk}/R^v_j\). The rest is a miss. Both denominators and the probability of a miss are bounded below by a universal constant from inactive fields. Before normalization the increments satisfy
\[
 \sum_{k:p^0_{jk}>0}\frac{(p^1_{jk}-p^0_{jk})^2}{p^0_{jk}}
 \le C\alpha^2 \sum_{\substack{j\le k\le M\\ \gamma k<j}}\frac1k
 \le C'\alpha^2 s .
\]
The restriction on k is the reason for the logarithm in s. The harmonic sum is at most \(1+\log M\) and, when \(\gamma>0\), also at most \(1+\log(1/\gamma)\). Further,
\[
       |R^1_j-R^0_j|\le C\alpha(1+\log j),\qquad
       \sum_k p^0_{jk}\le C/j^2 .
\]
The first inequality follows by summing the increments over earlier dates, each bounded by \(C\alpha/j\) at date j. The denominator change adds at most \(C\alpha^2(1+\log j)^2/j^2\) to the success-symbol chi-square bound, up to constant factors by the squared triangle inequality. The miss increment is the negative sum of the normalized success increments, so its chi-square charge is bounded by a constant times the success charge by Cauchy–Schwarz.

Every conditional chi-square divergence is therefore \(O(\eta^2/B)\). Relative entropy is bounded by chi-square, so the full adaptive transcript has relative entropy \(O(\eta^2)\) by the chain rule, including the independent algorithm seed. Choose \(\eta\) small enough for total variation at most one half. By (6) and the two-point squared-error bound this proves the lower bound.

## 5. What if both subgroups have to meet the envelope?

The upper bound survives. For a lower bound of a different form, start both worlds with stationary mass \(1/2\) as above and an exceptional mass \(\epsilon/8\) reporting immediately. In the second world add at most \(c/(\sqrt B j)\) at each first-hit date \(2\le j\le J=\lfloor\epsilon\sqrt B\rfloor\), in the exceptional component. Draw all later bits conditional on this date from the original world, also retaining its continuation law for the common mass. The exceptional share stays below \(\epsilon\) for small universal c. Its incremental tail after i dates is bounded for \(1\le i<J\) by \(c\log(J/i)/\sqrt B\le c\epsilon/i\). Hence the exceptional component by itself satisfies the reciprocal envelope for sufficiently small c. The stationary component already does.

The same first-hit information argument now has unnormalized increments at most \(c/(j\sqrt B)\) against probability of order \(1/j^2\). There is no information after the first success. Along with the stationary lower bound this gives, for this more restrictive model,
\[
                 R_B^{\rm separate}(\epsilon)
                   \gtrsim\frac{l+\log^2(1+\epsilon\sqrt B)}{B}.
\]
This recovers the general rate for fixed positive \(\epsilon\) but does not close the gap for all shrinking sequences. In particular the early-phase population of §4 can have long first delays conditional on being exceptional. Applying (1) without specifying which envelope was justified can lead to an unsupported conclusion.


## 6. Nested observations for a single completed-field average

The [implemented version](../../genesis/assignment.py) uses a random maximum demand L, independent of a field, with
\(P(L\ge d)=1/d\) for \(d=1,q,q^2,\ldots\) through the largest layer demand. Include the unit credit, then determine if slot zero goes to any included layer. If so **add K**, which is the \(K/d\) credit times d for its probability of inclusion. This requires neither estimating an exception label nor knowing the signal mechanism.

Before a hit at t, with slot zero still free, define the slack \(t+1-\sum_{i<t}D_i\). It starts at one and rises by one with each initial miss. Upon a hit with a demand below the current slack, the next hit would have slack higher by \(K_t-D_t\), using the actual gap if it exceeds M. Thus no included future assignment is possible once slack exceeds L. A gap at a hit with slack at most L need only be read through \(\min(M,2qL)\). If it reaches \(2qL\le M\) it takes slot zero in a layer above L. If capped at M in the final included layer it takes slot zero there. Stop as soon as the assignment or the impossibility of any included assignment is known. An initial gap of one is recognized by the first two bits. The implementation charges through the cap or limit even if the final bit there cannot affect the decision.

Conditionally on an entire sequence the mean credit is \(\sum Y_a\) by the inclusion probabilities. Its conditional second moment is no more than \(2Y_1^2+2\sum_{a\ge2}d_aY_a^2\), since the nonunit terms are mutually exclusive. With a given L, the cost is bounded by \(2L+M\) and has mean \(O(L)\) under the parameter choices of §3, by the same extension calculation. In detail, a hit with slack at most L must be earlier than \(2L\), since all preceding completed demands total at most half of the elapsed dates up to that hit. Following the last such hit through \(2qL\) or M has the same expected upper bound as before. Now \(E L\le G\) by summing over its possible values. Thus the mean cost per field is \(O(G)\), the second moment of the score is \(O(l)\), and the hard-budget average over completed fields has the same order bound by [I4k](renewal-budget.md). For larger declared \(\epsilon\) the experiment also includes q=2 as a sensitivity check, outside this rate guarantee.

For a one-shot eligible field whose first report has survival \(1/(1+j)\), the unit credit vanishes and its only gap has capped length M. Denote the largest demand by \(d_*\). The credit is M just when the report is in the first \(d_*\) dates and L is at least \(d_*\). Its expectation is \(M/(1+d_*)\). For a mixture of this law with a stationary one having the same initial silence, the mean credit of one **unconditionally completed** field, before the random stopping and projection, is exactly
\[
                    \pi\left[(1-\rho)\frac M{1+M}
                              +\rho\frac M{1+d_*}\right].
\]
Rounding can matter considerably. The largest demand is a power of q below or equal to \(M/2\). Increasing q can increase **or** decrease that demand.
