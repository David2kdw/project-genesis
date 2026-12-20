# Exact survival at equal total energy

[E2b design](../../research/design/E-total.md) · [Relaxed optimum](control.md) · [Checks](../../results/control/README.md) · [Prior theory](../../literature/notes/engines.md)

In [E1](reserve.md) the upper comparison can incur unlimited debt on the final cycle. Here the entire apparatus receives a store of **total** capacity \(U\). Every operation must be able to pay its full load on every outcome, including the last one. This changes the boundary. It is useful when the number of fully funded operations is the quantity of interest.

Use \(x=\exp r\) for remaining total energy \(r\in[0,U]\), \(A=e^U,\ c=e^{-h},\ \lambda=dc,\ a_i=\lambda P_i\). The conditional innovation law \(P\) has full support. The response kernel is chosen before observing the input. Conditional on each history it obeys
\[
 T=e^W,\qquad E_u T\le1,\qquad cxT\ge1,\quad u_i=1/d.
\]
New stock is \(\min(A,cxT)\). Netting the load before spill assumes work can flow directly to current expenses. An active state requires \(x\ge x_0=1/c\). This is necessary by the uniform work constraint and sufficient by choosing \(T=1\). Count all completed operations and stop at the first state with \(x<x_0\). The initial value is zero if \(A<x_0\).

## A second reading of the budget

For any history still operating at time \(t\), changing future innovations to the uniform law while keeping the chosen kernels gives
\[
 E_u[\exp(h(\tau-t))\mid\mathcal F_t]\le x_t\le A. \tag{1}
\]
Indeed \(e^{h(s-t)}x_s\) stopped at termination is a nonnegative supermartingale under that hypothetical law. Apply the bound first for finite times and then use \(x_s\ge1\) and Fatou. This is also a sufficient condition on a causal stopping rule with no initially randomized decision to start. After observing the innovation and any auxiliary outcome of a completed cycle, the rule specifies whether to stop. At every continuing history require that the conditional exponential cost on the left of (1) is at most \(A\). Assign stock equal to that conditional cost, with 1 at termination. The tower property gives the uniform mean of the next assigned stock as \(c\) times the current assignment. Realize each branch by dividing its target by \(cx\) to obtain \(T\). The first operation may start at a larger \(x=A\) and discard slack. Nonterminal assignments are at least \(x_0\). This realizes the same stopping rule and all its costs. The conditional bound at **every** future history is important. The initial expectation alone would allow storage larger than the cap later.

In change detection language, large \(E_P\tau\) is a long mean time to false alarm. If future input instead becomes uniform at an unknown history, (1) bounds the worst conditional exponential detection delay. This connects the problem to the exponential-delay minimax test of [Poor (1998)](https://doi.org/10.1214/aos/1024691466), whose abstract describes the reverse constrained optimization, and subsequent minimax work. We make no priority claim for that tradeoff or for a cumulative-sum stopping rule. Below we derive the energy allocation, including ties of a discrete experiment, directly from (1)'s work model. All exact statements here follow from this derivation.

## A Bellman problem with lotteries

Write \(D(x)\) for the maximum expected duration, \(D(x)=0\) below \(x_0\). Let \(\widehat D\) be its least concave majorant on \([1,A]\), equivalently the best expected continuation among lotteries with given mean stock. On \([x_0,A]\),
\[
 D(x)=1+\max_{y_i\in[1,A],\ \sum y_i\le\lambda x}
                    \sum_i P_i \widehat D(y_i). \tag{2}
\]
The upper bound follows by conditioning on input and averaging stock. Realize the converse by lotteries with the specified conditional means and return factors \(T\) as above. As in E2, a block of sufficiently many outcomes with \(T\le e^{h/2}\) has probability bounded below independently of the policy and forces a stop. Finite-horizon value iteration converges uniformly. Each step is nondecreasing, continuous and concave on the active interval by mixing and compactness. There is a jump to 1 at \(x_0\). The upper envelope is a straight line from \((1,0)\) until it touches the active curve, then agrees with that curve. For example choose the rightmost maximizer of \(D(x)/(x-1)\) on \([x_0,A]\) and use the chord up to it. Concavity on the active part gives the required slope condition and every majorant must cover that chord. The envelope is attained by hitting endpoints or using an ordinary point of contact. These properties apply to the limit as well. Iterating any bounded verified solution until stopping gives the expected duration under a maximizing rule.

Assume \(A\ge x_0\). Denote the initial envelope slope by \(s>0\) and normalize \(F=\widehat D/s\), \(S=F'\). Define \(G\) by the maximization in (2) with \(F\) in place of \(\widehat D\). We have \(G(x_0)=0\). Its marginal slopes are sorted copies of \(a_i S\) with lengths divided by \(\lambda\), starting at \(x_0\), by the integral argument of [E2](control.md). On the interval before contact, the derivative of \(D/s\) on the active part is at least 1 by concavity and support by the initial chord. After contact \(S=G'\). Thus \(S=1\) below \(x_0\) and \(S=\min(1,G')\) above it, almost everywhere. Put
\[
 K(z)=1+|\{x\in[1,A]: S(x)\ge z\}| .
\]
For \(z>1\) this is 1. For \(0<z\le1\) it is
\[
 K(z)=\min\{A,\lambda^{-1}\sum_i K(z/a_i)\}. \tag{3}
\]
Indeed the length to the right of \(x_0\) counts copies of \(K(z/a_i)-1\) up to truncation, and \(d/\lambda=x_0\). At small positive \(z\), \(K(z)=A\), since its limit as \(z\downarrow0\) is positive and equals the minimum of \(A\) and that limit divided by \(c<1\). The unclipped limit is strictly above \(A\).

There is at most one bounded solution taking values in \([1,A]\). Put \(r=-\ln z\) and compare two solutions via \(e^{-r}|K_1(e^{-r})-K_2(e^{-r})|\). This difference vanishes below \(r=0\), is uniformly bounded by \(A e^{-r}\) for \(r\ge0\), and is bounded there by its expectation at \(r+\ln a_i\) under \(P\). If some \(a_i>1\), a fixed long enough run of that outcome makes the upper bound less than half any supposed positive supremum, uniformly from \(r\ge0\). Iteration contradicts that supremum. If all \(a_i\le1\), some \(a_i<1\) since \(c<1\), and a run of that outcome takes any fixed starting point below zero. Repeated blocks then force a hit almost surely as the walk cannot increase. The same conclusion follows.

At a stock where the sorted marginal threshold is \(z\), put each \(y_i\) between the left and right endpoints of the flat slope \(z/a_i\), or at the unique cutoff if there is no such interval. Choose the amounts to sum to \(\lambda x\). These are optimal allocations by sorting. Strict and non-strict thresholds encode a real tie issue when the input is discrete. In log coordinates the cutoffs move by \(\ln a_i=\ln(P_i/u_i)-h\), the mean-setting net work. This is a statement about a **statistic**, and the realized work of the controlling apparatus need not equal that number.

## Binary specialization and an exact finite controller

Use \(R>1,\ k\ge2\) integer for \(k\), \(\lambda=R+R^{-k}<2,\ p=R/\lambda\). For \(R^{-j-1}<z\le R^{-j}\), (3) gives the same sequence \(K_j\) by uniqueness on each such lattice. Its equations are
\[
 K_j=1\quad(j<0),\qquad K_j=\min(A,(K_{j+1}+K_{j-k})/\lambda)\quad(j\ge0). \tag{4}
\]
Let \(n\) be the first index at the cap. The endpoints are strictly increasing through \(n\). A tie below the cap between two successive \(K_j\) at nonnegative indices would, by subtraction and monotonicity, propagate forward. Also \(K_0\ge x_0>1\).

The normalized derivative is \(R^{-j}\) on \((K_{j-1},K_j)\). On the active portion the first sorted slope is \(R\) from \(x_0\) to \(a=\min(A,(1+K_0)/\lambda)\), then 1 up to \(K_0\) if that interval is nonempty, with the remaining portion as in \(S\). The first contact is \(a\). It follows by equating the initial chord and \(1+sG\) there that
\[
 s^{-1}=x_0-1-(R-1)(a-x_0),\qquad
 D(A)=s\sum_{j=0}^n R^{-j}(K_j-K_{j-1}). \tag{5}
\]
Below contact the actual value is 0 below \(x_0\), and \(1+sR(x-x_0)\) between \(x_0\) and \(a\). Using the envelope there would overstate the duration starting from a specified stock.

### Starting full

Only the states \(K_0,\ldots,K_n\) and terminal 1 are needed. Each selected conditional return is its next stock divided by \(cx\).

* At \(K_j\), \(j<n\), choose next stocks \(K_{j+1}\) and \(K_{j-k}\). These are the endpoints of the sorted prefix obtained at marginal level \(R^{-j}\), and spend exactly the budget by (4).
* At \(A\) when \(n>0\), choose \(A\) after \(+\). After \(-\) use a lottery over \(K_{n-k-1}\) and \(K_{n-k}\) with mean \((\lambda-1)A\). The mean lies between those endpoints by (4) at \(n-1,n\). They cannot coincide, since \(\lambda K_{n-1}<\lambda A\). In particular \(n\ge k\). The envelope is affine on this interval and attained at the endpoints. Sorting proves optimality.
* If \(n=0\), necessarily \(x_0\le A\le1/(\lambda-1)\). Choose terminal 1 after \(-\). After \(+\) choose a lottery over 1 and \(A\) with mean \(\lambda A-1\). This includes \(A=x_0\), where the single available operation leaves stock 1 for sure.

The only extra lottery from full is thus at full. It is a *conditional work distribution* included in the uniform expectation. Choosing an input-independent hidden lottery variable and taking a joint ideal quench as in E2 realizes rational cases with a finite equilibrium auxiliary. Choosing a more expensive rule in advance with observable randomness, then violating the conditional work constraint for that rule, would not be allowed. For fixed rational parameters the Markov rule from full has finitely many conditional settings, though realizing the exact auxiliary size and control precision may be prohibitive.

### Constructive endpoints and capacities with no auxiliary

Set \(g=2-\lambda>0\), \(b_j=0\) for \(j<0,\ b_0=1,\ b_{j+1}=\lambda b_j-b_{j-k}\), \(B_j=\sum_{i<j,\ i\ge0} b_i\). With \(t=K_0-1\), the unclipped recursion is
\[
 K_j=1+t b_j-g B_j .
\]
It holds at \(j=0\) and follows by substitution, using \(b_j=1+(\lambda-1)B_j-B_{j-k}\). The ratios \(b_{j+1}/b_j\) exceed or equal \(R>1\) and are nonincreasing. Indeed \(b_j/R^j\) increases by the harmonic recurrence of [E2](control.md). The ratios are initially \(\lambda\) up to \(j=k-1\). For \(j\ge k\) the next ratio is \(\lambda\) minus the reciprocal of the product of the previous \(k\) ratios, giving monotonicity by induction, strict after the initial plateau.

For candidate \(n\) put \(t_n=(A-1+g B_n)/b_n\). Select the first \(n\ge0\) with
\[
 t_n\le \frac{g b_n}{b_{n+1}-b_n}.
 \tag{6}
\]
The inequality is exactly that the next hypothetical stock would not increase from \(A\), which is the clipping condition at \(n\). Before that first index \(t_j\) strictly decreases as long as (6) fails. To see why the earlier stock increments remain positive for the selected \(t_n\), note that
\(t_{j+1}\) is a strict convex combination of \(t_j\) and \(g b_j/(b_{j+1}-b_j)\). The latter thresholds are nondecreasing. Thus at the first success \(t_n\) still exceeds the preceding threshold, and hence all earlier thresholds. This proves all intermediate increments positive. Existence follows also from the finite cap index obtained in (3). The code checks (4) directly at every computed endpoint.

The upper capacity in exponential units for each index is
\[
 A_n=1+g\left(\frac{b_n^2}{b_{n+1}-b_n}-B_n\right).
\]
Values repeat for \(n=0,\ldots,k-1\) with \(A_0=1/(\lambda-1)\), because the hypothetical increments are geometric through index \(k\). Thereafter the intervals \((A_{n-1},A_n]\) are nonempty by strict increase of the thresholds. For \(n=0\) use \([x_0,A_0]\). **At every distinct upper endpoint** the top lottery disappears and the state index follows \(+1,-k\) with reflection from above at \(n\) and killing strictly below 0. The resulting duration \(\tau_n\) obeys two useful checks,
\[
 D(A_n)=E_P\tau_n,\qquad A_n=E_u e^{h\tau_n}. \tag{7}
\]
The second identity follows from equality in the uniform martingale at all live states and stock 1 at death. Passing to the limit is valid because \(A_n e^{h\tau_n}\) is integrable by (1). The same check holds for general active \(A\) using the top lottery. These identities require no equality between actual energy increments and index steps. The index is the remaining tolerance to a cumulative shortfall of mean-setting log likelihood relative to load.

When the actuator cannot randomize at all, any just-lower distinct upper endpoint gives a feasible rule by using that smaller store and discarding excess. A sharper feasible rule may use the original capacity and choose deterministic mean target \((\lambda-1)A\) at the top. It need not land at an endpoint, and it loses value when the target is below contact. A lattice computation should specify which restriction is tested.

## Interpretation

Equal total energy changes the finite answer without changing E1's large-store orders. For a lower bound, reserve the fixed one-cycle cushion for E1's attaining ideal response. All operations of that strategy finish within the same total store. Once its chosen cushion has been used, the settled rule can continue if another cycle is affordable. An upper bound is E1's relaxation with every unit usable and extra terminal debt allowed. A constant shift of capacity leaves the two leading polynomial equivalents and the exponential order unchanged.

This result is deliberately conditional on \(\mathcal F_t\) leaving \(P\) invariant, externally timed ideal work protocols, exact knowledge of \(P\), and an unpriced reading of the store. There is no energy supplied by mathematical likelihood. A correlated external input and a suitable transducer were assumed at the outset. Neither a drive for longevity nor a controller that solves an optimal stopping problem has been inferred for natural systems.
