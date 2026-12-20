# A rare-event rate and the age distribution of active systems

[Question](../../research/design/H-inspection.md) · [Prism limit](prism.md) · [Moving gap](moving-gap.md) · [One-step law](critical-graphs.md)

This note extends a mathematical example with only six labels. It separates a sample of newly initiated histories from an inventory of ongoing activity. The age weighting of a snapshot is elementary. The problem specific to the model is to find the logarithmic probability of a history that can dominate the inventory and the observation window at which this happens. None of these calculations measures a frequency of extraterrestrial systems.

## Setting and rate

Use the hypotheses and preparations of [the prism](prism.md), with \(\Delta_K>0\) tending to zero. Let d in this note denote the **deterministic separating bias** \(s_c(\Delta_K)\), and put
\[
 \sigma_s^2=6H_1/(r^2-1),\qquad
 R_K=K d^2/(2\sigma_s^2),\qquad
 T_0=F_K+\log K/|\log a| .
\]
All parameters in \(\sigma_s\) refer to the critical point. Take the rapid-loss regime \(W_K\to-\infty\) of H4c. By the bounds on the cut this is equivalent to \(R_K\to\infty\). Also \(d\to0,\ R_K=o(K),\ T_0=\Theta(\log K)\). Write R for \(R_K\) below. The remaining statements allow arbitrarily slow divergence of R.

**Tail statement.** For some fixed \(c>0\) and every deterministic horizon satisfying
\[
              h/(\log K+R)\to\infty,\qquad h\le \exp(cK),
\]
the first empty date T satisfies
\[
                  \lim_{K\to\infty} R^{-1}\log\Pr(T>h)=-1.           \tag{1}
\]
This determines an exponential rate only. In particular (1) does not justify a Gaussian relative error, a prefactor, a fixed-gap extrapolation or a claim that the exponential *mean* is determined to leading exponential order. We cannot deduce it from an absolute probability approximation with vanishing error. Requiring \(h\gg R\) also removes the possible contribution of just a few ordinary survivors during the final decline.

## Proof of (1)

### 1. A moderate-deviation estimate for one update

Let \(\xi_i\) be the full two-layer innovation at date i, the observed density and share variables minus the deterministic map of the previous state at the actual parameter. Old-layer errors in a single update are zero. Take shares to be zero if their total vanishes. For the local analysis set innovations to zero after first leaving a sufficiently small fixed tube about the positive balanced reference. Write \(\xi_i^s\) for their signed difference of triangle shares. At a state tending to critical balance,
\[
                \xi_i^s/d \quad\text{has rate}\quad
                I(y)=\frac{\sigma_s^2}{6 H_1}y^2                  \tag{2}
\]
at speed R. Here and below “rate” means log probability divided by R with a lower bound by minus the infimum over open sets and an upper bound by minus the infimum over closed sets. For a fixed number of dates the joint rate is the sum. We give the details to specify both noise normalizations and uniformity as the parameter moves.

For the assignment table of old labels against current labels, include vacant positions on both sides. All limiting margins are positive. At given row and column proportions \(u_i,v_j\) use the exact random permutation mass in [H4b](critical-graphs.md). On any bounded window of normalized tables \(u_i v_j+d z_{ij}\) with zero deviation margins, Stirling's formula gives log mass
\[
 -\tfrac12 K d^2\sum z_{ij}^2/(u_i v_j)
        -\tfrac12 m\log K+O(Kd^3+1),
\]
where m is the dimension of the free table. The error is uniform on that window and in margins in a small compact interior neighborhood. There are \(O((Kd)^m)\) lattice points there, with a matching lower order in any fixed ball in the free coordinates, regardless of shifts of the lattice. Thus the uncanceled log prefactor grows as \(O(1+\log(Kd^2))=o(R)\), **even if \(\log K\) is much larger than R**. Keeping the prefactor is important. Tail bounds for each table entry by permutation concentration are \(C\exp(-c_0 K d^2 M^2)\) for departure beyond Md in proportions.

Given the table, the numbers of 0, 1 and 2 viable tickets within each active class of encounters are multinomial with positive limiting probabilities. The same expansion, now with one sum constraint per independent class, gives the quadratic rates for deviations from the actual conditional means. Take the conditional deviations as new coordinates. Conditional on viable counts and the total seated, winners are a uniform sample without replacement. Its label table is another permutation table, with total population the viable count. The ratio of this count to K tends to \(P=\theta(a+B_*\theta)>0\). The limiting winner fraction \(f/P=\theta/P\) is strictly in (0,1). The winner fraction may be restricted to a neighborhood shrinking to this value that is wider than d, outside events whose log probabilities divided by R tend to minus infinity. Indeed on bounded earlier windows the conditional occupancy concentrates about its deterministic value with tails \(C\exp(-c_0 K z^2)\) at deviation z, from bounded differences on the two visits. Choose the neighborhood also wider than the vanishing shifts of the incoming state and parameter. Given the viable counts, the share center of this last sample is exactly the viable share for every positive winner total. No moderate deviations for the total coverage are needed. Sum its conditional probabilities before removing the bounded-window restriction. A vanished total has exponentially small probability in K.

For clarity, the preceding conditional expansions can be combined by partitioning the bounded windows into finitely many boxes. Bound conditional probabilities by their extrema over each preceding box, take the log limit, then shrink the boxes. Lower bounds use products of small open boxes about the desired interior deviations. Exponential bounds on the omitted windows from sampling and bounded trials allow the window sizes to grow after the limit. All error estimates are uniform along arbitrary sequences of states tending to balance. On bounded windows the signed share error divided by d is the linearization in the assignment, conditional ticket and conditional winner deviations plus a uniformly vanishing error. The assignment and ticket coordinates first change the viable share by their linear effects, then the winner-share error adds to it. On dividing by R the quadratic cost is \(\sigma_s^2\) times the inverse covariance form of those limiting Gaussian coordinates in units \(\sqrt K\). Minimizing a positive quadratic form under one linear constraint gives the reciprocal projected variance. The signed contrast has squared norm six, so the projected variance is \(6H_1\) by H4b (5). This proves (2). For finitely many successive updates all pre-update states stay in shrinking neighborhoods of critical balance except with probability superexponentially small at speed R. Use the same concentration argument with deviations much larger than d but tending to zero, and continuity of finitely many deterministic steps. The uniform conditional bounds therefore give the sum of (2) for the signed innovations over those dates.

### 2. Amplification up to an intermediate date

Use \(N,l_i\) and the two-date deviations \(Z_i\) of H4c, with the reference captured before a small fixed drop in density. In particular \(l_i\ge c_0\lambda_0^i\) for some \(\lambda_0>1\), \(l_{t}/l_i\ge c_0\lambda_0^{t-i}\), and \(d l_N\) is bounded above and bounded away from zero. Put \(b_i=d l_i\) and \(m=\lfloor N/2\rfloor\). Then \(b_m\to0\). Also \(N=F_K+O(1)=O(\log K)\).

We use “negligible at speed R” for an event whose upper log probability divided by R tends to minus infinity. The full-step bounds give
\[
 \Pr\left(\sum_{i\ge j}^{N}\frac{\|\xi_i\|}{d\,l_i}>u\right)
 \le C\sum_{i\ge j}\exp[-c_1 R u^2\lambda_0^{2j}\lambda_0^{i-j}].   \tag{3}
\]
Indeed allocate the total tolerance u in a decreasing geometric series of ratio \(\lambda_0^{-1/2}\) starting at j. Use the one-step concentration for density and shares, uniformly up to the stopped date. This holds about the deterministic map by absorbing mean errors \(O(K^{-1})\) into the constants, since the denominators stay positive in the tube. No independence of the innovations or union factor of order \(\log K\) is needed. This removes the later dates at an arbitrarily large exponential rate by increasing the fixed j. For \(j=1\) choose a fixed large u to achieve any desired finite rate bound.

Let \(U_K\) be the **signed** linear share response at m, divided by \(b_m\), to these stopped innovations. For fixed initial j, linear propagation of the first j impulses gives limiting weights \(r^{-i}\) on \(\xi_i^s/d\) by H4c (9) and its proof. The remaining weights satisfy the product bound leading to (3). The finite sum has rate
\[
     y^2\,\sigma_s^2\big/\left(6 H_1\sum_{i=1}^j r^{-2i}\right)
\]
by minimizing the sum of (2). Thus \(U_K\) has rate \(y^2\). Explicitly, compare a closed interval or exterior set with its fixed enlargement for the truncated sum, adding the tail bound (3). For a lower bound take a smaller open interval and subtract that tail bound, choosing j so the latter has strictly higher cost. Then send j to infinity and shrink the comparison margins. Intervals and exterior sets suffice below.

Except at any prescribed large rate cost, the full state at m equals the reference plus
\[
        b_m(0,0,U_K v,U_K v/r)+o(b_m),                              \tag{4}
\]
where \(v=(1,1,1,-1,-1,-1)/6\) maps the signed difference to its share vector. The precise meaning is that for every fixed error tolerance in units \(b_m\) and every finite rate budget B, the larger-error event has probability at most \(e^{-BR}\) for sufficiently large K. To see it, impose a large fixed bound on the total in (3). Apply the H4c product bound and sum of geometric quadratic remainders with scale \(b_i\) in place of \(l_i/\sqrt K\). The maximum normalized quadratic error through m is \(O(b_m)\), so the tube cannot be left and rounding of initial counts costs \(O(1/(Kd))=o(1)\). In the linear term, complementary blocks and the error in the previous signed coordinate from each of a fixed number of early impulses vanish after normalization. Control the remaining impulses by (3). This proves (4) including its rate interpretation.

### 3. Passing the deterministic cut

Fix a small \(\eta\in(0,1)\), a large amplitude bound M and a finite rate budget B. Exchange triangles if needed. For \(|U_K|\le M\), compare the stochastic state to the deterministic prism trajectory with initial current bias \(d|U_K|\) and old bias zero. The deterministic trajectory has the same expansion (4), uniformly on this set, by the quadratic estimate and ratio convergence in H4d. At \(t=N-L\), choose a sufficiently large **fixed** L so \(b_t\) is small. As in the state comparison of H4d the normalized errors from m to t are bounded by a constant times their initial normalized error plus
\(\sum_{i>m}\|\xi_i\|/b_i\). The Gronwall factor is bounded since \(\sum_{i=m}^t b_i\le C b_t\). This follows by first restricting to errors below a fixed small tolerance in these units, then choosing the error at m and the later innovation sum small enough to prevent exit. By (3)–(4) all comparisons hold at any fixed precision with exception probability at most \(e^{-BR}\), enlarging the rate budget for each component first.

On \(1+\eta\le |U_K|\le M\), the deterministic comparison reaches an open, uniformly protected region within a fixed number of further steps after date t. On \(|U_K|\le1-\eta\) it reaches a small rectangle of low densities within such a time, with the current density still bounded away from zero at first entry into the chosen smaller target. For detail, use H4d's compactness argument with \(d\) as the amplitude scale. Both \(d l_N\) and \(b_t\) for fixed L are bounded below. At t the signed separation from the exact cut is at least \(\eta b_t\) to linear order. The \(O_M(b_t^2)\) remainder can be made smaller than half that, also on the previous layer. The signs and densities are ordered along the deterministic prism slice. The limiting cut trajectory tends to the lower positive root, and the strictly separated ordered trajectory cannot approach it. If the lower limiting trajectory has zero sign, it has the reference's strictly lower densities and descends. Thus on the retained closed amplitude ranges the two fates have uniform finite-time witnesses, with strict margins by compactness. For the stochastic comparison choose the precision at t accordingly. Ordinary finite-time concentration through these further steps costs at most \(C\exp(-c_\eta K)\), negligible at speed R. This step covers small deviations **outside** the slice.

On the high side the uniform protection argument of H4b implies survival to \(\exp(cK)\) with the same type of exponentially small exception, choosing c sufficiently small for the common protected region. On the low side use the stopped decline bound in H4c. The chance of escape is at most \(C\exp(-c_2 K)\log K\). The chance of positive count at h without escape is at most \(C K\rho^{h-N-O_\eta(1)}\) with \(0<\rho<1\). Both are negligible at speed R for the stated h. In particular one need not approximate the low lifetime by a deterministic value in a large-deviation tail.

Take B and \(M^2\) larger than \((1+2\eta)^2\), with \(M>1+2\eta\). A lower bound follows from \(|U_K|\in(1+\eta,1+2\eta)\), subtracting the exceptions. An upper bound uses the event \(|U_K|\ge1-\eta\) and adds the exceptions. The log probability divided by R is therefore between \(-(1+\eta)^2\) in the limit inferior and \(-(1-\eta)^2\) in the limit superior. Send \(\eta\) down to zero. This proves (1).

## A snapshot in a universe of finite age

This section makes **additional** assumptions. On each of H dates, including the present date, begin an independent Poisson number of histories with mean \(\lambda_K>0\). They do not interact or compete, even if several occur on one date. Histories share the same preparation, parameters and K. A sample is visible at integer age j exactly when \(T>j\). Count one detection per visible history, regardless of occupied fraction. There are no time delays or artifacts in this comparison. The finite age H is a bound on past arrival times, not an instrument's integration time.

The number observed now has the Poisson law of mean \(\lambda_K B_K(H)\), where **in this section only** \(B_K(H)\) denotes the exposure sum
\[
       B_K(H)=\sum_{j=0}^{H-1}\Pr(T>j)=E\min(T,H).                    \tag{5}
\]
This follows by independent thinning. Conditional on any positive count, take one detection uniformly. Its age Z has distribution
\[
        \Pr(Z<h\mid\text{detected})=B_K(h)/B_K(H),\quad 0\le h\le H   \tag{6}
\]
for integer h. These identities and the underlying length weighting are elementary sampling facts. In particular, lack of a detection is a separate event with probability \(\exp(-\lambda_K B_K(H))\).

Use \(H\le e^{cK}\) as in (1) and suppose
\[
                 R^{-1}\log(H/\log K)\longrightarrow b.
\]
The following statements are about the above ensemble as K grows.

* If \(b<1\), \(B_K(H)\sim\min(H,T_0)\). When the minimum diverges, the conditional age divided by that minimum converges to the uniform distribution on [0,1].
* If \(1<b\le+\infty\), \(B_K(H)=H\exp[-R+o(R)]\). For every fixed \(\eta>0\), the probability that a detection has age below \(H\exp(-\eta R)\) tends to zero. In particular a fraction tending to one of detections have age far greater than a typical complete lifetime.
* At \(b=1\) the log exposure relative to \(\log K\) is \(o(R)\). These results leave the age mixture unresolved there.

**Proof.** The low-side argument above, for fixed \(\eta>0\), gives
\[
 B_K(H)\le \min\{H,\ T_0+C_\eta+
                H\exp[-((1-\eta)^2+o(1))R]\}.                       \tag{7}
\]
Indeed by a deterministic date \(N+C_\eta'\) all but the indicated fraction are in a small rectangle or extinct. The rectangle can be made invariant under the deterministic evolution with strict margins in the updated coordinate. Use the common bounded time for the deterministic witnesses and concentration up to that date. From there, the stopped mean is at most \(\log K/|\log a|+O(1)\) by the low-density proof (its upper bound allows arbitrarily small initial counts), plus at most H times the exponentially small escape probability. This expectation bound uses the actual state at that date, with no conditioning on subsequent innovations.

For \(b<1\) choose \((1-\eta)^2>b\), so the last term is \(o(\log K)\). Use \(T/T_0\to1\) in probability from H4c to obtain the matching lower bound, including \(H=o(\log K)\). Apply (6) also to fractions of \(\min(H,T_0)\) to obtain the uniform limit. For \(b\ge1\), the bound \(H\Pr(T>H)\) and (1) give the lower exponential rate. Combine with (7), then take \(\eta\) to zero. At b equal to 1 this determines only the logarithmic statement. For \(b>1\), apply (7) at \(\lceil H e^{-\eta R}\rceil\) with a possibly smaller tolerance, and divide by the lower bound at H. This gives the asserted age concentration on a logarithmic scale.

For example, when b is finite and exceeds one, set \(h=\lceil(\log K)e^{aR}\rceil\) for any \(0<a<b\). A **newly initiated** history has probability \(\exp(-R+o(R))\) of surviving past h. A uniformly selected **detection** has probability tending to one of already having reached that age. These two limits require neither an infinite stationary past nor a long typical lifetime.

### Sampling limits and changes of observer

- In a sample of M independent newly initiated histories the count surviving to any horizon as in (1) is binomial. If \(\limsup (\log M)/R<1\), the chance of seeing any tends to zero. For \(\liminf (\log M)/R>1\) the count divided by its mean tends to one. These statements follow by expectation and the binomial variance. There is no conclusion on the equality boundary. For a snapshot of age H with \(b>1\), the expected detection count is the expected number of births \(\lambda_K H\) times \(\exp(-R+o(R))\). An overwhelmingly old conditional sample can therefore coexist with an almost certain empty survey.
- If the probability of recording each active history is bounded above and below by fixed positive constants, thinning changes the sums by at most constant factors. The exponential comparison and rarity of young detections for \(b>1\) persist. Uniformity of the young age distribution need not. The age or state dependent thinning must act independently across histories for the Poisson statement.
- With efficiency \(e^{-\tau j}\) at age j and fixed \(\tau>0\), even H tending to infinity gives a finite exposure sum tending to \(1/(1-e^{-\tau})\) and a geometric detected age by dominated convergence. This erases the old-age dominance. Conversely a record visible after activity ends changes the indicator in (5) and can give very old detections for short-lived systems. An observational null alone does not identify these cases. A single flash arriving along one light cone and a long interval of emission also have different selection rules.
- K and H are mathematical indices in an uncalibrated family, not the size or age of the Milky Way. Shared resources, delayed communication, variable formation history and non-Poisson arrivals can invalidate the assumed observer. In particular, a finite number of available sites can cap the birth count long before the exponential sampling scale. The example supplies a counterexample to inferring ordinary lifetime statistics from detection ages without accounting for selection.
