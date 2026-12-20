# A stopped occupation bound for public reads

[Contact law](public-use.md) · [Origin weights and predictions](origins.md)

A first-hit distribution alone does not control the average work on histories with exceptionally many contacts. The following argument is for matched placement in G1 with the G2 reading law, **fixed** supercritical \(\rho>1\), fixed coefficients and \(H=\sqrt K\). Write \(W_t,R_t,J_t\) for counts of writer-only, reader-only and complete controllers. Use S for the first round with \(J_t\ge\lceil zH\rceil\), z fixed positive, capped by a deterministic \(T_K\le cH\). Infinity for the uncapped time is allowed. Let \(C_S\) include public reads made by the controllers in census S. Then
\[
              \sup_K E C_S^m<\infty \qquad(m=1,2,\ldots).
              \tag{1}
\]
Constants can depend sensitively on the rule, c and z. If the cap also satisfies \(T_K-\log_\rho H\to+\infty\), (1) allows all three normalized means in [equation (2)](origins.md) to be interpreted as limits of the corresponding finite expectations, assigning zero to misses. Indeed S then includes every bounded phase-relative window eventually. The limiting probability of a hit through the cap is the limiting probability of any hit, by the lower window and eventual upper bounds in G2. On hits the normalizer is bounded away from zero, and the absolute differences and count of nonzero differences are bounded by \(C_S\). Uniform integrability follows by a higher moment of (1). Without the stated cap no such moment result is assumed.

## Controlling the incomplete groups

Use a pre-operation filtration. The current offsets and the categories of marks at each position (blank, match, mismatch, previous identity where applicable) are given. Draw fresh increments, uniform blanks, resets and delivery shocks after conditioning. Thus, conditional on this past, operation counts are independent by site. Copying random variables can be preassigned independently to the viable tickets, ignoring any tickets not ultimately seated.

Before S every J count is at most \(bH\) for a fixed b. There are constants \(B_W,B_R,a>0\) such that, with probability at least \(1-O((T_K+1)e^{-aH})\), both single groups stay below \(B_WH,B_RH\) up to and including S. To see this, stop at the first violation.

* The old W-only group can give at most a binomial number with parameters \(W_t,g\) to the new one. Old bare positions add at most a sum of K independent indicators of probability \(u/H\) each, R-only parents at most \(2R_t\) indicators of probability \(u/H\) each. Include all \(2J_t\) potential children as an upper bound. Even taking \(R_t\le K\), the extra mean apart from J is at most \(3uH\). Choose \(B_W\) with \((1-g)B_W>3u+2b+1\). The conditional chance of exceeding the bound is exponentially small in H by the binomial exponential bound.
* At most \((B_W+b)H\) current R-only readers can see a nonblank mark, by the previous writer count (initially none). Count all their potential children. Blank R-only readers have bounded independent outputs of mean \(A<1\), using at most \(B_R H\) trials. Include all offspring from W-only and J, and at most a binomial contribution with K trials of probability \(v/H\) from bare. Choose \((1-A)B_R>4(B_W+b)+v+1\). The same exponential estimate follows by bounded-sum and binomial concentration.

Sum the probabilities of a first violation. These estimates did not condition on all future bounds holding.

## Opposite drifts

Now let \(\sigma\) be the earlier of S and that first violation. We need conditional estimates **only while** \(t<\sigma\). All nonreaders together supply independent zero-one outputs with mean sum at most \(\gamma K\). Readers give only \(O(H)\) tickets. Except with conditional probability \(e^{-\Omega(K)}\) all tickets fit with at least \(\epsilon K\) places to spare, for example \(\epsilon=(1-\gamma)/3\) at large K. Even without seating all tickets, on this same high-probability event the free pool after reservations has at least \(\epsilon K\) seats. The number of its nonblank marks is at most \((B_W+b)H\). Conditional on reservations, each pooled ticket on the event therefore has probability \(O(H^{-1})\) to find a nonblank. This estimate uses the event about ticket numbers before pooling.

Classify J by agreement of **its own** two offsets, and separately by input mark \(s=0,1,2\) (blank, matching reader, mismatching reader). Extend G1's \(a_s,r_s\) to the third mark using high probability \((1-p)/(d-1)\). On agreeing J give weight \(h_s\) for s equal to 0,1 using the positive right eigenvector of G1. Set
\[
        h_2=\{(a_2-\lambda r_2)h_0+\lambda r_2 h_1\}/\rho>0.
\]
Write L for the sum of these agreeing weights. Each retained agreeing family sees its matching mark on reservations, and a blank to leading order in the pool. The loss of either circuit in a given child has probability \(O(H^{-1})\). The exceptional placement event can cost at most twice the maximum weight per parent. Thus the contribution per current agreeing parent to next L has conditional expectation at least \(\rho h_s-O(H^{-1})\), uniformly over the three marks. New origins have nonnegative weight. For large K,
\[
               E_t L_{t+1}\ge(1+\delta)L_t .
\]

On disagreeing J instead give the positive weight \(a_s\). Write Z for their sum. An inherited child sees a mismatching mark on reservations and sees at most a blank in expectation to leading order in the pool, in the sense that its weight is at most \(a_0+O(H^{-1})\) on average. Here \(a_2<a_0<1\). Per current disagreeing parent the expected inherited weight is at most \(a_s a_0+O(H^{-1})\). Agreeing parents cannot have directly disagreeing complete children. All new origins together have conditional expected count at most
\[
             (\beta uv+\ell)+u(2B_R)+v B_W ,
\]
by counting potential children and a necessary missing acquisition. Thus for some fixed \(D_0<\infty,\delta>0\), shrinking the previous \(\delta\) if needed,
\[
 E_t Z_{t+1}\le(1-\delta)Z_t+D_0,\qquad
 E_t[(L-Z)_{t+1}-(L-Z)_t]\ge a_* J_t-D_0
\]
for a fixed \(a_*>0\). This use of a signed function avoids inferring uniform growth of mismatched origins.

For any time i before the stop, \(E_i L_\sigma=O(H)\) uniformly. At the terminal transition nonbare parents could only give \(O(H)\) children, and the contribution of bare parents to J can be bounded by summing their new-origin counts over **all** remaining rounds, with conditional expectation \(O(T_K)\). Also \(Z_i=O(H)\). Sum the last drift inequality until \(\sigma\) to obtain a constant A' with
\[
 E_i\sum_{i\le t<\sigma} J_t/H\ \le A'.
\]
This bound holds on every history, with a zero sum on already stopped paths. Put \(V=\sum_{t<\sigma}J_t/H\). Ordering the indices of \(V^m\), including repeated indices, and conditioning successively at the next-to-last index shows \(E V^m\le m!(A')^m\). For repeated indices the preceding factor is already measurable at that time. Thus V has a uniform exponential moment for sufficiently small positive argument.

## From positions to contacts

Let \(X_{t+1}\) count public reads in census \(t+1\). On the high-probability seating event, no reservation can transfer a mark between complete origins. There are at most \(J_t\) free destinations marked by J. Pooled tickets from all nonbare parents number \(O(H)\). The count reaching these destinations is hypergeometric conditional on the margins and has exponential moment at argument \(\theta>0\) at most
\[
        \exp\{c_1(e^\theta-1)J_t/H\}.
\]
For example expand in powers of \(e^\theta-1\) and bound each falling-factorial moment by the corresponding power of the binomial mean. Conditional on the assignments, bare parents reaching the remaining J sites can supply complete children only by simultaneous acquisition, with independent probabilities \((\beta uv+\ell)/K\). Their moment is absorbed into the same bound by increasing \(c_1\). On the exceptional event \(X_{t+1}\le J_t\le bH\), so the conditional moment for fixed \(\theta\) before \(\sigma\) is bounded by \(\exp\{c_1(e^\theta-1)J_t/H+e^{-c_2 K}\}\) with some \(c_2>0\).

Iterating this bound gives \(E\exp\{\theta C_\sigma-c_1(e^\theta-1)V-T_K e^{-c_2K}\}\le1\). Cauchy–Schwarz and the exponential moment of V now bound \(E\exp(\theta C_\sigma/2)\) uniformly at small \(\theta>0\). Finally \(C_S\le bH T_K\) even on paths violating the single-group bounds. Their exponentially small probability absorbs every fixed power of this last quantity. This proves (1).
