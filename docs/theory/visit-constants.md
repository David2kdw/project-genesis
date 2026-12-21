# I4i · Sharp costs of feedback and recurrence for a reciprocal silence bound

[Research question](../../research/design/I-sharp.md) · [General rates](visit-budget.md) · [Stationary histories](stationary-visits.md) · [Conditional independence](return-visits.md) · [Finite schedules](visit-risk.md) · [Reading record](../../literature/notes/intervals.md)

Here a finite comparison in which a carefully chosen first-hit schedule outperforms a simple second-hit estimator motivates a different question. What is the smallest possible error among **all** algorithms with the stated form of observation? This note gives asymptotic equivalents in several models. The distinction between statistical uncertainty, cost per local query and elapsed physical time matters throughout.

## 1. Results

Fix \(H_j=1/(j+1)\) for \(1\le j\le B\). There are arbitrarily many independent fields with the same law. Ineligible fields never report. The conditional probability \(h_j\) of no positive bit through visit j given eligibility satisfies \(h_j\le H_j\). Visits always mean the next bit of a pre-existing sequence, advancing only that field. The target is the eligibility probability \(\pi\). Count every observed bit against the hard budget B. We allow independent randomization, including when preassigning the lengths of the records, and squared loss. Use these nested classes of eligible histories.

* **General** allows arbitrary temporal dependence and change.
* **Stationary** requires invariance of the law under shifting the sequence one visit, without requiring ergodicity.
* **Mixture** draws a probability \(U>0\) for the field once. Conditional on U all bits are independent Bernoulli(U). The distribution of U among eligible fields is **unknown** and has to satisfy the same silence constraint. It need not have a density or be bounded away from zero.

Write \(l=\log B\), using natural logarithms, and \(Z_2=\sum_{k\ge1}k^{-2}\). Each entry in the table gives the limit equivalent of the minimax mean squared risk as \(B\to\infty\), except the explicitly bracketed entry. Thus the ratio of the optimum risk to the given expression tends to one.

|Observation policy|General|Stationary|Mixture|
|---|---:|---:|---:|
|Fixed depths, first hit only|\(l^2/(4B)\)|\(l^2/(4B)\)|\(l^2/(4B)\)|
|Fixed depths, all bits|\(l^2/(4B)\)|between the adjacent entries|\(l^2/(4 Z_2 B)\)|
|Adaptive, no more observations after a hit in that field|\(l^2/(16B)\)|\(l^2/(16B)\)|\(l^2/(16B)\)|
|Fully adaptive|\(l^2/(16B)\)|\(l/B\)|\(l/(8B)\)|

A fixed-depth plan may give different numbers of visits to different fields. It cannot spend saved visits elsewhere in response to a hit. The first row sees each date of first success or its right censoring, without the later bits. In the third row even the choice of when to stop after misses may depend on the entire record so far. All optima include arbitrary estimators. The table is conditional on a particular reciprocal upper bound. It does not say how to establish that bound or what a reliable extraterrestrial observation would be.

## 2. Budget conventions and concentration

We first analyze hypothetical independent samples with a predetermined number of fields, possibly depending on an independent pilot. On exceeding the remaining budget, return \(1/2\). If lengths are to be fixed before observation, draw them all in advance and use the constant instead if they add up to more than B. Project final estimates to the unit interval. The risk is bounded by the raw mean squared error in the hypothetical experiment plus the probability of overflow. Equivalently couple the plans up to their first difference. All the overflow probabilities below are \(o(B^{-1})\). Integer rounding is down unless specified otherwise. Only sufficiently large B matters in the proof.

When using a pilot, spend at most \(B_0=\lceil\sqrt B\rceil\) visits on \(\lfloor B_0/\lceil l\rceil\rfloor\) separate fields with \(\lceil l\rceil\) visits each, estimating \(\pi\) by the observed fraction ever positive. Write \(\widetilde\pi\) for this estimate, \(b=B-B_0\) and \(\delta=l^{-1/8}\). Its bias magnitude is at most \(1/(1+\lceil l\rceil)\). By a bounded-average concentration bound,
\[
                   P(|\widetilde\pi-\pi|>\delta)=o(B^{-1})
\]
uniformly. For first-hit-only pilots skip any follow-up to success and discard the savings. Only use the following estimators on fresh fields. Bounds conditional on the good pilot event below hold for every pilot in that event. On its complement use the bound of one on the projected loss, without needing to detect that event in the algorithm.

For costs we use the usual independent bounded-sum Bernstein bound \(\exp[-t^2/(2(V+Kt/3))]\) for excess t, summed variance V and largest individual cost K. It follows by taking products of the centered moment generating bounds from the exponential series, bounding moments of order \(r\ge2\) by \(K^{r-2}\) times the variance. In particular when total mean is at most B, \(V\le KB\). In every application K is at most \(\sqrt B\) times a fixed power of l and the margin t is at least B divided by a fixed power of l. This proves the asserted overflow bounds.

## 3. Two upper bounds using only first reports

Take \(M=\lfloor\sqrt B\rfloor\), \(L_M=\sum_{j=1}^M1/j\sim l/2\). Use nested reach counts \(N_j=\lfloor x/j\rfloor\), following the first \(N_j\) fields to depth j unless a hit occurs. Let \(X_j\) count first hits at j in that group and estimate by \(\sum X_j/N_j\). Fields already hit remain in the denominators. The squared bias is at most \(H_M^2\). Since first hits on different dates within one field are disjoint and \(x/M\to\infty\), the variance is at most
\[
 \sum_{j\le M}\frac{\pi(h_{j-1}-h_j)}{N_j}
       \le(1+o(1))\frac{\pi L_M}{x}.
\]
With \(x=B/L_M\), the full cost of the fixed allocation is at most B, proving the first upper bound.

For adaptive use, spend the pilot and set \(x=b/[(1-\widetilde\pi+3\delta)L_M]\). The actual cost is a sum of independent counts bounded by M, with total expectation
\[
 \sum_{j\le M}N_j(1-\pi+\pi h_{j-1})
        \le x[(1-\pi)L_M+\pi Z_2].
\]
On good pilots this is below b by at least a fixed multiple of \(B\delta\). This permits the budget convention of §2. The variance bound becomes
\((1+o(1))\pi(1-\pi+O(\delta))L_M^2/B\).
Maximizing \(\pi(1-\pi)\) gives the third-row upper bound for all classes. It also proves the general fully adaptive upper bound.

## 4. A stationary block estimator

Use \(M=\lfloor\sqrt B\rfloor,\ k=\lfloor\sqrt l\rfloor\). For one fresh field, observe k successive bits. For each start \(i=1,\ldots,k\) let \(Z_i\) be zero at a miss or, after a hit, the wait through the next hit capped at M. When needed extend observations after the block only through the next hit or expiration of the last credit. Put \(S=\sum_{i=1}^k Z_i\).

The [return identity](stationary-visits.md) gives \(E Z_i=\pi(1-h_M)\) and \(E Z_i^2\le2\pi L_M\) for each i. Crucially, no independence of these credits is assumed. If \(Z_j>0\), the earlier credited intervals within this field are disjoint and end no later than j. Thus \(\sum_{i<j} Z_i\le k\) on this event, and
\[
             E S^2\le 2k\pi L_M+2 k E S\le2k L_M+2k^2.
\]
The number of extra visits is at most \(\sum_{i=1}^k (Z_i-k+i)_+\). Its expectation is at most
\(\sum_{u=0}^{k-1}\pi(h_u-h_M)\le L_k\), by (1) of I4d. Take
\(n=\lfloor B/(k+L_k+1)\rfloor\)
fields. This leaves an expected margin at least n. Individual costs are bounded by \(k+M\). Estimate by the average of S/k, with the budget rule of §2. The squared bias is at most \(H_M^2\), the variance at most
\[
      \frac{2 L_M+2k}{n k}\sim\frac{l}{B}.
\]
The factor of two relative to planning one start per two visits comes from reusing observations for several starts. Large k would introduce a contribution of order k/B from variation between fields. The choice above keeps it lower order.

## 5. Mixture model upper bounds

### Preassigned lengths with all hits counted

Let \(M=\lfloor\sqrt B\, l^2\rfloor\), \(C_M=\sum_{m=1}^M1/[m(m+1)]\). Give a field m visits with probability \(1/[C_M m(m+1)]\), independently across fields. If its count is \(r>0\), credit \(W=C_M(m+1)/(Z_2 r)\). Otherwise credit zero. The mean conditional on \(U=u>0\) is
\[
 E[W\mid u]=\frac1{Z_2}\sum_{r=1}^M\frac1{r^2}
                  P(\mathrm{Bin}(M,u)\ge r).
\]
Indeed \(r/m\) times the probability of r hits in m trials is the probability that the rth hit occurs exactly on trial m. For \(Y\sim\mathrm{Bin}(M,u)\), the missing part is at most \(2 E[1/(1+Y)]/Z_2\) by the reciprocal-square tail bound. Averaged among eligible fields, \(E[1/(1+Y)]=\sum_{j=0}^M h_j/(M+1)\le L_{M+1}/(M+1)\), where the division applies to the whole sum. This identity follows by integrating the generating polynomial over the unit interval.

For the second moment write \(b_{mr}(u)\) for the binomial count probability. Then
\[
 E[W^2\mid u]=\frac{C_M}{Z_2^2}\sum_{r=1}^M \frac1{r^2}
                   \sum_{m=r}^M (1+1/m)b_{mr}(u).
\]
The inner sum without \(1/m\) is bounded by \(\sum_{j=0}^M(1-u)^j\). In fact \(u\sum_{m=r}^M b_{mr}(u)=P(\mathrm{Bin}(M+1,u)\ge r+1)\) by counting the last required hit, and the assertion follows by comparison to at least one hit. The sum of the terms with \(1/m\) is at most \(1/r\) by the preceding rth-hit identity. Hence \(E W^2\le C_M(L_{M+1}/Z_2+O(1))\). The mean cost is \((L_{M+1}-1)/C_M\). Use \(n=\lfloor B C_M/L_{M+1}\rfloor\) fields and average. The cost margin is at least n, the squared bias negligible, and the variance has upper equivalent \(l^2/(4Z_2 B)\). This design uses *all* successes in each record.

### Adaptive lengths and several fresh waits

After the pilot take \(k=\lfloor l^{1/2}\rfloor,\ D=\lfloor l^{1/4}\rfloor,\ R=\lfloor\sqrt B/k\rfloor\). Observe each field up to its first success or k visits. If no success, credit zero. Otherwise run D successive experiments on that field. In each, wait for a fresh success for at most kR visits. Count the number of k-visit blocks started, **ending the experiment immediately on success**, and start the next experiment on the next bit. Credit the average W of the D block counts.

Given \(U=u>0\), put \(v=1-(1-u)^k\). Selection has probability v. Conditional on selection the D counts are independent geometric(v) variables capped at R. This uses independence of the future after each bounded stopping date. The mean credit conditional on u before selection equals \(1-(1-u)^{kR}\). By summation of the tails of one count G,
\[
 v E[G^2\mid u,\text{selected}]\le2\sum_{i=0}^{R-1}(1-v)^i,\qquad
 v E[G\mid u,\text{selected}]^2\le\sum_{i=0}^{R-1}(1-v)^i.
\]
For the second bound use \(v E G\le1\). Therefore
\[
 E W^2\le\pi(1+2/D)\sum_{i=0}^{R-1} h_{ki}
       \le\pi(1+2/D)(1+L_R/k).
\]
The initial expected cost is at most \(k(1-\pi)+\pi L_k\). For each follow-up experiment the expected cost including selection is at most \(E[v/u\mid\text{eligible}]\pi\le\pi L_k\). This is why observing the whole final block after a success would be inefficient. Take
\[
 n=\left\lfloor\frac{b}{k(1-\widetilde\pi+3\delta)}\right\rfloor .
\]
Since \((D+1)L_k=o(k\delta)\), the expected margin on good pilots exceeds a constant times \(B\delta\), and a field costs at most \(k+DkR\). Apply §2. The squared bias before projection is at most \(H_{kR}^2\). The variance is at most
\[
 (1+o(1))\frac{\pi(1-\pi+O(\delta))(k+L_R)}{B}
 \le(1+o(1))\frac{l}{8B}.
\]
The multiple waits reduce conditional sampling variance where the eligible fields are hardest to observe. This use of several waits need not be valid under a stationary process with memory.

## 6. Information bound for an adaptive transcript

The following asymptotics are uniform over the local parameter interval and over permitted policies. Fix constants \(0<\pi_0<1,\ 0<e<1\), independent of B. We can take limits in these constants **after** the large-budget limit. Use paths \(s\mapsto P_s\) with \(|s|\le w\) and affine target \(\pi_s\). Use the prior density proportional to \((1-(s/w)^2)^2\) on this interval. Its information is \(O(1/w^2)\).

Here the one-dimensional [van Trees inequality](../../literature/notes/intervals.md) follows directly. Condition on any independent algorithm seed and pad a short transcript with deterministic symbols. For each finite B the observations are on a finite tree of bits or, in a more informative experiment, also have marks with a common dominating measure. All nonzero conditional densities used below have parameter-independent support and smooth positive factors, with bounded scores for fixed B. Integrate the derivative of the joint density of parameter and transcript against \(\widehat\pi-\pi_s\). Integration by parts gives \(\pi'_s\), which is constant, because the prior vanishes at the endpoints. Projection makes the estimator bounded. Cauchy–Schwarz and the conditional mean zero of each score give
\[
 \sup_{|s|\le w} E_s(\widehat\pi-\pi_s)^2
 \ge \frac{(\pi'_s)^2}{O(w^{-2})+\sup_{|s|\le w} I_s},
 \qquad I_s=\sum_{i=1}^B E_s I_{s,i}.                              \tag{3}
\]
Here \(I_{s,i}\) is the Fisher information of the next observation conditional on the past and the seed. Conditional on a fixed transcript the policy's choices contribute no additional derivative. Score increments are orthogonal in mean square to the prior score and to each other. Inactive observations after the procedure ends have zero information. The derivation covers randomized choices by including their independent seed in the integration.

## 7. Perturbing a distribution of visibilities

Write \(a=\pi_0(1-e)\). The baseline unconditional U law has mass \(1-\pi_0\) at zero, mass \(\pi_0 e\) at one and constant density a between zero and one. For any of the perturbations below replace the density by \(a(1+s f(u))\) and subtract \(a s\int_0^1 f\) from the mass at zero, keeping the atom at one unchanged. In each case \(w\max f=o(1)\). Hence \(\pi_s=\pi_0+o(1)\) lies in the open unit interval for large B. The unconditional eligible tail through j misses is at most \(a(1+o(1))/(j+1)\) for every \(j\ge1\), ensuring the required conditional bound by the fixed slack e.

### First hits only

Take
\[
 M_0=\lfloor\sqrt B/l\rfloor,\qquad
 f(u)=\min(M_0,1/u){\bf1}_{u\le1/l},\qquad
 w=B^{-1/2}l^{1/4}.
\]
The product \(w M_0=o(1)\). We have
\[
                   \pi'_s=a[1+\log(M_0/l)]\sim a l/2,\qquad
                   w^{-2}=o(B).
\]
Write \(p_j=P_s(T=j)\), using primes for s derivatives. For all j, \(p_j\ge a(1-o(1))/[j(j+1)]\) and \(p_j=O(j^{-2})\), including the first date. Moreover
\[
        0\le p'_j=a\int_0^1 u(1-u)^{j-1} f(u)\,du
                 \le a\min\{1/l,1/j\}.
\]
Let \(R_j=P_s(T\ge j)\ge1-\pi_0-o(1)\). Then \(|R'_j|\le C\min(j/l,1+\log j)\). After \(j-1\) misses the conditional success probability is \(q_j=p_j/R_j\) and the information in its bit is
\[
             \frac{(p'_j-q_j R'_j)^2}{p_j R_j(1-q_j)}.              \tag{4}
\]
For \(j\le\sqrt l\) this is \(o(1)\) because \(q_j=O(j^{-2})\), \(1-q_j\) is bounded below by the inactive mass and the numerator is \(O(1/l^2)\). At larger j, \(q_jR'_j=o(1/j)\), \(q_j=o(1)\) uniformly. Thus every adaptive visit before the first hit has information at most \(a/(1-\pi_0)+o(1)\). By (3) the lower constant multiplying \(l^2/B\) is at least \(a(1-\pi_0)/4\). Choose \(\pi_0=1/2\) and send e to zero. This proves the third row of the table even inside the mixture class.

For a preassigned jth visit the probability of still receiving information is \(R_j\), so the unconditional contribution is at most \(a+o(1)\). No reuse of the saved visits is allowed here. Thus the lower constant is at least \(a/4\). Send \(\pi_0\) to one and e to zero, proving the first row.

For the general class remove all successes after the first, independently of the sampling policy. This operation changes no first-hit law. There is now no information after a hit even if future observations are permitted. Equations (3)–(4) with the two corresponding visiting rules give the two remaining general lower bounds.

### Preassigned lengths, all hits allowed

Use the same local perturbation, without removing any hits. At one field of length m the count r is sufficient since order conditional on count is uniform. For \(1\le r\le m\), its mass is at least \(a(1-o(1))/(m+1)\), using the uniform integral of each binomial probability. Its derivative is at most
\[
              a\int_0^1 b_{mr}(u)\frac{du}{u}=a/r
\]
by the beta integral. The zero count has mass bounded below, and derivative in absolute value at most \(a\min(m/l,1+\log m)\), by integrating \(1-(1-u)^m\) against f. For \(m>\sqrt l\) it follows that the information per field is bounded by
\[
       \frac{a(m+1)}{1-o(1)}\sum_{r=1}^m r^{-2}
          + O((1+\log m)^2)\le (a Z_2+o(1))m .
\]
For smaller m, the sum of positive-count derivatives is bounded by \(am/l\), so their summed squares are at most \((am/l)^2\). The information per visit is then \(o(1)\). Sum over any assigned lengths. Formula (3) now gives the constant \(a/(4 Z_2)\), arbitrarily near \(1/(4 Z_2)\).

### Full adaptation and conditional independence

Use \(M=\lfloor\sqrt B\rfloor,\ f(u)=\min(M,1/u)\) without the indicator and \(w=B^{-1/2}l^{-1/4}\). We have \(\pi'_s\sim a l/2\) and \(w^{-2}=o(B l)\). Give the algorithm the value of U upon the first hit. After that hit further bits have known conditional law and zero information. The enhanced experiment can simulate the original one.

After \(j-1\) misses let \(\nu_j(du)=u(1-u)^{j-1}\mu_s(du)\) be the unnormalized success-mark measure, where \(\mu_s\) is the unconditional law of U. The success part of the next observation has measure \(\nu_j/R_j\). Its score at u is \(g_s(u)-R'_j/R_j\), where \(g_s=f/(1+s f)\) on the continuous part and zero at the atom. We have
\[
  \int g_s^2\,d\nu_j
  \le(1+o(1))a\int_0^1 u f(u)^2\,du
  =(1+o(1))a(\log M+1/2).
\]
The cross and normalization terms in the integrated squared score are uniformly \(O(1)\). Indeed \(\int g_s\,d\nu_j=p'_j\le a/j\), \(p_j=O(j^{-2})\), \(|R'_j|=O(1+\log j)\), and \(R_j\) is bounded below. The miss contributes \(O(1)\) since \(|q'_j|=O(1)\) and its probability is bounded below. Therefore the information per visit is at most \((a/(1-\pi_0)+o(1))l/2\). This yields a lower constant \(a(1-\pi_0)/2\) at scale \(l/B\), approaching \(1/8\) at \(\pi_0=1/2,\ e\downarrow0\).

## 8. A stationary renewal family for the remaining lower bound

The remaining sharp equivalent is for full adaptation and arbitrary stationary histories. The post-hit bits may now carry information even given the first wait. In a lower bound we must account for a policy that preferentially follows a long gap or switches among many fields.

### A family with slack in every silence bound

Use \(M=\lfloor\sqrt B\rfloor,\ w=B^{-1/2}l^{-1/4}\) again. Define a probability law on positive integer lengths,
\[
 a_k=(1-e)\frac{2}{(k+1)(k+2)}+e{\bf1}_{k=1},\qquad
 \mu=1/\sum_{k\ge1}(a_k/k),\qquad
 g_k=\mu a_k/k .
\]
The gaps **starting at hits** will initially have law g with mean \(\mu\). At a typical date the enclosing gap has the length-biased law a. For any such gap law of finite mean, the stationary eligible sequence can be constructed by drawing that enclosing length and a uniform first hit position in it, then taking independent renewal intervals from hits onward. Equivalently the current countdown has mass \(\sum_{k\ge j} g_k/\mu\) at j. It decreases by one each visit until reporting at one, then refreshes independently from g. The mass at \(j+1\) plus \(g_j/\mu\) equals the mass at j, proving stationarity.

At the baseline the conditional first-hit masses are \((1-e)/[j(j+1)]\) for \(j\ge2\), with an extra point mass e at the first date in addition to the first term. This follows by telescoping the sum of \(a_k/k\). The silence tail at each positive j is \((1-e)/(1+j)\).

For a random length K put \(m_0=E_g(K\wedge M)\), \(v_k=(k\wedge M)-m_0\). Replace the gap distribution by \(g_{s,k}=g_k(1+s v_k)\) with mean \(\mu_s\), conditional stationary initialization as above, and set
\[
 \rho=\pi_0/\mu,\qquad \pi_s=\rho\mu_s .
\]
This makes the unconditional intensity of hits equal to \(\rho\) throughout. Since \(w\max|v_k|=o(1)\), \(g_s\) is a law uniformly within a \(1+o(1)\) relative factor of g. The same holds for its length-biased counterpart, so its eligible silence curve still satisfies the upper bound. The eligibility probability remains in the interior. Also
\[
 \pi'_s=\rho E_g[Kv_K]
        =\pi_0\big((1-e)l+O(1)\big),\qquad
 E_g[v_K^2]=\mu\big((1-e)l+O(1)\big).                            \tag{5}
\]
Indeed \(\sum_{k\le M} k a_k=2(1-e)\log M+O(1)\), \(m_0\le\mu\), and both \(M\sum_{k>M}a_k\) and \(M^2\sum_{k>M}a_k/k\) are bounded.

### Charging information to completed or censored gaps

Before the first success in a field, \(p_j=\rho\sum_{k\ge j}g_{s,k}\) is of order \(j^{-2}\) and \(p'_j=O(1/j)\), uniformly. Therefore (4) is \(O(1)\) on every such visit. Here \(R_j\ge1-\pi_s\), \(|R'_j|\le C(1+\log j)\), and \(1-q_j\) is bounded below. The contribution of these visits together is \(O(B)\).

After a hit the next gap is independent of the past. If observed through a fixed maximum c of visits, its complete record consists of whether it has ended and the ending date if so. Its information \(I_c\) is bounded by full gap information
\[
 I_{\rm full}=\sum_k\frac{g_k v_k^2}{1+s v_k}
             =(1+o(1))\mu(1-e)l .
\]
This inequality follows by grouping tail dates and Cauchy–Schwarz. For any fixed integer D, \(I_c=O_D(1)\) for \(c\le D\), since each of the first D masses has bounded score and the residual probability has positive lower bound depending only on D. The cost has expectation \(E_{g_s}(K\wedge c)\). For \(c>D\) this is at least \((1-o(1))E_g(K\wedge D)\). Consequently
\[
       \limsup_{B\to\infty}\sup_{1\le c\le B,\ |s|\le w}
             \frac{I_c}{l\,E_{g_s}(K\wedge c)}\le1-e.              \tag{6}
\]
First take a fixed D, then let it increase. The mean of the truncated length increases to \(\mu\).

This comparison applies to arbitrary adaptive censoring here. Construct independent stacks of future gaps for each field, used only after the first report. Index a possible gap by its field and its position in that stack. There are at most B named fields and B used positions per field if fields are numbered in order of first visit. The sum of conditional bit information in (3) contributed by this gap, when visited, is the sum of the information of its successive Bernoulli hazards **at the ages reached**. At a hit its last bit is counted for the gap that just ended. On an empty gap record this sum is zero.

To compute the expectation of that sum, fix the independent algorithm seed and all the input randomness other than this gap length, for a fixed s. Whether the gap is reached does not depend on its unused length. Run the same choices on a hypothetical continuation returning no hit for this gap through the entire remaining experiment. Let c be the number of local visits that the policy would then make in this gap, zero if it is never visited. The actual number through its end or censoring is \(K\wedge c\), regardless of interleaving with other fields. Up to this point observations agree with the hypothetical ones except possibly at the last visit. Given the fixed randomness, averaging the *original* successive hazard information values over K gives exactly \(I_c\) by the information chain rule for a censored gap. This conditioning is used only to average the charges, without appending that randomness to the experiment or taking a derivative of its law. Averaging and summing (6) over gap indices thus bounds all post-hit information by \((1-e+o(1)) B l\). This step avoids treating a length-biased selected gap as if it were an unselected complete sample.

Now apply (3) with (5) and \(w^{-2}=o(B l)\). The lower constant at scale \(l/B\) is at least \(\pi_0^2(1-e)\). Let \(\pi_0\) increase to one and e decrease to zero. This completes all the claimed equivalences.

## 9. Scope

An experiment with preassigned lengths and all later observations has an unresolved constant under the stationary class alone. The second row is bracketed by the mixture lower bound and general upper bound. Equality in the order calculation of [I4d](stationary-visits.md) leaves this issue open. The other differences among rows quantify distinct information or cost effects under assumptions. A finite survey need not reproduce the asymptotic ratios. In particular the exponents of l used to keep several remainders small can require very large B. The constructions show attainability and are not parameter recommendations. Even the form \(1/(1+j)\) expresses a presumption about weakly reporting fields which cannot be learned uniformly from finite records without further assumptions.
