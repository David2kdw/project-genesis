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
