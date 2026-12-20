# C2 · Nulls, cadence and conditional confidence

## Sample and events

See [reading notes](../../literature/notes/light.md) for Price et al. (BL), Margot et al. (M23), Gray and independent work. We use published aggregates only. We pose an explicitly hypothetical sampling model. For each target independently let the probability of owning a specified kind of transmitter be f. Conditional on ownership its probability of at least one qualified recovery under the actual visits is \(q_i\). Assume no spurious accepted detections. Then
\[
 P_0(f)=\prod_{i=1}^n(1-fq_i).
\]
This f is a common superpopulation probability for comparable targets. A fixed fraction of exactly n particular stars yields a different problem. For example, if exactly K are owners, each with equal q, the chance of missing them all is \((1-q)^K\). No extension to all stars in a disk follows from either calculation.

If zero signals are observed, invert \(P_0(f)=\alpha\) and cap the answer at 1. Report 1 if even \(P_0(1)\ge\alpha\). With any positive count use the trivial bound 1 for this zero-only rule. The rule covers with probability at least \(1-\alpha\), since undercoverage requires a zero and \(P_0(f)<\alpha\). It is not a posterior probability statement. With common efficiency q,
\[
 f_U = \min\{1,[1-\alpha^{1/n}]/q\}.
\]
Use 1 if \(q=0\). This is the binomial benchmark of M23. The Poisson approximation with rare recoveries has numerator \(-\log\alpha/n\). Efficiency remains model-dependent. A familywise statement across three bands would need an error allocation or a joint model. Overlapping stars cannot just be added.

If target i has \(c_i\) independent recovery opportunities conditional on one persistent owner, each with chance e, then \(q_i=1-(1-e)^{c_i}\). For fixed f in (0,1) the log null contribution \(\log(1-f+f(1-e)^c)\) is convex in c (log sum of exponentials). Under fixed total cadences and \(c_i\ge1\), transfer one extra visit from the most visited to the least visited whenever their counts differ by at least two. Each step lowers or preserves the null probability. Thus the most balanced integer allocation gives the tightest upper limit and concentrating all extras at one target gives the loosest. Perfect correlation of failures within a target gives the one-opportunity calculation. Neither case is established by catalog totals.

These formulas require equal prevalence independent of target selection. Even if \(P_0\) factorizes, allowing ownership probabilities \(f_i\) to concentrate on hard targets can defeat a bound on mean prevalence. With unknown q, the data can inform the product \(fq\) without separating its factors. A shared probability b of a blind survey changes the zero probability to \(b+(1-b)P_0(f)\), conditional on otherwise working as above. If \(b\ge\alpha\), an unconditional zero-only procedure of this form cannot give any nontrivial upper bound. An independent blind chance b per target is different and simply multiplies each \(q_i\) by \(1-b\).

## Duty and confirmation

Three on-source integrations are separated by reference pointings in BL. For illustration take starts 0,10,20 min and integration width 5 min, ignoring slews. Survival of a real pipeline depends on signal-to-noise ratio, drift, interference and vetoes. Below we model temporal eligibility alone. A second factor for remaining detection is assumed independent for illustration.

For k stationary pointings with instantaneous on probability d and otherwise arbitrary dependence, a union bound on missed pointings gives sharp bounds on all k being lit,
\[
 \max(0,1-k(1-d))\ \le q_{\rm time}\le\ d .
\]
For equally spaced visits at gap h, a periodic signal of period h and a uniformly random phase attains the upper bound. Period kh with one connected on interval of length \(khd\) attains the lower bound, since the k phase-shifted off intervals either tile/cover the circle or are disjoint. This construction is stationary. Its periods are thought experiments. In particular \(d=1/2\) allows zero triple confirmation without any permanent equipment failures.

A memoryless switch with correlation time \(\tau\) has off-to-on rate \(d/\tau\), on-to-off rate \((1-d)/\tau\), and stationary row vector \(\pi=(1-d,d)\). Its transition matrix is
\[
 P(t)=\mathbf1\pi+e^{-t/\tau}(I-\mathbf1\pi).
\]
For k visits of length w with start-to-start spacing \(h\ge w>0\), the chance that each passes a specified test is
\[
 \begin{array}{ll}
 \text{midpoint on} & d P_{11}(h)^{k-1},\\
 \text{entire intervals on} & d\,e^{-(1-d)kw/\tau}P_{11}(h-w)^{k-1},\\
 \text{any on time per interval} &\pi Q[P(h-w)Q]^{k-1}\mathbf1,
 \end{array}
\]
where \(Q=P(w)-\operatorname{diag}(e^{-dw/\tau},0)\) removes paths that were off throughout, and index 1 indicates on. At fixed interior d, as \(\tau\to\infty\) all three approach d. As \(\tau\downarrow0\) they approach \(d^k,0,1\) respectively. Neither extreme is a calibrated integration threshold. A fractional light-time rule or a spectral filter could require a richer model.

## Time-slot experiment

Let M permissible nonoverlapping slots include any required reference times. The true potential recoveries, before a final mark, are a fixed hidden subset A of m slots. A design chooses k distinct slots S. It succeeds only if \(S\subseteq A\). The schedule cannot itself affect the emission state. All k-subsets are feasible in this mathematical exercise.

**Proposition.** Among randomized schedules the best worst-case success probability is
\[
  v(M,m,k)=\frac{\binom{m}{k}}{\binom{M}{k}}.
\]
It is zero for \(m<k\). A uniform k-subset achieves it for every fixed A. Conversely, against a uniform random m-subset, every deterministic schedule has probability \(\binom{M-k}{m-k}/\binom M m=v\) for \(m\ge k\). This also holds for any random schedule independent of A. Its worst case cannot exceed its average. This finite minimax argument uses only symmetry. For a specified pattern family such as a single contiguous block, a different design can do better.

For an independent uniform choice for **each target**, conditional on any fixed potential hit sets of the same size m, the set-inclusion events are independent with probability v. Even correlation of the patterns does not matter conditional on those counts, given independent randomization. Ownership and the separate recovery mark must also meet the sampling assumptions. The bound here includes the randomness of schedule assignment. If the actual times are already fixed, conditional inference requires a law for the hit sets.

For a **common** uniform schedule suppose each owner has one contiguous cyclic block of m lit slots with an independent random phase. For realized S let \(a_S\) be the fraction of phases for which \(S\subseteq A\). Given S the null is \((1-fe a_S)^n\). Averaged over S this is at least \((1-fev)^n\) by convexity for \(n\ge2\). As \(n\to\infty\) with \(fe>0\) it tends to the fraction of schedules with \(a_S=0\). In a real experiment the realized S would be known. A working schedule may give a strong conditional bound. A blind one gives none. The averaged example demonstrates why a marginal efficiency pooled over a design is insufficient to justify a product likelihood. It does not say that all common observing strategies are inferior.

[Results and data](../../results/survey/README.md) · [implementation](../../genesis/survey.py).
