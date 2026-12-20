# When interleaving changes finite lifetimes but preserves their log order

Consider the [finite renewal process](finite.md) with C labeled contexts, each with **one** sign. At each renewal draw a context uniformly, independently of the past. Each context's orientation changes with probability q per visit. Use the same fixed cue policy and parameters everywhere, no other turnover or erasure. No activity after loss. This is a restricted limit of the [finite simulator](../cohorts.md), not the full B4a–f process.

Record each context's sign *relative to its environment at the next visit*. The independent switch can be drawn immediately after writing, even if the simulator defers that draw until the next use. Unvisited registers do not change. Use \(j\in\{G,B,E\}\) for good, bad or empty. The empty case uses \(p_E=u,\ y_E=\mu=L+(H-L)u\). In the large, low-density limit let P be the positive two-state update kernel in [the scaling note](scaling.md). When allowing an empty state, extend by a row \(P_{E\cdot}\) obtained from the same writing function using u, with zero probability of entering E on any update. On every update either next sign still has probability at least \(\eta>0\) conditional on actions and recruitment. Begin with at least a fixed positive fraction of K carriers, and arbitrary initial signs including blanks.

## Product rather than sum of independent populations

There is **one** population. Each renewal uses one common register selected from the C and changes that register alone. Let \(A_s=\operatorname{diag}(y_j^{-s})P\). For a full bank the tilted one-step operator on all sign configurations is
\[
 {\cal A}_{s,C}=\frac{1}{C}\sum_{i=1}^C I^{\otimes(i-1)}\otimes A_s\otimes I^{\otimes(C-i)} .
\]
If \(A_s h=R(s)h\) with \(h>0\), then \(h^{\otimes C}\) is a positive eigenvector at the **same** eigenvalue \(R(s)\). Comparing row sums after similarity by the diagonal of this vector proves that no eigenvalue has larger modulus. For E, set
\(h_E=y_E^{-s}(P_{EG}h_G+P_{EB}h_B)/R(s)\).
This gives the same conclusion for the extended operator. Under a full stationary bank each sign has the usual stationary distribution and the average log growth g is unchanged. Interleaving can still shorten or lengthen clusters of mistakes over a finite horizon.

## Claims for a finite or slowly growing bank

With parameters fixed, the same mean and high-probability log orders as for one context hold in each of the following regimes.

- If \(y_B>1\), \(\log E T=\Theta(K)\) for **any** C. Every possible match probability is at least \(p_B\), so the uniform growth and loss bounds are unchanged.
- If \(y_B<1,\ g>0\), and \(C=o(\log K)\), then \(\log ET/\log K\to s_*\), with \(R(s_*)=1\), and \(\log T/\log K\to s_*\) in probability.
- If \(y_B=1,\ g>0\), and \(C=o(K^{1/3})\), then \(\log ET/K^{1/3}\to I\) and \(\log T/K^{1/3}\to I\) in probability with the **same** constant as in [the critical result](critical.md).

These conditions include any fixed positive integer C. They are sufficient conditions. They are not claimed to be sharp growth limits.

### Justifying the polynomial case

Normalize the one-context h of each tilt to have maximum one including E. Set \(H(\mathbf j)=\prod_i h_{j_i}\), so \(e^{-a C}\le H\le1\) for a fixed a. Use
\(f_s(n,\mathbf j)=(n\vee1)^{-s}H(\mathbf j)\).
For one visited index the ratio of products cancels at every other index. The small-density moment approximation from the scaling note has uniform error over three local states and hence over C and every configuration. At large counts \(n\ge\delta K\) the upper bound \(E f_s(N',\mathbf J')\le C_0 K^{-s}\) holds with constant independent of the bank. The supermartingale and submartingale inequalities in the original proof therefore hold on the same strip for fixed tilts \(0<r<s_*<s\).

At the low exit the minimum of \(f_r\) loses a factor \(e^{-O(C)}=K^{-o(1)}\). Thus the probability of early loss by t is at most \((1+t)K^{-r+o(1)}\). The probability of remaining in the strip t steps is bounded by \(K^{r+o(1)}\beta^t\) for \(\beta<1\), as before.

For the descent starting anywhere, prescribe a single visit to each index in the next C steps, in **any order**, and force each resulting sign bad using its independent uniform draw. The probability of the prescription is at least
\[
 C! C^{-C}\eta^C\ge e^{-C}\eta^C .
\]
Premature extinction already suffices. Now every register is bad. A further l forced bad draws keep it so, regardless of which is chosen. Use
\(a_K=\delta(e^{-a C}/2)^{1/s}\), where a is the product bound for tilt s. Choose \(l=O(1+C)\) so \(y_B^l<a_K/2\). Conditional on the forcing, the count reaches \(n\le a_KK\) with probability at least 1/2, using the expected count bound in the one-context proof. The entire preparation has probability \(K^{-o(1)}\), and \(a_KK\) exceeds the fixed lower boundary eventually. In the strip below this new starting threshold the initial \(f_s\) is at least \(2(\delta K)^{-s}\) while a high exit contributes at most \((\delta K)^{-s}\). The low-exit probability is at least \(c K^{-s}\) uniformly. Truncating at a large constant times \(\log K\) and using the same final loss step works as before. This proves the upper bound \(ET\le K^{s+o(1)}\) and the matching orders by varying r and s.

### Justifying the critical case

For the lower bound in [the critical proof](critical.md) give every G and E a weight \(h_G\) and every B weight one. Both G and E have multipliers strictly greater than one. With \(b=K^{1/3}\) use the same count test function times the product of these weights. The one-step ratio again cancels all unvisited factors, so each local sign gives the required inequality. The minimum weight at the low exit is \(e^{-O(C)}=e^{-o(b)}\), negligible on the log scale of that proof.

For the upper bound prepare an all-bad bank as above, at additional negative log cost \(O(C)=o(b)\). All subsequent steps in the constructive descent event keep that bank entirely bad. Conditional on being in that set, the joint law of count and staying in the set is exactly the one-state killed kernel used in the proof, because the chosen context is always bad. The estimates on entering, crossing and leaving the strip remain applicable. This proves the same coefficient.

## Why one must specify memory initialization and the order of limits

The chance of revisiting a context by any fixed time t is at most \(t(t-1)/(2C)\), by the union bound on pairs of visits. With empty registers the finite trajectory up to t thus agrees with a private-only process except on an event of at most this probability. With an initially independent bank of good probability v it agrees instead with a process drawing **one fresh common sign** with probability v at each visit. The second comparison retains correlation among different carriers within a visit.

For each fixed K the uniform one-step probability of loss at least \(e^{-HK}\) bounds the survival tails by a common summable sequence. Thus even the mean tends to that of the corresponding fresh-input process as \(C\to\infty\) first. Its log exponent in the prefilled case when \(y_B<1<y_G\) and \(g>0\) solves
\(v y_G^{-s}+(1-v)y_B^{-s}=1\),
which can differ from the correlated-sign root. The proof for one context applies with a constant refresh probability v. If the bank starts empty and \(\mu>1\), private-only renewal has an exponential mean. Moreover, for \(C\ge e^{aK}\) and \(t=\lfloor e^{bK}\rfloor\) with b sufficiently small and \(2b<a\), the collision bound tends to zero and private-only survival to t tends to one. Thus an empty bank at this extreme scaling can have exponential lifetime **even when every fixed C gives polynomial order**. This limit spends an exponentially growing storage and labeling budget. It is a mathematical counterexample to unrestricted interchange of limits, not a plausible storage architecture.

A global clock on nonvisited contexts, mutation, an expanding strategy repertoire, context-specific capacities, signs retained for more than one visit, or a history-dependent visit rule changes the operator. This proof says nothing about an invariance for those variants. See [calculations](../../results/banks/README.md) and [evolving contrasts](../../results/search/README.md).
