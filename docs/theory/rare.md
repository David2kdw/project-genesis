# How much chronology survives when almost everything is old?

[D2i plan](../../research/design/D-rare.md) · [Joint extension](../../research/design/D-index.md) · [Finite reader](finite_epochs.md) · [Calculations](../../results/rare/README.md)

## Model and distinction

Keep the same real-valued contrast, arbitrary additive origin and Gaussian change. Write \(X_i=1\) for a fresh trace and \(X_i=0\) for an old one. The reader gets
\[
 Y_i=\theta-D X_i+\sqrt{s}Z_i,\quad i=1,\ldots,m,\qquad R\sim P_{R\mid X}.
\]
Here \(D\sim N(0,2)\), \(X_i\) iid Bernoulli with probability \(p=p_m\), and \(Z_i\) iid standard normal, all independent before forming the observations. The age report \(R\) depends only on the true dates and independent randomness. It has no access to values, observation errors or levels. The target is \(\theta-D\), loss is squared error, risk averages over all other variables and takes a supremum over \(\theta\). The reader knows the laws. We allow arbitrary measurable estimates, with optimization over the observation protocol as specified below.

We use **mutual information** about the dates. In nats take \(B_m=I(R;X),\ b_m=B_m/\log(1/p)\). The normalized value is unchanged if both parts use bits. Costs of finding fresh records, transmitting coordinates, preserving a decoder or transporting material need not scale this way. In particular, a randomized index can have much larger entropy than its information about the dates. This is a deliberate abstraction.

In the independent class, \(R=(R_i)\) with the conditional law a product of channels \(P_{R_i\mid X_i}\). Probabilities and channels can differ by position, but there is no shared random choice. In the joint class \(R\) may depend on the entire date vector. The observation noises are never shared. Assume fixed \(s>0\) and
\[
 p\to0,\qquad mp\to\infty,\qquad mp^2\to0.
\]

**Theorem.** For sequences satisfying \(\limsup b_m\le k<\infty\), the lower limit of any worst-location risk is bounded below by the corresponding quantity below. Both bounds are attainable as limits. Define
\[
 g(n)=\frac{2s}{s+2n},\qquad K\sim{\rm Poisson}(k).
\]
| Protocol | Optimal limiting MSE |
|---|---|
| Independent | \(\mathbb E g(K)\) |
| Joint | \((1-\alpha)g(j)+\alpha g(j+1)\), where \(j=\lfloor k\rfloor,\ \alpha=k-j\) |

With no reports the optimum tends to 2 despite the diverging number of fresh records. For any \(k>0\) the joint optimum is strictly smaller, by discrete strict convexity and the spread of the Poisson law. Vanishing risk requires \(b_m\to\infty\). Conversely, any diverging normalized information **allowance** suffices in this regime. Spending that allowance on an arbitrary protocol need not help.

## A lemma for correlated residual dates

The crucial problem for a joint report is possible dependence among many individually unlikely fresh positions. A product approximation after conditioning would give an invalid argument.

Let \(P\) be product Bernoulli\((p)\) on \(n\le m\) sites. Let \(Q\) be any probability law on them with

1. \(dQ/dP\le p^{-L}\) for a fixed constant \(L\),
2. all vectors in its support having at most \(2mp\) ones,
3. \(\max_i Q(X_i=1)\le\epsilon_m\to0\).

Then for fixed \(c\ge0\) and independent \(X,X'\) **drawn from \(Q\)**,
\[
 \mathbb E_{Q\otimes Q}(1+c)^{X^\top X'}=1+o(1). \tag{1}
\]
The error is uniform under these constraints, also for \(c\) in bounded intervals by monotonicity.

**Step 1. Fixed-order intersections.** Write \(q_A=Q(X_i=1,\ i\in A)\), \(q_\varnothing=1\), \(S_j=\sum_{|A|=j}q_A^2\). For each fixed \(j\ge1\), \(S_j=o(1)\). First, a distribution with relative entropy at most \(C\log(1/p)\) from the product law has marginal probabilities \(u_i\) with
\[
 \sum_i d(u_i\|p)\le C\log(1/p)
\]
by entropy subadditivity, where \(d\) is binary relative entropy. The group \(u_i\le e^2p\) contributes at most \(e^4mp^2\) to \(\sum u_i^2\). For \(u>e^2p\),
\(d(u\|p)\ge u(\log(u/p)-1)\).
Thus \(e^2p<u\le\sqrt p\) contributes at most \(C\sqrt p\log(1/p)\). The remaining probabilities have sum bounded by \(C\log(1/p)/(\tfrac12\log(1/p)-1)\). Overall the square sum is bounded, and it vanishes if the largest marginal tends to zero. This proves the first step for \(S_1\).

For \(q_A\ge p^{j+2}\) with \(|A|=j\), conditioning on \(X_A=1\) gives the other coordinates a density relative to the remaining product at most \(p^{-L}/q_A\), so the square sum of conditional marginals is bounded by a constant depending on \(L,j\). For smaller \(q_A\) we need no conditional control. Summing over one added position,
\[
 (j+1) S_{j+1}\le C_{L,j} S_j +m^{j+1}p^{2(j+2)}=o(1).
\]
This proves the induction. Marginal bounds alone would not justify summing over unbounded \(j\).

**Step 2. Product kernel.** On one site use the self-adjoint kernel \(1+cxx'\) on \(L^2({\rm Bernoulli}(p))\). Its eigenvalues \(\lambda_0\ge\lambda_1\ge0\) have sum \(1+cp\), product \(cp(1-p)\), and \(\lambda_0\ge1\). The characteristic polynomial at 1 is \(-cp^2\). Hence
\[
 \lambda_0=1+O_c(p^2),\qquad \lambda_1=O_c(p).
\]
Take \(c>0\) as \(c=0\) is trivial. The positive normalized eigenfunction satisfies
\(\phi_0(1)/\phi_0(0)=1/(1-cp/\lambda_0)=1+O_c(p)\) and \(\phi_0(0)\le1\). Orthogonality and normalization give \(\sqrt p\,|\phi_1(x)|\le C_c(x+p)\).

Index tensor eigenfunctions by subsets \(A\), using \(\phi_1\) there and \(\phi_0\) elsewhere. The left side of (1) equals
\[
 \sum_A\lambda_0^{n-|A|}\lambda_1^{|A|}
  \left(\mathbb E_Q\prod_{i\in A}\phi_1(X_i)\prod_{i\notin A}\phi_0(X_i)\right)^2 .
\]
For \(|A|\ge J\) with fixed integer \(J>L\), Parseval on the density bounds the total by
\(\lambda_0^n (C_cp)^J\|dQ/dP\|_2^2\le (1+o(1))(C_cp)^J p^{-L}=o(1)\).
On the support of \(Q\), **any** subproduct of \(\phi_0\) is bounded above by \((1+O_c(p))^{2mp}=1+o(1)\). This gives at most \(1+o(1)\) for \(A=\varnothing\). For every fixed \(1\le j<J\) the contribution is bounded by a constant times
\[
 \sum_{|A|=j}\left(\sum_{B\subseteq A}p^{j-|B|}q_B\right)^2
 \le 2^j\sum_{h=0}^j(mp^2)^{j-h}S_h=o(1).
\]
The left side of (1) is at least one, proving the lemma. ∎


## Converse

Give the reader \(\theta\). Fixing even one such location lower-bounds the original worst-location risk. Under any report, perform the following *free* disclosures. Among unresolved indices whose conditional fresh probability given everything disclosed **about dates** exceeds \(a_m=1/\log(1/p)\), choose the first and reveal its true date. Update all probabilities including dependencies and repeat until none qualify. This procedure never uses \(Y\). Write \(W\) for the report and disclosure transcript, \(N\) for the number of fresh items thus confirmed and \(Q_W\) for the posterior on the unresolved positions. Under the product reference measure the yet unrevealed coordinates are independent Bernoulli\((p)\) at each step for a fixed report value and disclosure path. Denote this remaining reference law by \(P_W\).

The relative entropy chain rule applied to each initial posterior and its adaptive decision tree gives exactly
\[
 B_m=\mathbb E\left[\sum_{\text{visited }i}d(u_i\|p)
                      +{\rm KL}(Q_W\|P_W)\right], \tag{2}
\]
where \(u_i\) is the probability immediately **before** inspecting index \(i\). At each branch the next index is deterministic given the prefix and report, so there is no index cost in this decomposition. It is a split of the original relative entropy, not the information after giving away extra dates. Since \(\mathbb E\sum u_i=\mathbb E N\), we obtain
\[
 \mathbb E N\le B_m/(\log(a_m/p)-1)\le k+o(1).
\]

Conditional on \(W\), the unresolved Gaussian observations asymptotically carry no additional information about a bounded change, in **average total variation**. Here is a truncation argument to justify this precisely.

* Temporarily discard residual vectors with density \(dQ_W/dP_W>p^{-L}\) or more than \(2mp\) ones. The expected discarded probability is at most
\((B_m+1/e)/(L\log(1/p))+o(1)\).
For the first bound use the negative part of \(z\log z\) integrated against a probability measure. For the second, the original count is binomial with diverging mean, and dominates the remaining count.
* Omit transcripts losing more than half their conditional mass. Their probability is at most twice the preceding bound. Otherwise normalize the restricted distribution. It has density at most \(p^{-(L+1)}\) for all large \(m\), marginals at most \(2a_m\), and support as required in (1). Its total variation distance to the unrestricted conditional law is the removed mass.
* At fixed \(D\), a fresh Gaussian density divided by an old one has old-law first moment 1 and second moment \(e^{D^2/s}\). For the restricted conditional distribution the joint observation likelihood ratio relative to **all old** therefore has second moment (1) with \(c=e^{D^2/s}-1\). The squared chi distance tends to zero, uniformly on \(|D|\le H\) for each fixed \(H\). Cauchy–Schwarz bounds total variation by half its square root. Conditional on \(W,D\), the disclosed positions have known dates and independent errors, so including their values changes none of these bounds.
* Taking \(m\to\infty\) then \(L\to\infty\) proves the assertion on each compact change interval. For the full normal law bound variation by one in the tails and take \(H\to\infty\). The integral of \(e^{D^2/s}\) under that law can diverge. No step requires this integral to exist.

Thus one may compare the joint law of \(D,W,Y\) to a surrogate in which remaining observation values are drawn as old, preserving \(D,W\) and the values with disclosed dates. Their optimal squared-error risks for \(D\) differ by \(o(1)\). In detail, replace the target by \(D\) clipped to \([-H,H]\), also restricting estimates to this interval. Bounded loss then controls the difference by total variation times \(4H^2\). The square roots of the original and clipped risks differ at most by the root mean square of the clipped tail by the triangle inequality, uniformly in both experiments.

The surrogate risk is \(\mathbb E g(N)\). The transcript is independent of \(D\) and the only useful values are \(N\) noisy direct measurements of the change relative to the known old level. Normal conjugacy gives \(g\). Convexity of its piecewise linear interpolation and the bound on \(\mathbb E N\) prove the joint lower bound.

For independent reports, disclosures never change the other positions' probabilities. Thus \(N\) sums independent indicators, each with probability at most \(p\). Along any subsequence with \(\mathbb E N\to v\le k\), the generating function converges to that of a Poisson variable of mean \(v\), since the sum of squared success probabilities tends to zero. The expected decreasing function \(g\) has its smallest such limit at \(v=k\). This proves the independent lower bound.

## Matching protocols

*Independent.* Report an exact date with probability \(k/(mp)\), otherwise blank (eventually the probability is at most one). The total information is \(k h(p)/p\) nats, \(h\) binary entropy in nats. The normalized limit is \(k\), and the confirmed fresh count is binomial with mean \(k\), converging to Poisson.

*Joint.* For a fixed integer \(j\ge1\), send a uniformly random unordered set of \(j\) fresh locations if the count \(M\ge j\), otherwise a blank. The information is
\[
 h(P(M<j))+\mathbb E\,1_{\{M\ge j\}}
       \log\left[\binom mj\Big/\binom Mj\right]. \tag{3}
\]
This follows by subtracting conditional report entropy from the entropy of the blank-or-uniform output. The ratio of (3) to \(\log(1/p)\) tends to \(j\), since \(M/(mp)\to1\) in probability and \(\log m\le 2\log(1/p)\) eventually. The confirmed count tends to \(j\). For \(j=0\) send no information. Randomize between the two neighboring counts with probabilities \(1-\alpha,\alpha\) and include the independent choice in the message. Information averages across choices.

With \(N\) confirmed fresh observations use weight \(w=2N/(s+2N)\) on their average (zero weight when \(N=0\)) and \(1-w\) on the average of the other records. If all are confirmed fresh, use their average alone. The other-record average converges to \(\theta\) in mean square under either protocol. Indeed \(N\) is tight, \(M/m\to0\), and errors in the remaining average have conditional variance \(s/(m-N)\) when \(N<m\). The negligible exceptional case \(N=m\) is harmless. Replacing that average by \(\theta\) would give risk \(\mathbb E g(N)\) exactly. Cauchy–Schwarz bounds the resulting difference by \(o(1)\). This proves attainment without the oracle. If an exact finite information cap asymptotically equals \(k\log(1/p)\) with \(k>0\), reduce the independent revelation rate or independently suppress the joint protocol with a vanishing probability as needed.

If \(b_m\) stays bounded on a subsequence the converse prevents vanishing risk. With a diverging allowance, reveal each date independently at the largest probability up to one permitted by the allowance. The mean confirmed count goes to infinity. The average of these fresh values when available, or the full sample mean if there are none, has risk tending to zero. Separately, if \(mp\) stays bounded, even an oracle given all dates and the old level has loss \(\mathbb E g(M)\ge g(mp)>0\) along that subsequence. ∎


## Extension 1. The entropy of the whole message

The same optima survive when the allowance is on the discrete message entropy \(H(R)\) instead of \(I(R;X)\). The converse follows from \(H(R)\ge I(R;X)\). For independent attainment choose a fixed deterministic block of \(\lfloor k/p\rfloor\) indices and report their dates exactly. The others are always blank. The fresh count is again asymptotically Poisson of mean \(k\), and the message entropy is \(\lfloor k/p\rfloor h(p)\).

For a joint message scan dates in a fixed known order, stopping after \(j\) fresh traces or at the end. Report all confirmed fresh indices in that prefix, including any partial set if the end was reached early. The message and the stopped binary string determine one another. The prefix has random length \(\tau\le m\), with \(\{\tau\ge i\}\) determined by preceding dates. Thus
\[
 H(R)=h(p)\mathbb E\tau
     =\frac{h(p)}p\mathbb E\min(M,j).
\]
The first equality follows by the entropy chain rule padding the stopped string with blanks. The second follows by summing \(pP(\tau\ge i)\) over positions. This converges after normalization to \(j\), even though the mean number of inspected positions diverges as \(j/p\) for fixed positive \(j\). Randomize adjacent thresholds as before. The announced random choice adds at most one bit of entropy. The selected noise samples are still independent of the dates. The attainment proof applies with \(N=\min(M,j)\).

This result concerns mean entropy. It does not supply an encoder of fixed worst-case length. A reader must know the sampling convention and both systems assume cheap shared positional order. Exact entropy is also different from a guarantee of reading any particular message after corruption. If time inspections themselves have positive cost, it matters that the stopped and fixed-block readers both inspect \(O(1/p)\) positions on average at fixed nonzero normalized allowance.

## Extension 2. The current material itself may run out

Suppose \(mp\to\lambda\in(0,\infty)\), still \(p\to0\). Write \(M_\lambda\sim{\rm Poisson}(\lambda)\), and define \(t_j=\mathbb E\min(M_\lambda,j)\), \(v_j=\mathbb E g(\min(M_\lambda,j))\). In both information and entropy formulations the best limits are as follows.

* Independent reports give \(\mathbb E g({\rm Poisson}(\min(k,\lambda)))\), using notation for expectation over this Poisson count.
* Joint reports give the linear interpolation of the points \((t_j,v_j)\) at \(k<\lambda\). At \(k\ge\lambda\) both give \(\mathbb E g(M_\lambda)\). The two limits differ strictly at \(0<k<\lambda\).

**Proof.** In the converse the support truncation at \(2mp\) can be replaced by \(\sqrt m\) since \(M\) is tight and \(p\sqrt m\to0\). Only the bound on the subproducts of \(\phi_0\) used this truncation. We still obtain \(\mathbb E g(N)-o(1)\) as a lower bound, with \(\mathbb E N\le k+o(1)\) and \(N\le M\). The independent count is asymptotically Poisson on each converging subsequence of its mean. A fixed block of size \(\min(\lfloor k/p\rfloor,m)\) attains the corresponding optimum.

For joint reports write
\[
 \mathbb E g(N)=g(0)-\sum_{l\ge1}[g(l-1)-g(l)]P(N\ge l).
\]
The coefficients are positive and strictly decreasing. Each tail probability has cap \(P(M\ge l)\), and the sum of the tail probabilities is the available mean count. The largest possible reduction fills the caps in order, with at most one fractionally filled cap. This allocation is a decreasing sequence of probabilities, realized by a scan stopping at one of two consecutive counts. Convergence of \(M\) in law with bounded second moment justifies convergence of the caps and sums. At \(k\ge\lambda\) send all dates, whose normalized entropy tends to \(\lambda\). For \(0<k<\lambda\), the independent Poisson count has a positive tail at every finite order, hence cannot attain the unique optimum. ∎

When \(mp\to0\), \(P(M=0)\to1\), implying limiting risk 2 even with all dates. For positive finite \(\lambda\) the piecewise linear curve terminates at a positive error floor.

## Finite comparisons for a specified estimator

For a date-only protocol selecting \(n\) confirmed fresh values, let \(q=(M-n)/(m-n)\), \(w=2n/(s+2n)\). Conditional on those counts, the shrinkage estimate described above has error variance
\[
 w^2s/n+(1-w)^2[2(1-q)^2+s/(m-n)]. \tag{4}
\]
At \(n=0\) omit the first term, and at \(n=m\) use \(s/m\). This formula uses disjoint sets for the two averages. For random independent inspection at rate \(u\), \(n\sim{\rm Binomial}(m,pu)\), and \(M-n\) given \(n\) is binomial with \(m-n\) trials and probability \(p(1-u)/(1-pu)\). For the deterministic first \(l\) inspection positions, \(n\sim{\rm Binomial}(l,p)\) and \(M-n\sim{\rm Binomial}(m-l,p)\) independently. Uniformly choosing up to \(j\) and scanning until \(j\) yield the same risk (4) for every \(M\) as they choose the same number, although other readers can use their reports differently.

For uniform partial selection \(n=\min(M,j)\), the information is \(H(n)+\mathbb E\log[\binom mn/\binom Mn]\) by the calculation in (3). For a stop threshold giving the same information as an original all-or-blank protocol, choose the two adjacent thresholds bracketing the corresponding target \(pB_m/h(p)\) in expected **confirmed** count and announce the independent coin. A fixed prefix rounded stochastically to the same expected **inspection** count has equal mutual information. The all-or-blank protocol instead accesses the fresh set as a whole. Its inspection cost is not matched by this comparison.

For any reports the finite minimax risk lies above the full-date risk
\[
 \mathbb E\left[s/m+\frac{(1-M/m)^2s}{M(1-M/m)+s/2}\right]
 \ge\mathbb E g(M)
\]
by the [mask calculation](finite_epochs.md), and below the corresponding estimator risk. With a fixed small \(s\), well-separated old and current observations may already reveal their own dates. Thus a poor upper bound for one reader is not evidence that more effective readers cannot use unmarked traces.

### Paired verification

Conditional on the counts and selected positions, both estimation errors are centered jointly Gaussian. If \(a,b\) are the two per-position weights for selected and other records in the first estimator, \(d,e\) the corresponding weights in the second, and \(j,n\) their selected counts, each variance follows (4). Their covariance is
\[
 C=2be(m-M)^2+s[jae+nbd+(m-j-n)be+H(a-b)(d-e)]
\]
where \(H\) is the overlap. Conditional on \(j,n,M\) the overlap is hypergeometric for the originally simulated uniform index and random exact reports. Its mean and variance give \(\mathbb E C^2\) conditional on those counts. The conditional second moment of the difference of squared errors at fixed overlap is \(3(V_1^2+V_2^2)-2V_1V_2-4C^2\). Summing over the count law and subtracting squared mean gives the variance of the paired contrast. This independently checks the original full-array simulation without assuming that two methods on the same records are independent.
