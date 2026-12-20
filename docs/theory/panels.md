# One, two or three observations of the same system

[Question](../../research/design/H-panels.md) · [Dynamics](audience.md) · [Local expansion and noise](audience-proof.md)

This calculation gives a second comparison of access rules. Keep the balanced, fixed, strictly interior hypotheses in H2 throughout. Compare **independent repetitions** of a preparation, with a fixed number T of consecutive updates per repetition. The observer knows the two initial totals and receives all subsequent totals of either kind A or kind B. Here A denotes observation of viable and seated counts. B denotes seated counts only. In formulas for samples of labels we will also use A and B as *counts*, explicitly indicated there. Every new system has the specified balanced starting counts, including the uniform random assignment. The same two rules are being compared in every repetition. This use of replicated units is strong. It gives no license to pool different planets, times or unknown preparations this way.

## Claims for checking

Take δ fixed and positive for the sign experiment. Compare +δ against −δ at fixed mean visibility κ, so that **both** rules must be feasible. The comparison against zero can instead take any feasible nonzero δ. Define
\[
 I=J^2,\qquad J=1/\sqrt V\quad\text{or}\quad J=s/\sqrt U
\]
for A or B respectively. Use all H2 constants at the balanced high root. In particular \(N\) is the number of active users **per site**, \(L=N\mu\) the corresponding viable load, and \(\mu=a+b\kappa N\) the mean per user. V is the balanced ticket variance per site. Define
\[
  M={(k-1)(k-2)\over k^3},\quad m_2={(k-1)\over k^2},
  \qquad v_c=V_c(\delta),\quad D=D(\delta).
\]
Here both \(v_c\) and D are even in δ. Let \(\nu=E[T_{\rm site}(T_{\rm site}-1)]\) at balance, for a single assigned **active** position after the exposure mixture and ticket failures. The change in that factorial moment from a blank to a visible mark is \(b_2=2g^2 R(1-x)(p-q)\) where q is the blank high probability. Put
\[
\begin{aligned}
 B_0&=\delta^2 b^2 N^2 m_2,&
 B_1&=\delta^2 b^2\frac{N^3(k-1)(L/k-v_c)}{k L^2},\\
 G&=2\mu^3-3\nu\mu+
       3\frac{N^2}{k^2}\delta^2 b(2b\mu-b_2),\\
 H_0&=8\delta^3 b^3 N^2 M,&
 H_1&=4\delta^3 b^3 N^5 M G/L^3,&
 H_{12}&=8\delta^5 b^5 N^6 M/(k^2 L^2),\\
 A_2&=b\delta (k-1)D .
\end{aligned}                                                     \tag{1}
\]
The first update uses the index 0. Letters H in these constants are unrelated to Hermite polynomials below.

**Proposed result.** In each row with a nonzero coefficient C, let the number of independent histories divided by \(K^p\) tend to r. The best equal-prior probability of identifying the rule tends to
\[
                         \Phi(\sqrt{r C}/2).                      \tag{2}
\]
Use one half if r is zero and one if r is infinite.

|Simple hypotheses|T|p|C|
|--|--:|--:|--|
|δ versus 0|1|2|\(I^2 B_0^2/2\)|
|δ versus 0|2|2|\(I^2 (B_0^2+B_1^2)/2\)|
|+δ versus −δ, k ≥ 3|1|5|\(I^3 H_0^2/6\)|
|+δ versus −δ, k ≥ 3|2|5|\(I^3 (H_0^2+H_1^2+3H_{12}^2)/6\)|
|δ versus 0|3|1|\(I A_2^2\)|
|+δ versus −δ|3|1|\(4 I A_2^2\)|

For k = 2 the opposite signs are **exactly** indistinguishable for T = 1 or 2, at every K in the preparation. Swap the labels of the old marks while leaving all current labels alone. Their counts are equal at both of these transitions. Swapping the old assignment is measure preserving and swaps the two kernels, including the law of the new user counts by label. This argument no longer applies at step 3.

The contrast between p = 5 and p = 1 comes from three different small effects. At the first date the mean is identical. The variance correction has no preferred sign. A third moment does. At the second date the filter is applied to an old layer that is **still balanced**. At the third date both layers may be imbalanced in a correlated way. The latter makes the mean informative at a much larger scale. For +δ versus −δ this increases information by a factor growing as the fourth power of K under the specified experiment. Longitudinal and one-time observations cannot in general be exchanged at a fixed price per observation.

## Proof strategy

Let \(X_t\) be the standardized viable shock computed around the neutral conditional mean at the actual observed aggregate state, using the constant V for variance normalization. Use the corresponding seated shock for scheme B with constant U. At bounded horizons these variables converge jointly to independent standard normals. Write \(h_1(x)=x,\ h_2(x)=x^2-1,\ h_3(x)=x^3-3x\). The first difference of the likelihoods, scaled by \(K^{p/2}\), is represented by the following polynomials under either reference law on the central region.
\[
\begin{array}{ll}
 \delta\text{ vs }0,\ T\le2&
  \frac{I}{2}\big[B_0 h_2(X_0)+{\bf1}_{T=2} B_1 h_2(X_1)\big],\\
 +\delta\text{ vs }-\delta,\ T\le2&
  \frac{J^3}{6}\big[H_0 h_3(X_0)+{\bf1}_{T=2}
       (H_1 h_3(X_1)+3 H_{12} h_1(X_0)h_2(X_1))\big],\\
 T=3&
  J A_2 h_1(X_2) \quad\text{or twice this for the sign comparison.}
\end{array}                                                       \tag{3}
\]
All these polynomials need **centering under the exact reference** if used in an accumulating statistic. A small error in a mean can cause a large displacement with \(K^5\) measurements. The table gives the second moments of (3) under independent standard normals.

Here and in the calculations below a central region bounds each standardized departure by a constant times \(\sqrt{\log K}\). Constants can be taken sufficiently large in succession for the complement to have probability smaller than any fixed inverse power, under either law. For fixed T this follows by the concentration estimates in the [local proof](audience-proof.md), using smoothness and the fixed initial counts. It suffices to prove that the **ratio minus one** equals \(K^{-p/2}\) times (3) with a remainder \(O(K^{-(p+1)/2}\operatorname{polylog} K)\) on such a region. A remainder \(o(K^{-p/2})\) in central mean square norm also suffices.

Indeed restrict and normalize both one-history laws on the central region, losing vanishing total variation for any bounded ratio of sample size to \(K^p\). The relative increment has expectation zero there. Its variance is \(K^{-p}(C+o(1))\) and its maximum tends to zero. The log of the product likelihood, by Taylor expansion and the independent triangular-array central limit theorem, tends under the reference law to a normal of mean \(-rC/2\) and variance rC. The statement for fixed finite r follows by taking the expectation of the smaller of one and the likelihood ratio. For r tending to infinity use arbitrarily large finite ratios by restriction to a subset. The same argument with the centered polynomials gives asymptotically attaining tests. Uncentered scores, nuisance parameters and selection of an advantageous window after looking at the data are outside the result.

The [calculation of (3)](panels-proof.md) works first with aggregate ticket observations. Under the neutral law placement is the same under both hypotheses conditional on the viable count. Passing from A to B on the central sets amounts to conditional expectation of the leading likelihood contrast. The fixed-time joint local Gaussian estimate in the [H2 proof](audience-proof.md) gives in the limit, at each time separately, a bivariate normal pair of correlation \(\rho=s\sqrt{V/U}\). The conditional mean of \(h_j(X)\) given the second coordinate y is \(\rho^j h_j(y)\), by the Gaussian generating function. This gives precisely the substitution of J for \(1/\sqrt V\) in (3). For more detail, polynomial moments of conditional expectations converge by first clipping each argument, using the joint local approximation in total variation with independent cell displacements and then removing clipping by the uniform moment bounds. The seated coordinates can be displaced independently of hidden ticket counts. The product case uses the change from counts to sequentially centered residuals, which is invertible on seated data. Rounding a conditioning coordinate back into its cell has a vanishing effect on the continuous limiting regression. Conditional expectation contracts mean square errors. These arguments also apply under the negative sign reference because its leading joint Gaussian is identical.
