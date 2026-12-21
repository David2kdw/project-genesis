# I4a · The price of equal visit counts under heterogeneous visibility

[Question and precursors](../../research/design/I-budget.md) · [Field mixtures](field-moments.md) · [Unequal allocation](visit-budget.md) · [Literature](../../literature/notes/intervals.md)

Here we let the per-field response probabilities vary arbitrarily, but retain independent repeats conditional on a fixed probability in each field. Let \(U_i\) be iid from a law G supported on \(K=\{0\}\cup[e,1]\), \(0<e<1\). The goal is \(\pi=G([e,1])\). Each of n fields yields \(Y_i\mid U_i\sim\operatorname{Bin}(m,U_i)\), independently for \(i=1,\ldots,n\). The number m is the same for every field. The order of its bits gives no additional information under the assumption. Resource costs in §3 count visits, with no charge for elapsed time.

The distinction between structural zeros and arbitrarily faint sources is central. Under the stated support restriction a positive site has at least probability e of at least one detection **per visit**, integrating the visibility of the activity itself. A laboratory estimate of electronic detection efficiency for signals known to be present does not supply e.

## 1. Exact ambiguity even with infinitely many fields

Let \(T_k(\cos t)=\cos(kt)\) be the Chebyshev polynomial of the first kind. Define
\[
 \Delta_k(x)=\frac{2}{1+T_k((1+x)/(1-x))}
            =\operatorname{sech}^2(k\operatorname{atanh}\sqrt{x}).
\]
The **largest** difference in \(\pi\) among two mixing laws with identical m-visit population distributions is exactly \(\Delta_m(e)\). Thus under squared loss the minimax error with the population distribution known is exactly \(\Delta_m(e)^2/4\), by taking the midpoint of the attainable extremes. Compactness ensures extrema exist for fixed positive e.

**Proof.** More generally fix \(0<e<b\le1\) and degree k. On \([e,b]\) the polynomial \(P(u)=T_k((b+e-2u)/(b-e))\) has absolute value at most one, and \(P(0)=M=T_k((b+e)/(b-e))\). If probability measures supported on \(\{0\}\cup[e,b]\) have matching moments through k, and their masses at zero satisfy \(z_1\ge z_2\), integrate P against their difference. Then
\[
 M(z_1-z_2)\le2-z_1-z_2\le2-(z_1-z_2).
\]
For sharpness take the k+1 increasing nodes \(u_j\) mapping to \(\cos(j\pi/k)\), \(0\le j\le k\), and Lagrange interpolation coefficients \(c_j\) for evaluating a polynomial at zero from those nodes. They have signs \((-1)^j\), so \(\sum |c_j|=\sum c_jP(u_j)=M\), and \(\sum c_j=1\). The signed measure
\(\delta_0-\sum c_j\delta_{u_j}\)
annihilates all these moments. The positive and negative parts each have mass \((1+M)/2\). Normalizing each gives two probability measures differing at zero by \(\Delta_k(e/b)\). Take \(k=m,b=1\) and use the [moment equivalence](field-moments.md). The hyperbolic expression follows by \(T_k(\cosh y)=\cosh(ky)\).

In particular, without a positive lower bound the supremum ambiguity is one for every finite m. It need not be attained. With e bounded away from one, the scale \(m\sqrt e\) governs the disappearance of exact ambiguity. This is a worst-case conclusion. For a particular fitted law much faster narrowing is possible.

## 2. Finite samples

For \(0<e\le1/2\) and \(m,n\ge1\) put
\[
 L=\log(2n),\qquad h=\min(m,L),\qquad W=\sqrt{me h}.
\]
Let R be the least worst-case mean squared error among all estimators. There are universal positive constants c,C (allowed to change from line to line) with
\[
 c\max\{1/n,\exp(-C W)\}\le R(n,m,e)\le
 C(1/n+\exp(-c W)).                                             \tag{1}
\]
Thus **uniform consistency** along a sequence requires and suffices that \(n\to\infty\) and \(me\min(m,\log(2n))\to\infty\). The two exponent constants are not identified by this proof. Methods for learning whole binomial mixtures or estimating unobserved symbols also use a competition between polynomial degree and variance. We give the argument for this support-gap functional, whose error need not be small just because the Wasserstein error is small.

### Lower bound

The \(1/n\) contribution follows by choosing \(U\in\{0,1\}\) and changing its mixing proportion by \(1/(6\sqrt n)\) from one half. See the [two-point argument](visit-budget.md). Put \(k=\lceil 2L\rceil\). If \(k\ge m\), use the exact ambiguity with \(b=1\) from §1. Since \(\operatorname{atanh}\sqrt e\le 2\sqrt e\) and \(m\le4h\), this suffices.

If \(k<m\), set \(b=k/(32m)\). When \(e>b/2\), \(W\ge L/\sqrt{32}\), so the \(1/n\) bound already suffices for suitable C. Otherwise the two measures of §1, now matching through degree k on the reduced domain, have separation at least
\[
 \exp(-4k\sqrt{e/b})\ge\exp(-C W).
\]
Their single count laws have generating functions \(E[(1+U(z-1))^m]\). The first k nonconstant terms match. The coefficient sum in absolute value for \((z-1)^j\) is \(2^j\), so their total variation is at most
\[
 \sum_{j>k}\binom mj (2b)^j
 \le\sum_{j>k}(\exp(1)/16)^j\le 1/(2n).
\]
We used \(\binom mj\le(\exp(1)m/j)^j\). Total variation of n independent observations is at most one half, by telescoping the product measures. The common-mass argument in I4b gives a squared error lower bound of one eighth the squared separation. This proves the first inequality.

### Upper bound

If \(me\ge L/2\), the ever-positive fraction has squared bias at most \(\exp(-2me)\) and variance at most \(1/(4n)\). Otherwise \(W\le L/\sqrt{2}\) and the case \(h<64\) is covered by increasing the universal constant, since then \(W\le h\) for \(h=m\), or \(W\le L\) for \(h=L\).

Take \(k=\lfloor h/64\rfloor\), so \(h/128\le k\le h/64\). Define \(\rho=e/(1-e)\), \(R_0=512k/m\), so \(R_0\ge4\rho\): use \(\rho\le1\) and \(m\rho\le2me<L\). Write
\[
 Q(x)=\frac{T_k((R_0+\rho-2x)/(R_0-\rho))}
           {T_k((R_0+\rho)/(R_0-\rho))}
      =\sum_{j=0}^{k}a_jx^j .
\]
Estimate the *zero* mass by the sample mean of \(g(Y)\), where \(g(j)=a_j/\binom mj\) for \(j\le k\) and zero otherwise. Project to \([0,1]\), then subtract from one. Before projection the conditional expectation is
\[
              E[g(Y)\mid U=u]=(1-u)^m Q(u/(1-u)).
\]
At \(u=0\) this equals one, and at \(u=1\) use the continuous value zero. For odds in \([\rho,R_0]\), the absolute value is at most \(2\exp(-2k\sqrt{\rho/R_0})\le2\exp(-W/128)\).

For larger odds and the variance bound, note that all k roots of Q are positive and no smaller than the corresponding roots after replacing \(\rho\) by zero. In that case the product of roots is \(R_0^k/2^{2k-1}\), from its constant and leading terms. Hence
\(\sum |a_j|R_0^j=\prod_{Q(z)=0}(1+R_0/z)\le8^k\).
For \(x\ge R_0\), bound the absolute conditional expectation by \(8^k(x/R_0)^k/(1+x)^m\), decreasing there since \(R_0\ge k/(m-k)\). Its value at \(R_0\) is at most \((8/513)^k\), because \((1+512 k/m)^{m/k}\ge513\). Also \(W\le h\) in this regime. The bias is therefore bounded by \(C\exp(-cW)\).

Finally \(R_0^j\binom mj\ge1\) for \(0\le j\le k\) by \(\binom mj\ge(m/j)^j\) for positive j. Thus the variance is at most \(64^k/n\le2\exp[-(1-\log(64)/64)L]\). Since \(W\le L/\sqrt{2}\), this is bounded by the same form. Projection can only reduce squared error. The constants in this construction are chosen for a short analytic argument and can be extremely inefficient at practical n.

## 3. The same budget under two designs

Let \(B\) be the maximum number of visits and \(A=Be\to\infty\). Among **all choices of one common m** and n with \(nm\le B\), the optimal worst-case squared risk has order
\[
                           \frac{\log A}{A}.
\]
For the upper bound take \(m=\lceil\log(A)/(2e)\rceil\), \(n=\lfloor B/m\rfloor\) and the ever-positive fraction. For the lower bound fix a sufficiently large constant K. If \(n\le K A/\log A\), use \(1/n\). Otherwise
\(W^2\le(A/n)\log(2n)\le(2/K)\log^2 A\)
for large A since \(\log(2n)/n\) decreases in this range. Choose K so \(C\sqrt{2/K}<1/2\) in the lower bound of (1). Then the lower bound is at least \(c A^{-1/2}\), enough for the claim. This restriction is on trial allocation, not on how the common-depth data are analyzed.

[I4b](visit-budget.md) proves that permitting **unequal depths** achieves squared risk of order \(1/A\), even under a more general tail condition. There is no conflict with the lower bound here. More fields can then be sampled briefly and only a fraction need a long follow-up. It would be incorrect to say that feedback itself saves the logarithm. A non-adaptive, deterministic choice of unequal depths already attains the improvement. Both results ignore all costs except visits and require the stated lower bound on effective visibility. They do not supply such a lower bound.

## 4. Finite rational benchmarks

[Trial plan](../../research/design/I-equaldemo.md) · [Implementation](../../genesis/equal_visits.py) · [Revised bounds](../../results/visit_equal/limits.csv) · [Correction record](../../research/journal/46a-correction.md)

These are alternative candidates to the intentionally conservative asymptotic construction in §2. All risks refer to **estimating a fraction**, not classifying each field.

### Lower bounds and reconstruction

For the submodel with \(U=0,1\), use a symmetric beta prior with each shape parameter \(\sqrt n/2\) on \(\pi\). The number Y of positive fields is binomial and the posterior mean is \((Y+\sqrt n/2)/(n+\sqrt n)\). Its risk is constant \(1/[4(1+\sqrt n)^2]\), by adding its variance and squared bias. The resulting Bayes lower bound can safely use \(\lceil\sqrt n\rceil\) in the denominator.

For §1 use doubling identities for T and exact rational inputs. For \(k<m\) improve the crude geometric sum from §2. The first term of the TV bound is \(\binom m{k+1}(2b)^{k+1}\), and the largest ratio after that is \(r=2b(m-k-1)/(k+2)\). Bound the sum by the first term divided by \(1-r\) if \(r<1\), capping at one. Write the bound as t. The common mass of the n-fold products is at least \((1-nt)_+\). At each common outcome the average of the two squared errors is at least \(\Delta_k(e/b)^2/4\), giving the lower bound used in the search.

To reconstruct the measures, take \(u_j=e+(b-e)\sin^2(j\pi/(2k))\). Put \(d_j=1/u_j\) with the first and last halved. Interpolation at zero gives \(|c_j|\) proportional to \(d_j\). Indeed the polynomial with roots \(\cos(j\pi/k)\) is proportional to \((1-x^2)T_k'(x)\), whose derivative has absolute value \(k^2\) at the interior roots and \(2k^2\) at the ends, by the trigonometric formula. The Lagrange coefficient is inversely proportional in magnitude to this derivative and to distance from the evaluation point. Use denominator \(\sum_{j\ {\rm even}} d_j\) for both sets of weights. The even law has no zero, the odd law receives additional mass \(\Delta_k(e/b)\) at zero.

[Reconstruction](../../experiments/visit_pairs.py) computes the binomial mixtures explicitly at 90 and 150 decimal digits. The moment check uses powers of \(u/b\), including the constant. To resolve small differences it evaluates \(1-\mathcal A\) as half the squared distance of the probability square roots. For the full interval with k=m, numerical residuals measure arithmetic error. Equality follows algebraically. For short intervals with k<m, the two observation laws can genuinely differ. Those [numerical distances](../../results/visit_equal/pairs.csv) are distinct from the rational upper bounds t.

### Upper bounds and the extra peak

Use counts to estimate the zero mass with a score g of conditional expectation
\[
 E[g(Y)\mid U=u]=\frac{(1-u)^{m-k}}{1+M}
         T_k\left(\frac{b+e-2u}{b-e}\right),\qquad
 M=T_k\left(\frac{b+e}{b-e}\right).                                  \tag{2}
\]
On \(\{0\}\cup[e,b]\) its absolute bias is at most \(1/(1+M)\). This is sufficient at \(b=1\). When \(b<1\), even under the search constraints \(k\le m/2,\ b\ge k/m\), there may be a much larger bias on \((b,1)\). The initial grid missed that peak. The corrected bound below supersedes the seven affected rows.

Set \(x=(2u-b-e)/(b-e)\). On \([b,1]\) the bias magnitude times \(1+M\) is \(F(u)=(1-u)^{m-k}T_k(x)\). Up to a positive constant this is \((1-u)^{m-k}\prod_i(u-r_i)\) with all roots \(e<r_i<b\). Its log derivative strictly decreases. If nonpositive at b, equivalently \(2k^2(1-b)\le(m-k)(b-e)\), \(F\le1\). Otherwise first try the envelope \((1-u)^{m-k}(2x)^k\), whose maximum on the interval occurs at
\[
          \max\{b,[k+(m-k)(b+e)/2]/m\}.
\]
If this does not give a bound of one, bisect on the sign of \(F'\) for 24 steps using
\((x^2-1)T_k'(x)=k[T_{k+1}(x)-x T_k(x)]\).
For the resulting bracket \([l,r]\), the peak is at most \((1-l)^{m-k} T_k((2r-b-e)/(b-e))\), by monotonicity of each factor separately. Use at least one and round up to a multiple of \(2^{-160}\) before dividing by \(1+M\). No accuracy of the optimizer is necessary for the bound. A narrow bracket helps avoid charging excessive bias.

### Obtaining scores without numerical cancellation

Take a common denominator D with \(E=eD,\ B=bD\). Substitute \(t=u/(1-u)\) and write
\[
 H_k(t)=(B-E)^k(1+t)^k
  T_k\left(\frac{B+E+(B+E-2D)t}{(B-E)(1+t)}\right).
\]
All coefficients are integers. With \(H_0=1\) and \(H_1=B+E+(B+E-2D)t\), use
\(H_{i+1}=2H_1H_i-(B-E)^2(1+t)^2H_{i-1}\).
The count score is
\[
 g_j=\frac{[t^j]H_k(t)}{\binom mj\,[H_k(0)+(B-E)^k]},\quad j\le k,
 \qquad g_j=0,\quad j>k.
\]
Multiplying by the binomial probabilities gives (2). The coefficients alternate in sign since the transformed roots are positive.

For \(b=1\) and large k, expand \(H_k(t)=D^k F(e-(1-e)t)\), using
\[
 F(y)=(1-y)^k T_k((1+y)/(1-y))
       =\sum_{j=0}^k\binom{2k}{2j}y^j.
\]
The identity follows by averaging \((1\pm\sqrt y)^{2k}\). Comparing the ratio of successive coefficients gives
\[
 y(1-y)F''+[1/2-(3/2-2k)y]F'-k(k-1/2)F=0.
\]
Expand about \(y=e\). For \(B_j=D^{k-j}[z^j]F(e+z)\), \(B_k=1,\ B_{k+1}=0\). Equating the powers \(z^{j-1}\) gives
\[
 \begin{split}
 (k-j+1)(2(k-j)+1)B_{j-1}
  &=2E(D-E)(j+1)j B_{j+1}\\
  &\quad+j[2(j-1)(D-2E)+D+(4k-3)E]B_j.
 \end{split}
\]
The coefficient of \(t^j\) is \((E-D)^j B_j\). The code verifies integral division and keeps only successive values to locate the extrema. This avoids expanding a degree 4,096 polynomial one order at a time.

### Risk calculation

For absolute bias bound h and single-field variance bound V (squared score range divided by four), shrink the average score toward one half with weight \(0\le t\le1\) on the original score. Its risk is at most
\[
        (1/2-t(1/2-h))^2+t^2 V/n .
\]
Minimize this quadratic over t, project onto the unit interval, and subtract from one. Also allow a zero-report proportion shifted down by \((1-e)^m/2\), whose absolute bias is at most that shift. A constant is available by setting \(t=0\). When implementing the selected rule recompute t from the exact inputs rather than treating the printed weight as exact.

A high variance bound alone need not disqualify a score. For a lower bound on **actual** unprojected variance at \(U=1/2\) use the independent-copy identity for variance and keep the two adjacent counts \(a=\lfloor m/2\rfloor\) and \(a+1\). This gives \(p_a p_{a+1}(g_a-g_{a+1})^2\) for \(p_j=2^{-m}\binom mj\). Divide by n for the average over n fields. It does not apply after shrinkage or projection. The [independent quadratic method](affine-visits.md) improves the finite comparisons substantially without assuming (2).
