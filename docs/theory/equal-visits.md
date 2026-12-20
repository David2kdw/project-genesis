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
