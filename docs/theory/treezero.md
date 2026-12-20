# C4h–i · The inverse empty-cluster probability on growing networks

[Observation law](routes.md) · [predictions](../../research/design/C-treezero.md) · [phase follow-up](../../research/design/C-phase.md) · [checks](../../results/treezero/README.md)

We distinguish two questions. Can the region that can send evidence to one observer keep growing? If it can, does a record of no evidence increasingly constrain how frequent sources are? In a simple model the thresholds differ even at infinite depth.

These are mathematical results of a conditional model. The unbounded regular tree grows exponentially in radius. It is not a model of the number of stars in balls of the Milky Way. The approach is informed by existing results on marked clusters and lower deviations [H19, FW05](../../literature/notes/sky.md). Priority for the inversion and scaling statements below has not been established.

## 1. Finite and escaping counts

Let \(K_n\) count accessible sites other than the receiver, each independently marked with probability f. All sources use the same random map, of which only a null was observed. Set
\[
 S_n(f)=E(1-f)^{K_n},\qquad U_n=\sup\{f\in[0,1]: S_n(f)\ge\alpha\}.
\]
Assume counts converge in law on the nonnegative integers with one point at infinity. Write \(q=P(K_\infty<\infty)\) and \(a=P(K_\infty=0)\). For \(f>0\),
\[
 S_n(f)\to S_\infty(f)=\sum_{k\ge0}P(K_\infty=k)(1-f)^k,\qquad
 \lim_{f\downarrow0}S_\infty(f)=q .
\]
This follows by bounding the omitted terms above L by \((1-f)^{L+1}\), then using monotone convergence. It gives three regimes.

- For \(a>\alpha\), eventually \(U_n=1\). If \(a=\alpha\) and \(q>a\), \(U_n\to1\).
- For \(a<\alpha<q\), \(U_n\) converges to the unique root in (0,1) of \(S_\infty(f)=\alpha\).
- For \(a<\alpha\) and \(q\le\alpha\), \(U_n\to0\).

Use monotonicity and fixed positive f on either side of a proposed limit. In the tie \(a=q=\alpha\) the limit need not be determined by the limiting law alone. A fixed atom α at zero gives 1, while an atom \(\alpha-1/n\) at zero and the rest at n gives a vanishing endpoint. In a nested expanding network with \(K_n\) increasing almost surely, the atom cannot increase, so \(a\ge\alpha\) ensures \(U_n=1\) throughout.

This argument requires no branching approximation. If \(K_n/V_n\Rightarrow X\), \(V_n\to\infty\) and \(P(X=0)<\alpha\), then \(V_n U_n\to\lambda\) where \(E e^{-\lambda X}=\alpha\). Evaluate \(S_n(t/V_n)\) for fixed t and bracket the root. As a counterpoint, let \(K_n=k\ge1\) with probability α and \(K_n=V_n\) otherwise. Here \(q=\alpha\), \(a=0\), and
\[
 (1-\alpha)(1-U_n)^{V_n}=\alpha[1-(1-U_n)^k].
\]
Substitution of \(U=(1\pm\epsilon)\log V_n/V_n\) gives \(U_n\sim\log V_n/V_n\). A critical rate needs more than the limiting q.

## 2. A solvable growing cluster

Consider an iid Galton–Watson tree rooted at one open receiver. Let \(Z_j\) be the number at depth j and \(K_n=\sum_{j=1}^n Z_j\). The offspring generating function G has finite second moment. The binomial example \(G(s)=(1-p+ps)^b\) describes a fixed b-ary tree with independent bonds. Given the first generation,
\[
 S_0(f)=1,\qquad S_{n+1}(f)=H_f(S_n(f)),\qquad H_f(s)=G((1-f)s).
\]
Every child must lack a mark and its own subtree must pass the null test. We use \(q\) for extinction probability, the smallest fixed point of G by iteration from zero. Excluding deterministic one-child reproduction, extinction is certain for \(m=G'(1)\le1\), by convexity. For \(m>1\), \(q<1\). We have \(a=G(0)\), constant from depth 1 onward.

When \(a<\alpha<q\) the limiting endpoint solves \(G((1-U)\alpha)=\alpha\), hence \(U=1-G^{-1}(\alpha)/\alpha\). For the binomial tree, \(b\ge2\), write
\[
 p_0=1-\alpha^{1/b},\qquad
 p_*=\frac{1-\alpha^{1/b}}{1-\alpha}.
\]
Then \(p_*>1/b\) by strict concavity of \(x^{1/b}\). Comparing \(G(\alpha)\) with α gives
\[
 U_\infty=
 \begin{cases}
 1 & p\le p_0,\\
 [p_0-p(1-\alpha)]/(p\alpha) & p_0<p<p_*,\\
 0 & p\ge p_* .
 \end{cases}
\]
For every \(p\in(1/b,p_*)\) there is positive probability of indefinite growth and \(E K_n=\mu_n=\sum_{j=1}^n(bp)^j\to\infty\), yet \(U_\infty>0\).

For comparison, if every prospective donor independently redraws its path, its exposure probability at depth j remains \(p^j\) and \(S_n^{\rm priv}=\prod_{j=1}^n(1-fp^j)^{b^j}\). Whenever \(\mu_n\to\infty\),
\[
 1-\alpha^{1/\mu_n}\le U_n^{\rm priv}
 \le \min(1,-\log\alpha/\mu_n),
 \qquad \mu_n U_n^{\rm priv}\to-\log\alpha.
\]
Use \(1-fx\ge(1-f)^x\) for \(0\le x\le1\) and \(1-fx\le e^{-fx}\). In a tree the common bottleneck includes all paths near the root. Numerous donor marks need not provide many independent tests of it.

## 3. The vanishing endpoint and its critical rate

Suppose \(m>1\). Write \(W_j=Z_j/m^j\). Conditional means show this is a martingale with expected squared increments \(\sigma^2/m^{j+2}\) for step \(j\to j+1\), \(\sigma^2=\operatorname{Var} Z_1\). Orthogonality implies convergence in mean square to W with \(E W=1,\ E W^2=1+\sigma^2/[m(m-1)]\). The branching identity \(W\overset{d}=m^{-1}\sum_{i=1}^{Z_1}W^{(i)}\), iid copies independent of \(Z_1\), implies \(P(W=0)=G(P(W=0))\). It is below one, hence equal to q. With \(C=m/(m-1)\),
\[
 K_j/m^j \ \longrightarrow\ C W
\]
in mean square, by summing \(m^{-i} W_{j-i}\) for \(0\le i<j\) and bounding the geometric remainder. Thus if \(q<\alpha\), \(m^n U_n\to t\) with \(\phi(Ct)=\alpha,\ \phi(h)=E e^{-hW}\).

**Critical case.** Suppose \(q=\alpha\in(0,1)\). Then \(0<\rho=G'(q)<1\). Define
\[
 A=\log m,\qquad B=-\log\rho,\qquad
 c=\frac{AB}{A+B},\qquad \theta=\frac{B}{A+B}.
\]
The inverse marked-cluster endpoint satisfies \(U_n=\Theta(e^{-cn})\). The reciprocal of c is the **sum** of two times per unit logarithmic change. Replacing the cluster by its mean would give exponent A. In branching terminology \(B/A\) is the Schröder exponent [FW05]. Here is a direct time-to-threshold argument.

1. Until the iterate s leaves a small neighborhood of one, set \(x=1-s\). The next \(x'=m(f+x)+O((f+x)^2)\). For \(z=x+mf/(m-1)\), \(z'=mz+O(z^2)\). For small fixed neighborhood this gives a uniform growth factor greater than one, so the sum of z through exit is bounded. Summing log increments, exit takes \(\log(1/f)/A+O(1)\) steps.
2. Passage through a fixed closed interval inside \((q,1)\) takes bounded time because \(G(s)<s\) there. On first entering a small fixed neighborhood of q from above the distance to q is bounded below, uniformly for small f, by monotonicity and \(G(q+\epsilon)>q\). The fixed point \(r_f\) of \(H_f\) near q satisfies
\[
 r_f=q-D f+O(f^2),\qquad D=\rho q/(1-\rho)>0 .
\]
This follows by implicit differentiation. For \(y=s-r_f\), \(y'=\rho_f y+O(y^2)\) with \(\rho_f=H_f'(r_f)=\rho+O(f)\). In the neighborhood contraction is uniform and the sum of y is bounded. To end exactly at q therefore takes \(\log(1/f)/B+O(1)\) further steps. Using \(\rho_f\) in place of ρ changes the expression by \(O(f\log(1/f))\).
3. At \(f=U_n\), \(S_n(f)=q\) and no earlier iterate has reached q. Add the times and invert. All Taylor bounds near one use the finite second moment. Near q the generating function is analytic.

## 4. Drifting parameters in a binomial tree

Keep b fixed and \(p_n\to p_*\). For a given n all edges use this same \(p_n\). Let \(d_n=p_n-p_*\ne0\) with one fixed sign, and \(-\log |d_n|/n\to\eta\in[0,\infty]\). Evaluate A, B, c at \(p_*\). Then
\[
 \lim_{n\to\infty}\frac{-\log U_n}{n}=
 \begin{cases}
 \min(\eta,c), & d_n<0,\\
 A(1-\eta/B), & d_n>0,\ \eta<c,\\
 c, & d_n>0,\ \eta\ge c .
 \end{cases}
\]

**Proof.** For any fixed \(f>0\), the shared null goes below α for sufficiently many iterations at \(p_*\) and hence also near it by continuity and monotonicity in depth. Thus \(U_n\to0\). With \(r(p,f)\) the lower fixed point, set \(h_n=\alpha-r(p_n,U_n)>0\). Steps 1–2 above apply uniformly near the critical parameters. In the second step the final distance is now \(h_n\). With \(A_n=\log(bp_n)\) and \(B_n=-\log H'_{p_n,U_n}(r(p_n,U_n))\),
\[
 n=\log(1/U_n)/A_n+\log(1/h_n)/B_n+O(1).
\]
In particular both log terms are \(O(n)\), \(A_n\to A,\ B_n\to B\). For positive \(d_n\), \(h_n\asymp U_n+d_n\) since \(q'(p_*)=\rho(\alpha-1)/[p_*(1-\rho)]<0\). Any subsequential decay exponent z thus obeys \(1=z/A+\min(z,\eta)/B\), with the stated unique solution. For negative \(d_n\) the fixed-p lower limit \(u(p_n)=[p_0-p_n(1-\alpha)]/(p_n\alpha)\asymp |d_n|\) satisfies \(U_n>u(p_n)\), and \(h_n\asymp U_n-u(p_n)\) by the mean value theorem. Hence \(z\le\eta\), \(z\le c\). If \(z<\eta\), then \(h_n\asymp U_n\) along that subsequence and \(z=c\). When \(\eta<c\) the difference \(U_n-u(p_n)\) decays strictly faster than \(u(p_n)\), so their ratio \(U_n/u(p_n)\to1\).

## 5. The multiplier can depend on phase

Here the tree is critical for the observation problem (\(q=\alpha\)), still supercritical for propagation. For a fixed offspring distribution as in §3 take \(\lambda=0\). For the binomial tree also allow
\[
 p_n=p_*+\lambda e^{-cn}+o(e^{-cn}).
\]
Write \(\delta_n=\theta n-\lfloor\theta n\rfloor\) and define the Schröder function with the usual normalization
\[
 L(s)=\lim_{j\to\infty}\rho^{-j}(G^{\circ j}(s)-q),\qquad q<s<1.
\]
On every subsequence with \(\delta_n\to\delta\in[0,1]\), the scaled endpoints \(e^{cn}U_n\) converge to the unique positive root t of
\[
 \boxed{\rho^\delta L\!\left(\phi(Ct m^{-\delta})\right)+
       \lambda q'(p_*)-Dt=0.}
\]
Omit the middle term for a fixed distribution. In particular the leading exponent holds even if this root is nonconstant in δ.

**Proof.** Let \(k=\lfloor\theta n\rfloor,\ l=n-k,\ f_n=t e^{-cn}\). After k iterations,
\[
 S_k(f_n)\to \phi(Ct m^{-\delta})
\]
by the normalized count limit and \(e^{-cn}m^k=m^{-\delta_n}\). In the varying binomial family, the martingale tail in §3 has a uniform mean-square bound tending to zero for p in a small neighborhood. Couple the finitely many Bernoulli edges in each fixed prefix by common uniform random variables to get continuity there in mean square. Approximation by the prefixes proves convergence also for \(p_n\), using \((m_n/m)^k\to1\).

For the remaining l iterations put \(H=H_{p_n,f_n}\), \(r=r(p_n,f_n),\,v=H'(r)\), or use the corresponding fixed-law quantities. On compact subintervals of \((q,1)\), the normalized iterates \(v^{-j}(H^{\circ j}(s)-r)\) converge uniformly for nearby parameters to the corresponding Schröder functions, continuously in those parameters. To see this, first iterate a uniformly bounded number of steps into a contracting neighborhood. For \(y=H^{\circ j}(s)-r>0\) there the ratio of successive normalized iterates is \(1+O(y)\), bounded below by one by convexity. The errors have a summable uniform geometric bound. The resulting limit is strictly positive and nondecreasing, which suffices here. Since \(v=\rho+O(e^{-cn})\) and \(\rho^l=e^{-cn}\rho^{\delta_n}\),
\[
 e^{cn}(S_n(f_n)-\alpha)
 \longrightarrow
 \rho^\delta L(\phi(Ct m^{-\delta}))+\lambda q'(p_*)-Dt .
\]
The right side decreases strictly. Its first term tends to zero at large t and diverges as t decreases to zero. This follows from \(\phi(mh)=G(\phi(h))\) and \(L(G(s))=\rho L(s)\), by geometric scaling on a compact base interval. These identities also identify δ=0 and δ=1. Bracket the unique zero by fixed positive t on either side to finish.

[FW05, Eqs. 8–15](../../literature/notes/sky.md) treats lower deviations of **one generation** and records the earlier multiplicative periodicity and the special constant case for the Laplace–Schröder composition. The composition here arises in the **inverse of a cumulative marked count**. If the composition is a pure power, the phase cancels. As a check, take a geometric variable on \(0,1,\ldots\) with mean \(m>1\), \(G(s)=1/[1+m(1-s)]\). Then \(q=\rho=1/m\), \(L(s)=(1-q)(s-q)/(1-s)\) and \(\phi(h)=q+(1-q)^2/(1-q+h)\), by direct substitution and the normalizations at q and 0. For uniqueness of the transform, iterate \(G\) from \(\phi(h/m^j)\) and use its expansion \(1-h/m^j+O(m^{-2j})\) and Lipschitz constant m. At \(\lambda=0\) this gives \(t=(1-q)^2/q\) for every phase. Conversely, a nonconstant periodic composition need not imply that the sampled phases have different roots. We exhibit a specific separation next.

## 6. A certified counterexample to a constant multiplier

Take \(G(s)=(1-p+ps)^4,\ m=1+\sqrt{2},\ p=m/4,\ \alpha=q=m^{-4}\). Then \(1-p+pq=1/m,\ \rho=m^{-2},\ \theta=2/3\). The phases are exactly 0, 2/3 and 1/3. [Executable calculation](../../experiments/phaseproof.py) proves the following disjoint bounds for the scaled limits at \(\lambda=0\).

| n mod 3 | Lower | Upper |
|---:|---:|---:|
| 0 | 4.19019639051382 | 4.19019639051383 |
| 1 | 4.19019958747151 | 4.19019958747152 |
| 2 | 4.19019077940310 | 4.19019077940311 |

Here is the error control. All interval operations use integer multiples of \(10^{-140}\) with outward rounding. Positive roots use integer powers to certify the floors. For the Laplace transform put \(z=h/m^{80}\), use \(1-z\le\phi(z)\le1-z+z^2 E W^2/2\), and propagate 80 steps of G. For \(L(x)\), put \(u=G^{\circ 40}(x)-q>0\). On \([q,1]\), \(G''/2\le J=6p^2\), so \(y\mapsto G(q+y)-q\) lies between \(\rho y\) and \((\rho+Jy)y\). Set \(r=\rho+Ju\), \(E=Ju/[\rho(1-r)]\). The checked numbers have \(r<1,\ E<1\). All further multiplicative corrections to \(u/\rho^{40}\) have product between 1 and \(\exp(E)\le1/(1-E)\). Indeed the positive displacements sum to at most \(u/(1-r)\). Thus
\[
 u/\rho^{40}\le L(x)\le u/[\rho^{40}(1-E)].
\]
The interval implementation checks signs on both sides of each root. [Integer results](../../results/treezero/phaseproof.csv) give residual bounds. This proof uses no empirical extrapolation from finite depths. The relative oscillation is about two parts per million. There is no evidence here for periodicity of any actual extraterrestrial histories.
