# Reading chronology from unordered records

[Design](../../research/design/D-nonlinear.md) · [Computations](../../results/epochs/README.md) · [Linear comparison](channels.md) · [Binary estimation literature](../../literature/notes/relations.md)

The replicated records in the linear example all concern the **same two instants**. Repeated samples can then reveal two different states of the environment. If a later system understands this structure, it may need only a hint about *which state came later*. This note asks whether the information-budget result survives removal of the linear restriction.

## Assumptions and risk

A record represents one scalar difference. Let the old contrast be an unrestricted real parameter \(\theta\). The current one is \(\theta-D\), with \(D\sim N(0,2)\). Let \(M=\theta-D/2,\ U=D^2/4,\ L=\operatorname{sign}(D)\). At \(m\) iid equiprobable times \(T_i=+1\) (old) or \(-1\) (current), the observed contrasts are
\[
 Y_i=M+LT_i\sqrt U+\sqrt{s}\,Z_i,\qquad s>0 .
\]
The \(Z_i\) are iid standard normal, independent of times and field. The two reporting protocols have a common **total** of \(b\ge0\) bits of mutual information with the true dates. For \(m\ge b\),

- **N** reports \(R_i=T_i\) with probability \((1+d_m)/2\), otherwise the opposite, with \(J(d_m)=b/m\) as [defined earlier](channels.md).
- **E** reports \(R_i=T_i\) with probability \(b/m\), otherwise leaves a blank \(R_i=0\).

The changes in the reports are independent given the ages and do not depend on the field or its observation errors. The task is to minimize
\[
 \mathcal R_m=\inf_{\widehat x}\sup_{\theta\in\mathbb R}
 \mathbb E_\theta(\widehat x(Y,R)-(\theta-D))^2 .
\]
There is no prior on \(\theta\). The risk averages over changes, ages and noise. This construction still assumes known drift and measurement variances, age frequencies, temporal categories, anchor convention and observation protocol. It does not assume a decoder can observe which hidden state generated an individual measurement.

## A sign problem

Let \(Z\) be standard normal and define \(\Psi(t)=\mathbb E\,\operatorname{sech}^2(t+\sqrt t Z)\). This is the MSE of estimating a fair sign \(S\) from \(\sqrt t S+Z\). Bayes' rule gives posterior mean \(\tanh(\sqrt t\,Y)\) and variance \(1-\tanh^2(\sqrt t\,Y)\). By symmetry either sign gives the same expected posterior variance. We will use
\[
 \Psi(t)=e^{-t/2}\mathbb E\operatorname{sech}(\sqrt t Z)
        =\mathbb E e^{-\Lambda t},\quad
 \Lambda=(1+V^2)/2,\quad
 P(V\in dv)=\operatorname{sech}(\pi v/2)\,dv,\ v\ge0 .
 \tag{1}
\]
The first equality uses the two-component normal density written with a factor \(\cosh(\sqrt t\,Y)\). The second uses the standard Fourier transform of the hyperbolic secant. For example, integrate \(e^{ivz}/\cosh z\) on a rectangle with horizontal sides at heights 0 and \(\pi\). The sole pole inside is at \(i\pi/2\) with residue \(-i e^{-\pi v/2}\). The two horizontal sides give \(1+e^{-\pi v}\) times the real-axis integral as the vertical sides vanish. Fourier inversion and the characteristic function of \(Z\) give (1).

Thus \(\Psi(0)=1,\ -\Psi'(0)=\mathbb E\Lambda=1\), the latter also from the small-argument expansion of \(\operatorname{sech}\) in the first expression. At high signal,
\[
 \Psi(t)\sim\sqrt{\pi/(2t)}e^{-t/2}.
\]
Substitute \(z=u/\sqrt t\) in the Gaussian integral and use dominated convergence and \(\int\operatorname{sech}u\,du=\pi\) over the real line. This agrees with the binary specialization of Alvarado et al., Theorem 2. An early conflicting rate and its correction are documented in the [source record](../../literature/notes/relations.md).

## The asymptotic minimax risks

**Theorem.** At fixed \(b,s\), let \(x=U/s,\ c=2\ln2\), and let \(K\sim\operatorname{Poisson}(b)\) be independent of \(U\sim\operatorname{Gamma}(1/2,\text{rate }1)\). Then
\[
 \begin{split}
 R_N=\lim_{m\to\infty}\mathcal R_{m,N}
   &=\mathbb E[U\Psi(cb(1-\Psi(x)))],\\
 R_E=\lim_{m\to\infty}\mathcal R_{m,E}
   &=\mathbb E[U\Psi(Kx)].
 \end{split} \tag{2}
\]
An estimator that uses only \(Y,R\) and the known instrument variance and reporting law attains these limits.

**Lower bound.** Give an oracle the unordered true levels, hence \(M,U\). Consider the prior uniform on \([-H,H]\) for \(\theta\). At a given \(M,U\) for which **both** \(M\pm\sqrt U\) are in this interval, the sign is equally likely either way by symmetry and the flat level density. Conditional on \(U\), the probability of this interior event is \((1-\sqrt U/H)_+\). Outside it the oracle can resolve the order. The interior error law is independent of \(M\) by centering, and the fair-sign risk weighted by \(U\) is bounded above in expectation by \(\mathbb E U\). As \(H\to\infty\), the minimax risk is therefore bounded below by the oracle risk computed with a fair orientation. This step matters because \(M\) and the sign are generally dependent at fixed \(\theta\).

Conditional on \(M,U\) in the fair-sign problem, the measurements alone have the same distribution under either sign. Put \(q_i=\sqrt U (Y_i-M)/s\), \(g_i=\tanh q_i\). For N let \(h_i=d_m R_i\), for E let \(h_i=R_i\). The half log likelihood ratio and the current-level estimate are
\[
 H_m=\sum_i\operatorname{arctanh}(h_i g_i),\qquad
 \widehat x=M-\sqrt U\tanh H_m .
 \tag{3}
\]
Indeed the probabilities of a reported sign under the two orientations are proportional to \(1\pm h_i g_i\), with blank reports giving no likelihood ratio. For perfect labels the summand simplifies to \(R_i q_i\). This avoids numerical saturation.

For E, conditional on \(k\) labeled records and \(L=+1\), \(H_m\) is normal with mean and variance both \(kx\), or zero when \(k=0\). The conditional expected squared error is \(U\Psi(kx)\). Take the binomial count to its Poisson limit.

For N, given \(U,L=+1\), \(\mathbb E[R_i\mid Y_i]=d_m g_i\) in centered coordinates and \(\mathbb E g_i^2=1-\Psi(x)\). For fixed \(b\), \(m d_m^2\to cb\) and the difference between \(H_m\) and \(\sum_i d_m R_i g_i\) is uniformly \(O(m d_m^3)\to0\). The latter sum has mean tending to \(cb(1-\Psi(x))\) and variance with the same limit. Its centered summands tend uniformly to zero. The triangular array central limit theorem applies when the limit is positive, and otherwise the sum tends to zero in mean square. The posterior variance is \(U\operatorname{sech}^2 H_m\). Bounded convergence of the conditional expectation followed by domination by \(U\) proves the lower bound in (2).


**Attainment.** Use the sample mean \(\widehat M\) and \(\widehat U=\max(0,m^{-1}\sum (Y_i-\widehat M)^2-s)\) throughout (3). At fixed latent levels these are consistent. For E the number of labels is tight and independent of the centered measurements. The selected \(Y_i-M\) are bounded in probability as a finite random collection. Thus replacing \(q_i\) in the labeled sum perturbs it by \(o_P(1)\).

For N let \(\Delta_i=\widehat g_i-g_i\). Lipschitz continuity of the hyperbolic tangent, consistency of the moments and bounded empirical second moment in probability give \(m^{-1}\sum_i\Delta_i^2=o_P(1)\). Conditional on the levels and **all** \(Y_i\), the reported signs are independent with expectations \(L d_m g_i\). Consequently \(d_m\sum_i R_i\Delta_i\) has conditional mean bounded in absolute value by \(d_m^2\sum_i|\Delta_i|\) and conditional variance bounded by \(d_m^2\sum_i\Delta_i^2\). Both vanish in probability, so the score change is \(o_P(1)\) including the uniform Taylor remainder. Directly bounding the sum of absolute first-order perturbations would not suffice.

The estimate converges to the oracle estimate in probability in the sense of their difference, and the squared errors are uniformly integrable. For example, the estimated half-gap squared is bounded by the empirical second moment around \(M\). Jensen's inequality and finite fourth moments bound its fourth moment uniformly, and similarly for the estimated center error. Both estimators are translation equivariant, so their risks are constant in \(\theta\). For the oracle its rule's risk at fixed \(\theta\) equals the fair-orientation risk by this same centering. This proves (2). ∎

At \(b=0\), the limit \(1/2\) is the residual ambiguity of two unordered levels. The assumption of exactly equal sampling frequencies is critical. With a fixed known imbalance, the distribution of values alone may distinguish the more frequent state.


## A boundary in measurement noise

For given \(x>0\) define \(A(x)=1-\Psi(x)\) and the two conditional risk factors in (2),
\[
 F_N(b,x)=\Psi(cb A(x)),\qquad
 F_E(b,x)=\mathbb E_\Lambda e^{-b(1-e^{-\Lambda x})}.
\]
The second form uses the Poisson generating function. Write \(\delta_b(x)=F_E-F_N\), so a negative sign favors exact dates. At \(b=0\) both are one. The initial improvement per bit is \(A(x)\) for E and \(cA(x)\) for N.

**Proposition.** There is one positive \(b_0\) with \(e^{-b_0}=\Psi(cb_0)\), numerically about 1.62525. For \(0<b\le b_0\), N has lower limiting risk for every \(s>0\). For each \(b>b_0\) there is exactly one critical noise variance \(s_b>0\). E wins below it and N above it.

**Proof.** The function \(e^b\Psi(cb)=\mathbb E e^{(1-c\Lambda)b}\) is strictly convex, starts at one with negative slope and tends to infinity since \(c/2<1\). This gives the unique positive crossing.

Set \(v=bA(x)\), \(T_x(\lambda)=(1-e^{-\lambda x})/A(x)\). The increasing function \(T_x\) has mean one under the law of \(\Lambda\). Then
\[
 \delta_b(x)=G_x(v)-\Psi(cv),\qquad
 G_x(v)=\mathbb E e^{-vT_x(\Lambda)} .
\]
For finite \(x>0\), \(G_x(v)>e^{-v}\) for \(v>0\) by strict convexity. This proves the first assertion when \(b\le b_0\).

Two order properties give the second assertion.

1. At fixed \(x\), \(T_x(\lambda)/\lambda\) decreases strictly with \(\lambda\). If \(T_x(1/2)\le c/2\), then \(T_x(\Lambda)<c\Lambda\) almost surely and the difference of transforms is positive for every \(v>0\). Otherwise \(T_x(\lambda)\) overtakes \(c\lambda\) at the lower end only. Their quantile functions cross once. The CDF of \(T_x(\Lambda)\) minus that of \(c\Lambda\) is first negative and then positive on its nonzero support. Its integral is \(c-1>0\). The sign-change argument by integration by parts [used for linear reading](channels.md) gives exactly one switch from positive to negative as \(v\) increases. In particular, once the difference is nonpositive, it stays strictly negative at larger \(v\).
2. For \(x_2>x_1>0\), the ratio \(T_{x_2}(\lambda)/T_{x_1}(\lambda)\) decreases with \(\lambda\). Differentiate the log ratio and use that \(x/(e^{\lambda x}-1)\) decreases in \(x\). Their equal means force a single crossing, with the larger-\(x\) value higher among small \(\lambda\) and lower among large ones. Thus \(G_{x_2}(v)<G_{x_1}(v)\) for fixed \(v>0\). To see the strict inequality directly, subtract from the convex function \(e^{-vt}\) its tangent at the common crossing value. The remainder is strictly smaller for the point closer to the crossing on each side. The subtracted linear functions have equal expectations.

As \(x\) increases, \(v=bA(x)\) increases. Combining 1 and 2, \(\delta_b\) cannot become nonnegative again after becoming nonpositive. At small \(x\), \(T_x(1/2)\to1/2<c/2\), giving positive sign. At \(x\to\infty\) the difference tends to \(e^{-b}-\Psi(cb)<0\) for \(b>b_0\). There is exactly one crossing.

Finally the full risk difference is
\[
 R_E-R_N=\frac{s^{3/2}}{\sqrt\pi}\int_0^\infty x^{1/2}e^{-sx}\delta_b(x)\,dx .
\]
The integral is a Laplace transform of a function first positive and then negative. Multiplying by \(e^{s x_0}\) at its sign-change location \(x_0\) gives a strictly increasing function of \(s>0\). For large \(s\) the initial positive portion dominates. As \(s\downarrow0\) the risk difference tends to \(\tfrac12(e^{-b}-\Psi(cb))\) by dominated convergence in (2). This proves existence and uniqueness of \(s_b\). ∎

The proof holds at fixed budget as measurement variance changes. It does not prove a single crossover as budget changes. The [integer bounds](../../results/epochs/certified.csv) at \(s=1/8\) give strictly positive, negative and positive differences in turn at \(b=1,4,16\), implying **at least two** positive budget crossings by continuity.


## Large budgets after the many-record limit

Put \(\kappa=\frac12\mathbb E\Lambda^{-3/2}\simeq0.86503935\). As \(b\to\infty\) along any sequence \(s>0\) with \(s/b\to0\),
\[
 \begin{split}
 R_N&=\tfrac12\Psi(cb)+(s/b)^{3/2}(\kappa c^{-3/2}+o(1)),\\
 R_E&=\tfrac12e^{-b}+(s/b)^{3/2}(\kappa+o(1)).
 \end{split} \tag{4}
\]
For fixed \(s>0\) the ratio thus tends to \(c^{-3/2}\simeq .612656\). N ultimately wins even for the noise values at which the **linear** result eventually favors E. Most of the remaining loss is associated with unusually small separations of the two levels, for which temporal order is particularly hard to infer.

**Proof.** Subtract the infinite-separation terms from \(F\) before integrating. Substitute \(z=bx\). Apart from the factor \((s/b)^{3/2}\), the remaining integral has integrand
\[
 \frac{\sqrt z}{\sqrt\pi} e^{-zs/b}\left[F(b,z/b)-F(b,\infty)\right].
\]
The bracket tends to \(\Psi(cz)\) for N and \(\Psi(z)\) for E since \(A'(0)=1\) and \(b(1-e^{-\Lambda z/b})\to\Lambda z\). For \(x\le1\), \(1-e^{-\Lambda x}\ge\eta x\) where \(\eta=1-e^{-1/2}\). This bounds the bracket by \(e^{-\eta z}\) for E and \(e^{-c\eta z/2}\) for N. For \(x>1\) use \(1-e^{-w}\le w\) to bound the excesses by \(be^{-\eta b} e^{-x/2}\) and \(cb e^{-c\eta b/2} e^{-x/2}\), using \(\mathbb E\Lambda=1\). These tails integrate to zero in the limit even after multiplying by \(O(b^{3/2})\). Integration of (1) against \(\sqrt{z/\pi}\) gives \(\kappa\). ∎

By continuity and uniqueness, \(s_b\to0\) as \(b\downarrow b_0\). It also tends to zero as \(b\to\infty\), since for any fixed positive noise N eventually wins. Substitute the boundary in (4) and apply the high-signal binary asymptotic. This yields
\[
 s_b\sim\left[\frac{\sqrt{\pi/(2c)}}{2\kappa(1-c^{-3/2})}\right]^{2/3}
 b^{2/3}\,2^{-2b/3}.
\]
No assertion of unimodality is needed here. The order of the limits is essential. With a finite archive and \(b\) growing with \(m\), estimating the unordered levels can become the main source of error.
