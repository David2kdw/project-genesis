# How much can many dated records tell a successor?

[Value of estimated ages](tags.md) · [Design](../../research/design/D-channels.md) · [Tests](../../results/ages/README.md)

Suppose there are \(m\) records of the difference between exactly the same two sites, each with an independent acquisition age of zero or one and independent instrument noise of variance \(s>0\). Use unit-rate Brownian environmental drift independent at the sites. All records of the old state share the *same* change in the contrast. Even infinitely many records do not provide infinitely many independent samples of change.

Compare N, reporting a possibly mistaken binary date on each record, to E, sometimes giving the exact date and leaving the rest undated. Errors are symmetric and independent, as are blanks in E. We now match mutual information with the **true record age**. Write \(d=1-2p\), for a probability \(p\in[0,1/2]\) of a wrong date. N carries
\[
 J(d)=1-H_2(p)=\frac{(1+d)\ln(1+d)+(1-d)\ln(1-d)}{2\ln 2}
\]
bits per date. E must reveal each date with probability \(q=J(d)\) to match. This ignores the physical cost of writing, protecting, coordinating and reading the reports. In particular the entropy of the reports, the number of physical symbols and the mutual information with the field need not match.

## Exact risk conditional on reports

Use the signed posterior confidences \(h_i\) of the [tag calculation](tags.md), \(p_i=(1+h_i)/2\) and \(\tau_i=s+2p_i(1-p_i)=s+(1-h_i^2)/2\). Under a fair age prior and independent reports the covariance of the record errors is
\[
 H=\operatorname{diag}(\tau_i)+2p p^\top
\]
where the vector in this expression collects the posterior probabilities \(p_i\). We seek the conditional squared-error minimum among flows satisfying \(\sum f_i=1\), allowing arbitrary signs. Let
\[
 A=\sum_i 1/\tau_i,\qquad B=\sum_i h_i/\tau_i,\qquad W=\sum_i h_i^2/\tau_i=(1+2s)A-2m .
\]
The optimal linear estimate has conditional MSE
\[
 V_m=(\mathbf1^\top H^{-1}\mathbf1)^{-1}
 =\frac{2+A+2B+W}{2A+AW-B^2}. \tag{1}
\]
This follows by inversion of the rank-one addition. To avoid cancellation, the program evaluates \(AW-B^2=\sum_{i<j}(h_i-h_j)^2/(\tau_i\tau_j)\) using counts of equal reports. It averages over binomial or nested binomial counts. No timing information gives exactly \(1/2+(s+1/2)/m\). The residual \(1/2\) comes from estimating the present contrast when every observation mixes two common states and the linear weights have no age information.

## Fixed information per record

With an iid symmetric posterior channel of nonzero \(\mathbb E h_i^2\), write \(\bar A=\mathbb E(1/\tau)\), \(\bar W=(1+2s)\bar A-2\). As \(m\) increases,
\[
 m\mathbb E V_m\longrightarrow \frac1{\bar A}+\frac1{\bar W}. \tag{2}
\]
Indeed the terms \(A/m,B/m,W/m\) converge to \(\bar A,0,\bar W\). Outside a fixed small neighborhood, bounded independent summands give an exponentially small exceptional probability. On it one-record prediction still bounds conditional risk by \(s+2\), so even after multiplying by \(m\) its contribution vanishes. Inside, the scaled ratio is bounded with denominator bounded away from zero. This limit requires fixed \(s>0\) and nonvanishing timing information.

For N, \(\bar A_N=1/[s+(1-d^2)/2]\). For E, \(\bar A_E=q/s+(1-q)/(s+1/2)\). The right side of (2) decreases in \(\bar A\). Thus the smaller leading MSE is E for
\[
 s<\frac{q(1-d^2)}{2(d^2-q)}
\]
and N for strict reverse inequality when \(0<d<1\). Here \(0<q<d^2\) because the series
\[
 J(\sqrt t)=(\ln 2)^{-1}\sum_{n\ge1}t^n/[(2n-1)2n]
\]
is strictly convex on \(0<t<1\) and joins zero to one. Leading constants alone need not order finite samples. At \(s=1/8,p=1/4\), N has smaller risk at seven records, E at eight. [Rational bounds](../../results/ages/seven_eight.csv) use \(.188<3\log_2(3)/4-1<.19\), from \(2^{198}<3^{125},\ 3^{75}<2^{119}\), and monotonicity with the probability of a correct date.


## Fixed total age information

Give either scheme \(b>0\) bits in total, so that \(q=b/m=J(d)\) and \(m\ge b\). Set \(a=2s\) and \(c=2\ln2\).

**Proposition.** The limiting risks are
\[
 V_N=\frac{1/2}{1+cb/(a+1)},\qquad
 V_E=\tfrac12\mathbb E\frac{a}{a+K},\qquad K\sim\operatorname{Poisson}(b).
 \tag{3}
\]
If \(s\ge s_* = 1/(4\ln2-2)\simeq1.29435\), N has strictly smaller limiting risk for all positive finite \(b\). Below that variance, N has smaller limiting risk for small \(b\), E has smaller limiting risk for large \(b\), and there is exactly one positive crossover.

**Proof.** In (1), \(A\ge m/(s+1/2)\). For either scheme \(B\) is bounded in mean square since the summands are centered and \(m\mathbb E h_i^2\) stays bounded. For N, \(md^2\to cb\) by the series for \(J\), so \(W\to 2cb/(a+1)\). For E, \(W=K_m/s\) where \(K_m\sim\operatorname{Binomial}(m,b/m)\) tends in law to \(K\). Divide both numerator and denominator by \(A\). The conditional MSE differs from \(1/(2+W)\) by a term tending to zero in probability, and is bounded by \(s+2\). This proves (3).


An integral for the erasure limit is
\[
 2V_E=\int_0^1 a(1-x)^{a-1}e^{-bx}\,dx .
\]
Indeed expand \(\exp(b(1-x))\) and integrate. Hence twice the two risks are Laplace transforms of \(X\) with beta parameters \((1,a)\) and \(Y\) exponential of rate \(r=(a+1)/c\), respectively E and N. The CDF difference is
\[
 F_X(x)-F_Y(x)=e^{-rx}-(1-x)_+^a,\qquad x\ge0.
\]
When \(a\ge r\) it is positive for \(x>0\). Otherwise it changes sign once, from negative to positive at \(x_0>0\), since \(-\ln(1-x)/x\) increases from 1 to infinity on \((0,1)\). Integration by parts gives \(2(V_E-V_N)/b\) as the Laplace transform of this difference. At \(b=0\) that transform equals \(\mathbb E Y-\mathbb E X=(c-1)/(a+1)>0\). With one sign change it is negative for sufficiently large \(b\) since negative contributions on a closed subinterval of \((0,x_0)\) eventually dominate the positive tail. Multiplying the transform by \(e^{b x_0}\) makes it strictly decreasing since the weight increases to the left and decreases to the right. Thus the crossover is unique. Substituting \(a=2s\) yields the stated variance boundary. ∎

The order of limits matters. For each fixed positive per-record information, either method eventually has vanishing MSE. At fixed total information both limits are nonzero. These are the performance of **two specified channels and a restricted reading rule**. Neither follows from a physical law relating bits to available power. Reports selected jointly, a known prior for levels, a nonlinear reader inferring age groups from the record values, or drift with more than one old state changes the decision problem.
