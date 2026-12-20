# I2 · A sharp population-law threshold with structurally empty fields

[Investigation record](../../research/design/I-zero.md) · [Reading and version notes](../../literature/notes/intervals.md) · [Numerical certificate](../../results/zero_visits/README.md)

## Model and question

This note concerns the following specific family of exchangeable binary visit laws. It is the homogeneous zero-inflated version of the persistent and transient mixture studied in [Huynh & Hwang, arXiv:2304.02851v1](https://arxiv.org/abs/2304.02851v1), §§2.1, 3, 3.1. That manuscript states identifiability for four or more visits with an interior community parameter. We examine **global** uniqueness. The related three-author paper [10.1214/24-AOAS1888](https://doi.org/10.1214/24-AOAS1888) has a separate version record. This analysis concerns the equations here and the two-author preprint only.

A cell is eligible with probability \(0<\psi<1\), independently of all ensuing processes. If ineligible, every visit is silent. In eligible cells, a Poisson number with mean b stays for every visit. In addition a new, independent Poisson number with mean \(\ell\) is present on each date, only on that date. Spells are recovered independently with probability \(0<q<1\) per date. Counts are independent before the persistent population is reused. Both means are finite and strictly positive. In the preprint's notation \(\mu=b+\ell,\ c=b/(b+\ell),\ r=q\). The cell can be eligible and yet empty on any one visit.

Write \(a=q\ell>0,\ p=-\log(1-q)>0\). Void probabilities on any k specified visits are
\[
 F(k)=1-\psi+\psi\exp\{-ak-b(1-e^{-pk})\}.                       \tag{1}
\]
Indeed single-date arrivals avoid recovery with probability \(\exp(-a)\) per visit, and each persistent spell avoids all k with probability \((1-q)^k\). Averaging over counts gives (1). For m visits the values \(F(0)=1,F(1),\ldots,F(m)\) are equivalent to the full joint law by inclusion–exclusion. They are even equivalent to the distribution of the *total* number of visits with a detection. Conditional on this total, all placements are equally likely.

**Claim.** In the open parameter domain, global identification from the law is possible exactly for \(m\ge6\). Four visits can fail even when the local parameter map at each of two answers has full rank. A fifth can fail too. Six suffice without any generic-position qualification. These statements concern exact probabilities. Distinguishing the examples statistically can require very many independent histories.

## 1. Six suffice

We give an upper bound on the number of intersections between any two distinct curves in (1), considered as functions of **real** x. Derivatives in x are only a proof device. No fractional visit is observed.

Put \(g=a+pb e^{-px}\), so that \(-F'(x)>0\), and let
\[
 v(x)=-\frac{d}{dx}\log(-F'(x))
      =g+p-\frac{pa}{g}.
\]
This is strictly decreasing from infinity to a. At a given value \(v>a\) define
\[
 z=\sqrt{(v-p)^2+4ap},\qquad
 g=\tfrac12(v-p+z),\qquad
 S(v)=-v'(x)=\tfrac12(v+p-z)z>0.                               \tag{2}
\]
Indeed \(g'=-p(g-a)\), so \(-v'=p(g-a)(1+pa/g^2)=(v-g)(g+pa/g)\). The slope as a function of v is independent of both b and \(\psi\).

### Slope lemma

If \((a_1,p_1)\ne(a_2,p_2)\), then \(S_1(v)=S_2(v)\) has at most **three** distinct roots on \(v>\max(a_1,a_2)\).

**Proof.** Use \(s=z_1+z_2\). It is strictly convex since
\(z_i''=4a_i p_i/z_i^3>0\). We have \(z_i<v+p_i\), by squaring. When \(p_1=p_2=p\), \(z_2-z_1\) never vanishes, and \(2(S_2-S_1)=(z_2-z_1)(v+p-s)\). Strict convexity gives at most two roots.

Otherwise order \(p_1<p_2\) and put
\[
 P=(p_1+p_2)/2,\quad d=p_2-p_1,\quad
 w=(p_2 a_2-p_1 a_1)/d,\quad v_0=P+2w.
\]
Then \(z_2^2-z_1^2=2d(v_0-v)\), and from (2)
\[
 S_2-S_1={d\over s}\left\{s^2/4+(v-v_0)(s-v-P)\right\}.         \tag{3}
\]
Consequently an intersection requires
\[
 s=-2(v-v_0)\ \pm\ 2\sqrt{2(v-v_0)(v-w)}.                       \tag{4}
\]
At \(v=v_0\) equation (3) cannot vanish. At \(v=w\) it requires \(s=2(v+P)\), impossible since \(z_i<v+p_i\). This leaves two possible regions.

*High region, \(v>\max(v_0,w)\).* Only the plus sign in (4) is positive. The right side is concave since the geometric mean of two positive affine functions is concave there (or differentiate twice). Strict convexity of s gives at most two intersections. If \(w\ge P\) there are none. Indeed \(v>v_0\ge3P\) gives \(s\ge 2v-2P>v+P\), contradicting (3).

*Low region, \(v<\min(v_0,w)\).* This requires \(w>0\), hence \(v_0>w\). With \(h=v_0-v>v+P\), the plus sign in (4) would give \(s>2(v+P)\). Only
\[
 s=L(v)=2h-2\sqrt{2(v_0-v)(w-v)}
\]
remains. Here \(L'>1\). For example, with \(u=\sqrt{1-(v+P)/h}\in(0,1)\), \(L'=-2+2/u+u\). Also \(L''>0\) and \(L'''>0\), since \(L''\) is a positive constant times \([(v_0-v)(w-v)]^{-3/2}\), strictly increasing. For \(v\le p_2\) we have \(s'=(v-p_1)/z_1+(v-p_2)/z_2<1\). Thus \(s-L\) is strictly decreasing in this part. For \(v>p_2\), \(s'''=\sum_i -12a_ip_i(v-p_i)/z_i^5<0\). Hence \(s'-L'\) is strictly concave on this last part, with at most two zeros. Overall \(s-L\) can have at most three zeros by Rolle's theorem. If \(w<P\), the entire low region lies below \(p_2\) and there is at most **one**.

For \(w<P\) combine one low and two high. For \(w\ge P\) combine three low and zero high. This proves the lemma.

### Count the intersections

At any common value of \(v_1(x)=v_2(x)\), their inverses \(x_i(v)\) coincide. The derivative of \(x_1-x_2\) is \(1/S_2-1/S_1\), vanishing at most three times by the lemma. Thus \(v_1-v_2\) has at most four distinct zeros. The derivative of \(\log(-F_1')-\log(-F_2')\) equals \(v_2-v_1\), so equality of the first derivatives is possible at most five times. A final application of Rolle gives at most **six** distinct zeros of \(F_1-F_2\).

For the omitted case of identical a,p, unequal b orders g and hence v strictly at every x. If also b is equal, equality of F at a single positive x forces equality of \(\psi\). This treats all cases. Since 0 and six positive visit counts give seven distinct points, equality of the six-visit laws implies identical parameters. Marginalizing a longer record proves the same for every \(m>6\).

## 2. Five can fail

Here is a constructive lower bound. Put \(V_k=\exp[-ak-b(1-t^k)]\) with \(t=1-q\), and suppose the first eligible fraction is \(x/2\) with \(0<x<1\). Try \(1/2\) for a second eligible fraction. The *conditional* void probabilities the second model must realize are
\[
 U_k=1-x+xV_k,\quad L_k=\log U_k,\quad D_j=L_j-2L_{j+1}+L_{j+2}.
\]
A conditional log void of this family has \(D_j=b'q'^2(1-q')^j\). Whenever \(D_0>0\), the first three values force
\[
 q'=1-D_1/D_0,\quad b'=D_0/q'^2,\quad
 \ell'=(-L_1-D_0/q')/q'.                                        \tag{5}
\]
Require \(0<q'<1,\ b',\ell'>0\). The remaining equations through visit m are exactly
\[
 E_j=D_0D_j-D_1D_{j-1}=0,\qquad j=2,\ldots,m-2.                  \tag{6}
\]
Sufficiency follows because the second differences then form the required geometric sequence and \(L_0,L_1\) determine the two remaining integration constants. With (5) the second model realizes \(U_k\) for every \(k\le m\), so the two *unconditional* laws coincide. This is also a one-dimensional inversion method with observed V replaced by the unconditional void vector and x by the reciprocal of a proposed \(\psi\), subject to positive U and admissible parameters.

The table gives **rounded coordinates** of two pairs of interior solutions. Use the certified roots described next for exact equality.

| m | model | \(\psi\) | \(\ell\) | b | q |
|---:|---|---:|---:|---:|---:|
| 4 | A | .24258066 | .40000000 | 1 | .10000000 |
| 4 | B | .50000000 | .05112226 | .36598640 | .15698575 |
| 5 | A | .49932381 | 1 | 4.63158912 | .50000000 |
| 5 | B | .50000000 | .13343168 | 6.09748215 | .44853386 |

The four-visit pair has a much larger ambiguity in \(\psi\). The five-visit pair has a large ambiguity in the mean of the transient component. For the latter, \(F_B(6)-F_A(6)\) lies strictly between \(-4.523\) and \(-4.522\) times \(10^{-6}\).

### Computer-assisted existence proof

For \(m=4\) hold \((\ell,b,q)=(2/5,1,1/10)\) fixed, solve for x. For \(m=5\) hold \((\ell,q)=(1,1/2)\) fixed, solve for \((x,b)\). The exact center strings c are in [CASES](../../experiments/zero_visits.py). Work on each closed sup-norm box of radius \(R=10^{-43}\) around c. Let E denote the vector in (6), and let A be the inverse of the rational midpoint matrix of the interval evaluation of \(E'(c)\). The code encloses A, without assuming that a floating-point estimate is invertible. Use \(G(z)=z-AE(z)\).

The [integer bounds](../../results/zero_visits/witnesses.csv) show that every coordinate of \(|AE(c)|/R\) is below \(3\cdot10^{-17}\) and every absolute row sum of \(I-AE'(z)\) throughout the relevant box is below \(3\cdot10^{-35}\). By the mean value bound, G maps the box into itself and contracts there, hence has a unique fixed point in the box. Since A is invertible, this certifies a root. All range checks in (5) and on the original parameters hold throughout the box. This proves existence using equations, independently of whether equality to many decimal places could have been obtained by rounding. It does not claim that these are all the solutions outside the box.

The implementation uses [integer intervals](../../experiments/provision_proof.py) with scale \(10^{170}\), outward division by positive intervals and first derivatives by the chain rule. To bound \(\exp(-z)\) for \(0\le z\le16\), divide z by eight, use alternating sums for \(1-\exp(-z/8)\) at orders 180 and 181 and square three times. For the logarithm multiply by a power of two to put y in the positive series domain, subtract the corresponding multiple of \(\log 2\), and use
\[
 \log y=2\sum_{j=0}^{124}\frac{t^{2j+1}}{2j+1}+\epsilon,\quad
 t=\frac{y-1}{y+1}\in[0,1/2],\quad
 0\le\epsilon\le4\,t^{251}/251.
\]
The last inequality follows by summing a geometric upper bound on the tail. Failure to enclose derivatives, to divide within range or to contract stops the calculation.

### Regular local estimates can coexist with distant alternatives

For observed probabilities \(P_k=1-\psi_A+\psi_A V_k\), the analysis leading to (5) uses \(U_k=1+(P_k-1)/\psi\), so \(x=\psi_A/\psi\) at this observation. The first residual \(E_2\) has nonzero derivative with respect to x both at \(x=1\) and at the other certified root for **each** pair. The columns slope_base and slope_rival in the certificate bound these derivatives with the A-model conditional parameters held fixed. The derivative with respect to \(\psi\) is thus nonzero as well. The implicit function theorem solves smoothly for \(\psi\) from \(P_1,\ldots,P_4\) near each solution. Formula (5) then supplies a smooth local inverse for the other three parameters. Therefore both four-dimensional parameter maps have full local rank. In the four-visit case their images contain overlapping open neighborhoods. Nonuniqueness there cannot be removed by discarding a lower-dimensional exception. This argument does not establish open-set nonuniqueness with five visits.

## 3. Scope

Excluding \(\psi=1\) keeps all examples in the interior. The upper argument still works for \(0<\psi\le1\). Cases such as \(b=0\) have a different answer. Then the conditional law is iid Bernoulli with success probability \(1-\exp(-q\ell)\), so no number of visits separates q from \(\ell\). With **known** \(\psi\) the first three visits identify the interior conditional parameters by (5). With **general contiguous intervals**, the slope argument does not apply. With unknown field heterogeneity or arbitrary intermittent phases, even the four-parameter description itself can fail. The model parameters refer to a specified hierarchy of cells, episodes and recoveries. A structurally empty cell has no unique physical interpretation. In a signal search an unsuitable region and a permanently masked receiver can implement the same state.

## 4. What is the cost of a distinction?

For an exchangeable m-visit record with k positive bits, the count probability is
\[
 p_k=\binom{m}{k}\sum_{j=0}^{k}(-1)^j\binom{k}{j}F(m-k+j).
\]
The number of positive visits suffices here. If two laws first differ at m, their difference at each **pattern** with k ones is \((-1)^k\delta\) for \(\delta\) their difference at \(F(m)\). Their total variation distance is \(2^{m-1}|\delta|\).

Suppose the two candidates A,B are specified exactly, have equal prior odds and there are n independently sampled, statistically identical cells, each visited m times. The optimal average probability of a correct choice equals \((1+\operatorname{TV}(A^n,B^n))/2\), by choosing the larger likelihood on each possible outcome. Put \(\rho=\sum_k\sqrt{p^A_kp^B_k}\). Then
\[
 1-\rho^n\le\operatorname{TV}(A^n,B^n)\le\sqrt{1-\rho^{2n}}.
\]
For the first inequality bound the sum of pointwise minima by the sum of geometric means. For the second apply Cauchy–Schwarz to the difference of the square roots times their sum. Independence multiplies the affinities. Thus 90% accuracy **requires** \(\rho^n\le0.6\) and is **assured** if \(\rho^n\le0.2\). These are bounds for one binary decision with known parameters. Neither gives a sample size for estimating unknown parameters.

There is no finite uniform guarantee for distinguishing arbitrary nearby parameter values. Nor does a minimum gap in eligible fraction alone suffice. Take fixed, different \(\psi\)'s and send q to zero at fixed means. Both laws approach complete silence for every fixed sample design. This is a case where even exact global identification leaves the question of practical distinguishability open.
