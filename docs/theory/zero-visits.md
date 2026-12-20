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
