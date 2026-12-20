# Reciprocal supply with a one-step delay

[Assignment model and potential](provision.md) · [Blind placement](traffic.md) · [Exact margins](../../results/diversity/certificate.csv) · [Prior work and extent of reading](../../literature/notes/game.md)

This is a derivation for a deterministic model. It is not a biological law. The graph identity at the end is a classical result of Motzkin and Straus. The dynamical issue is whether different compositions on adjacent dates can systematically exceed the best static supply. They can at a given date. For example, two disjoint inputs can transmit with probability 1 across two different labels, but the best equal-date rate is only one half. A static graph calculation therefore does not by itself answer the question.

## Model and result

Take a fixed finite nonempty set of labels, a common interpretation, no change of labels and a symmetric matrix \(0\le B_{ij}=B_{ji}\le 1\) giving the reveal probabilities from j to i. Diagonal entries are allowed. No local preference or shuffling. Write p for label shares among active users and n for active density relative to capacity. Two initial dates −1 and 0 have positive density, each at most 1. With \(0<a,b<1\) and the coverage law of one blind draw plus a second draw by a fraction \(0\le\eta\le1\) of first losers, put
\[
 S(z)=1-\exp\{-z-\eta(z-1+e^{-z})\},\quad e_t=p_t^\top Bp_{t-1},\quad
 Q(p)=p^\top Bp,\quad M=\max_{p\in\Delta} Q(p).
\]
The simplex includes its faces. With a uniform location policy, viable load proportional to contribution, and uniform acceptance among viable tickets, the [H3 law](provision.md) is
\[
 n_{t+1}=S\{n_t(a+b n_{t-1}e_t)\},\qquad
 p_{t+1,i}=p_{t,i}
 \frac{a+b n_{t-1}(Bp_{t-1})_i}{a+b n_{t-1}e_t}.
 \tag{1}
\]
The labels do not choose their supply. The coefficients in the examples come from the operation and ticket laws. For any fixed matrix and finite dates, the count model tends to (1) as K grows, as in the derivation of the [aggregate update](traffic.md).

**Proposition.** Define \(B_c(a)=\min_{0<n<1}(S^{-1}(n)/n-a)/n\).

* Every solution of (1) either goes to zero density or converges to a positive equilibrium in density and composition. At a positive limiting state the active labels all have the same expected return. No label that was present at date 0 has a strictly larger limiting return.
* Existence of some nonvanishing solution is equivalent to \(bM\ge B_c(a)\). The initial state is allowed to use a subset of the labels. Under strict inequality, an open set of strictly positive initial states persists.
* For a simple undirected graph with binary access and no self access, \(M=1-1/\omega\), where \(\omega\) is the largest number of mutually connected labels. The number of vertices, average degree and connectivity alone need not decide persistence.

This is an existence and convergence result. It does not claim convergence to a global maximizer from arbitrary data. The choice of initial conditions and the order of limits matter. A finite system in these examples eventually empties.

## Proof of the upper bound

Let \(u=\limsup n_t\). If a subsequence tends to zero, then its successors also tend to zero since \(S(z)\le z\). Two sufficiently small consecutive values force geometric decay because \(a<1\). Thus a nonvanishing solution stays bounded away from zero. It has \(0<u<1\) and
\[
 u\le S(u(a+bu)).
\]
The following auxiliary inequality for the entire placement family will remove the extra lower bound on the selection denominator in the earlier comparison:
\[
 z>\tfrac74 S(z)^2 \quad (z>0).                                    \tag{2}
\]
For \(z\le .5\) use \(S(z)\le z\). For \(z\ge 1.75\) use \(S(z)<1\). In between, bound S by the coverage with \(\eta=1\), a concave function. On [.5, 1.03] take its tangent at .9, and on [1.03, 1.75] the tangent at 1.2. Each tangent L is positive there. The concave quadratic \(z-7L(z)^2/4\) has strictly positive values at both ends of each interval. The smallest of the four margins exceeds .0062, verified by [integer intervals](../../experiments/diversity_proof.py). These bounds also imply \(S(z)\le z\) is not needed outside the first interval. The latter inequality follows everywhere from \(S'(0)=1\) and concavity.

Consequently \(a/(bu)\ge S^{-1}(u)/(b u^2)-1>3/4\). Write
\(\lambda_t=a/(b n_{t-1})+e_t\). **Eventually** \(\lambda_t\ge3/4+\delta\) for some \(\delta>0\), regardless of early composition. The following potential estimate from [the reciprocal comparison](provision.md) applies starting then, even when the initial shares on the two layers differ. Put \(d_t=p_t-p_{t-1}\) and \(G_t=Q(p_t)-\|d_t\|_1^2/2\). Keeping the weighted square before the last Cauchy inequality in that proof gives
\[
 G_{t+1}-G_t
 \ \ge\ 2\lambda_t\sum_{i:p_{t,i}>0} d_{t+1,i}^2/p_{t,i}
           -\tfrac32\|d_{t+1}\|_1^2
 \ \ge\ 2\delta\sum_{i:p_{t,i}>0} d_{t+1,i}^2/p_{t,i}.             \tag{3}
\]
From date 0 onward support is invariant. The bounded potential has a limit h, the consecutive changes go to zero and \(Q(p_t),e_t\to h\le M\). In particular \(u\le S(u(a+bhu))\). This requires \(bM\ge bh\ge B_c(a)\).

Conversely, at any global maximizer \(p^*\) the entries of \(Bp^*\) are equal to M on the support, by varying mass between two positive labels. Preparing both layers at \(p^*\) and any positive root of \(n=S(n(a+bMn))\) gives a constant solution. Under strict inequality choose \(h'<M\) with \(bh'>B_c(a)\), then a density x with \(S(x(a+bh'x))>x\). In particular \(a/b+h'>3/4\). In an open neighborhood of both layers at \(p^*\) with both densities above x, one has \(G_0,e_0>h'\). The forward potential comparison in [H3a](provision.md) keeps densities above x. This neighborhood intersects the interior even for a maximizer on a proper face.

## Convergence, including continua of stationary compositions

Finitely many equilibria cannot be assumed. Two labels with indistinguishable roles can for example divide a mass arbitrarily. We give a finite-dimensional argument to exclude wandering along such a set. All constants below may depend on the finite matrix and trajectory.

For p on the simplex define a weighted residual
\[
 g(p)=\left[\sum_i p_i\{(Bp)_i-Q(p)\}^2\right]^{1/2}.
\]
For p on a sequence with \(g\to0,\ Q\to h\),
\[
 |Q(p)-h|\ \le C g(p)^{4/3}                                      \tag{4}
\]
eventually. To see this, for small positive g keep the coordinates \(J=\{i:p_i\ge g^{2/3}\}\), which carry all but \(O(g^{2/3})\) mass. On J each absolute residual is at most \(g^{2/3}\). Thus \(p_J,Q(p)\) solve
\[
 B_{JJ}w=\mu\boldsymbol{1},\qquad \boldsymbol{1}^{\top}w=1
\]
up to \(O(g^{2/3})\). There are finitely many J. A fixed inconsistent linear system has strictly positive minimum residual, so for g small enough the selected system is consistent. Projection onto its affine solution space gives an exact pair \(w,\mu\) within \(O(g^{2/3})\), with a uniform constant over this finite collection. No nonnegativity constraint is imposed on w. For each J the value of \(\mu\) is unique by taking the bilinear product between any two solutions and using symmetry. Therefore along the sequence it eventually equals h. Extend w by zeros and expand
\[
 \mu-Q(p)=2(w-p)^\top(Bp-Q(p)\boldsymbol{1})+(w-p)^\top B(w-p).
\]
The quadratic part and the linear contribution on J are \(O(g^{4/3})\). On its complement, Cauchy gives at most \(2g\sqrt{\sum_{i\notin J}p_i}=O(g^{4/3})\). When \(g=0\) the exact support already solves one of the systems. This proves (4).

Let \(v_t=\|\sqrt{p_t}-\sqrt{p_{t-1}}\|_2\), taking coordinatewise square roots. The sum on the right of (3) dominates \(v_{t+1}^2\), and \(\|d_t\|_1\le2v_t\). Thus \(v_t\to0\). Also
\[
 g(p_t)\le C(v_t+v_{t+1}).
\]
Indeed replacing \(Bp_t,Q(p_t)\) by \(Bp_{t-1},e_t\) changes the residual norm by at most \(2\|d_t\|_1\). For the modified norm use (1), which gives \(\lambda_t(\sum d_{t+1,i}^2/p_{t,i})^{1/2}\). The multipliers \(\lambda_t\) and \(p_{t+1,i}/p_{t,i}\) on the support are bounded since density is bounded away from zero and \(a>0\). Factoring each difference of squares therefore gives the stated estimate.

For large t let \(E_t=h-G_t\ge0\). Equation (4) implies \(E_t^{3/4}\le C'(v_t+v_{t+1})\). An eventual zero ends the argument by (3). Otherwise concavity and (3) yield
\[
 E_t^{1/4}-E_{t+1}^{1/4}
   \ \ge\ \frac{E_t-E_{t+1}}{4E_t^{3/4}}
   \ \ge\ c\,\frac{v_{t+1}^2}{v_t+v_{t+1}} .
\]
A zero numerator and denominator can be taken as zero. These fractions have finite sum. By Cauchy the square of any tail partial sum \(D=\sum_{t=m}^N v_{t+1}\) is bounded by a fixed constant times \(2D+v_m\). This gives finite length and convergence to a single \(p_\infty\). Its positive coordinates have \((Bp_\infty)_i=h\). Any label present at date 0 with strictly greater limiting return would eventually grow by a factor uniformly above one in (1), which is impossible.

For density, write \(F(x,y)=S(x(a+bhy))\). We have \(n_{t+1}=F(n_t,n_{t-1})+o(1)\). With \(l=\liminf n_t>0\), \(u=\limsup n_t\), one has \(l\ge F(l,l)\), \(u\le F(u,u)\). Let r and R denote the lower and upper positive roots for h, possibly equal. By [the scalar classification](traffic.md), \(u\in[r,R]\) and \(l\le r\) unless \(l=u=R\).

Suppose \(u>r\). Since F is Lipschitz with constant at most b in y, \(F(r,u)<u\). For a number z slightly above r with \(z<u\) and \(F(z,z)>z\), one still has \(F(z,u)<u\). Along a subsequence tending to u, the preceding value must eventually exceed z. Once two consecutive values exceed z sufficiently late, the strict inward inequality traps the tail above z, contradicting \(l\le r\). This leaves \(u=r\). If \(l<r\), then \(F(r,l)>l\). Choose z just below r with \(l<z,\ F(z,l)>l\) and \(F(z,z)<z\). Along a subsequence tending to l the preceding value must fall below z. This traps the tail below z, contrary to \(u=r\). Hence the density also converges.

## Graph consequence and calibrated examples

For an adjacency matrix with zero diagonal the maximization of Q is twice the edge-sum convention for the Motzkin–Straus theorem. The proof in this normalization is short. In a maximizing distribution of minimum support, two positive nonadjacent coordinates cannot occur. Moving mass between them at fixed sum makes Q affine, so one endpoint would do at least as well with smaller support. The support is a clique. On a clique of size r the objective is \(1-\sum p_i^2\le1-1/r\), with equality at equal weights. This proves the formula. It does not say that **every** maximizer is supported on one clique.

For the [one-visit eight-symbol coefficients](../../configs/provision.json), \(B_c(a)/b\simeq .921409\). For at most twelve mutually accessible labels the coefficient is at most \(11/12<.92\), where the [cost tangent](provision-cases.md) excludes any positive root. At 13 equal weights \(S(.256(a+.256 b\,12/13))-.256> .000065\) by [outward rounding](../../results/diversity/certificate.csv), which suffices to give two roots. [Numerical roots](../../results/diversity/boundary.csv) are .23431 and .28037 at 13, then .17472 and .36389 at 20. These statements count labels connected to one another in a specified model. The number thirteen has no independent physical significance.

If a label can always use its own records then \(M=1\) already on that label. If transmission is directed, the symmetric potential need not have the required sign. If a mark can give an incompatible response, B need not be nonnegative. Neither case is licensed by the graph argument. Discrete populations can lose labels, and a deterministic trajectory restarted after such a loss has a different accessible set. The criterion for that set is still only an existence test.
