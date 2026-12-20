# When each label can read exactly 33 others

[Reciprocal selection](diversity.md) · [Experiment](../../research/design/H-regular-test.md) · [Equations in code](../../genesis/regular.py) · [Integer verification](../../experiments/regular_proof.py)

We hold fixed the number of labels, every degree, edge count, compatibility of all settings, and density on two dates. Only the pattern of excluded readings changes. Even on these fixed graphs there is a difference between existence of a sustained state, access to it from a given preparation and the probability of observing it over a finite time.

## Structure

Use 36 labels, no within-label transmission and one blind visit. Connect every pair in different blocks.

* In **triples**, partition labels into twelve blocks of three and exclude every within-block edge.
* In **squares**, partition into nine blocks of four. In each block remove a four-cycle. The two remaining undirected edges are disjoint, here called the plus and minus pairs. A member can read its partner, no other member of the same block.

These graphs are 33-regular, connected with diameter 2, each with 594 edges. A clique may take at most one member per triple or two partners per square. These bounds are attained, giving clique numbers 12 and 18. Among any subset of remaining labels, count one per nonempty triple. In squares add the larger remaining pair size from each block.

For shares p and q define \(e=p^\top Bq\) with B the adjacency matrix and \(\kappa=33/36\). In either graph, uniformity on **either** date gives \(e=\kappa\). For the [prepared parameters](../../configs/provision.json), \(\kappa<b_c/b\), where \(b_c=B_c(a)\) in [the placement classification](traffic.md). Uniform shares on both dates stay uniform and the deterministic trajectories from density .35 coincide and collapse. The maximum static exposure is 11/12 for triples but 17/18 for squares. By [the network criterion](diversity.md), only squares admit a positive equilibrium.

For triples let \(u_j(p)\) be the total in block j minus 1/12. Then \(e=\kappa-\sum_j u_j(p)u_j(q)\). For squares write \(u_j(p)\) for the block total minus 1/9, \(v_j(p)\) for plus mass minus minus mass within block j, and \(w_{ji}(p)\) for the signed difference of the two members of pair i in block j. All use fractions of the **whole** population. By summing forbidden pair products one obtains
\[
 e=\kappa-\tfrac34 u(p)^\top u(q)
            +\tfrac14 v(p)^\top v(q)-\tfrac12 w(p)^\top w(q).       \tag{1}
\]
The three contrast spaces have eigenvalues \(-3,+1,-1\) of B, dimensions \(8,9,18\) respectively. In triples the two spaces are between-block with eigenvalue −3 and dimension 11 and within-block with eigenvalue 0 and dimension 24. A unit contrast between the two pairs of one square has entries \((1,1,-1,-1)/2\) there. A sign in (1) does not imply a fixed sign for actual successive-layer products. Changes in composition across dates matter.

## A two-group slice

In squares take 18 labels of each sign, split evenly within a sign. In triples let six entire triples take each sign. Let s be the difference of total shares between signs and r its value on the preceding date. Let n,m be the corresponding total densities. This slice is invariant in the deterministic model. With \(d=1/36\) for squares and \(d=-1/12\) for triples its update is
\[
 e=\kappa+d s r,\quad n'=1-e^{-n(a+bme)},\quad
 s'=\frac{s+\rho r}{1+\rho rs},\qquad \rho=\frac{b m d}{a+b m\kappa}.        \tag{2}
\]
For squares the deterministic system on \((n,m,s,r)\) is order preserving when \(s,r\in[0,1]\). Indeed \(0\le\rho<1\) is increasing in m, and the last fraction is increasing in s and \(\rho r\). With positive initial s and zero r, s remains nondecreasing. In a persistent solution it tends to 1, by (2). An equilibrium then has coefficient \(17/18\).

With both densities .35 and previous signed bias zero, a limiting transition separates small initial s yielding collapse from larger s yielding persistence. Monotonicity suffices to bracket the sets. In fact lower-root convergence can occur for at most one initial s. If two distinct starts both approached that positive saddle, their strictly ordered densities would eventually have a gap \(d_{t+1}\ge A d_t+C d_{t-1}\) with fixed positive A,C satisfying \(A+C>1\), by differentiating the limiting lower-root map and using the nonnegative exposure difference. Such a gap cannot converge to zero. Both the collapse and upper-root regimes are open on this slice. Collapse traps a pair below .13 in finite time. In the upper regime one can choose a coefficient strictly below 17/18 and a density strictly between its two roots, then reach both strictly better exposures and two densities above this level in finite time. By continuity and increasing shares, nearby starts also reach the upper regime. Equivalently one can use the fixed bounds .93 and .25 here. The unique separating state thus approaches the lower equilibrium.

[Outward-rounded comparisons](../../results/regular/certificate.csv) give different brackets for two endpoints.

| Event | Initial s below the cut | Initial s above the cut |
|---|---:|---:|
| Density ≥.15 at date 1,536 | .03312376 | .03312378 |
| Density stays away from zero as time tends to infinity | .03312380 | .03312381 |

At .03312380 the date-1,536 density exceeds .1756 but two consecutive values are below .13 by date 1,687. At .03312381 a positive lower bound is certified by date 1,808. This is sensitivity to an imposed observational endpoint. No ability to prepare natural populations at this precision is presumed. Monotonicity allows rounding the two endpoint updates in the same direction at each step. The decimal precision certifies numerical comparisons for a specified deterministic system, not physical parameters.

## Fluctuations about the uniform path

This part gives a local approximation and two falsifiable forecasts, not a proof of their accuracy over long histories. Let \(k=36\), \(g=a+bm\kappa,\ L=ng,\ f=1-e^{-L},\ c=f/L\). For a unit eigenvector orthogonal to constants with eigenvalue \(\mu\), the derivative of the update of **shares** along the deterministic symmetric trajectory is
\[
       z_{t+1}=z_t+C_t z_{t-1},\qquad C_t=b m\mu/(k g).
\]
Use \(V_0\) for the per-user ticket variance at incoming visibility \(m\kappa\), including randomness of whether the mark is seen. Let \(p_0=1/d_{\rm alphabet}\), \(p_1\) the repeat probability, \(\gamma\) reliability, R reset and x the setting. Then
\[
 V_0=g+2\gamma^2 R(1-x)[p_0+(p_1-p_0)m\kappa]-g^2 .
\]
Applying the without-replacement covariance from [H2](audience.md) at this point gives the one-update limiting variances in units of \(1/K\),
\[
\begin{split}
 D_t(\mu)&=\frac{(n/k)V_0-b^2 n^2 m\mu^2/k^3}{L^2}+\frac{1-c}{k f},\\
 V_t&=n V_0-b^2 n^2\kappa^2 m(1-m),\\
 U_t&=(1-f)^2 V_t+(1-f)-(1+L)(1-f)^2 .
\end{split}                                                       \tag{3}
\]
D is for the next share contrast, V for viable tickets divided by capacity and U for the next density. The covariance correction for the ticket vector is proportional to \(B B^\top\) on contrasts since row and column sums are constant. Distinct orthogonal modes and density have zero leading covariance. The additional term in D comes from a uniform sample of the viable tickets, normalized by the number seated. These expressions need only fixed-step covariance propagation and interior deterministic densities. A high-dimensional or growing-time Gaussian approximation does not follow automatically.

**Equivalent initial bias.** Start one positive mode at dates −1 and 0 with values 0 and 1 in the linear equation. Call the resulting response \(l_t\). Start the random linear equation at zero on both dates, with independent centered normal innovations of variance \(D_t(1)\) in the \(\sqrt K\)-scaled coordinate. Let \(H_t\) be the resulting variance of this coordinate. The norm of the nine positive coordinates on the two-group slice is \(|s|/6\). At the preselected anchor \(t=400\) we set
\[
 \widehat s = \frac{6\sqrt{H_t}}{l_t\sqrt K}\,\chi_9 .
\]
This matches the norm, while replacing the directional pattern by a two-group perturbation of the same size. Compare with the deterministic 1,536-step threshold. The high prediction is the probability of exceeding it. We use zero for triples. The [initial bias calculation](../../results/regular/seed.csv) ignores aggregate noise and the impact of large excursions well before the anchor. In particular it cannot lose any labels.

**Nonlinear approximation.** In squares, give each block exactly 1/9 share and equalize the two members of each pair. Retain nine signed differences \(s_j\) within their respective blocks, normalized by block mass, and previous values \(r_j\). The deterministic update of each conditional bias is (2) with d = 1/36. Density uses \(e=\kappa+\sum s_j r_j/324\). To each bias add independent centered Gaussian noise of variance \(18^2 D_t(1)(1-s_j^2)/K\). For triples keep only density at exposure \(\kappa\). In both approximations add independent variance \(U_t/K\) to the density update. Re-evaluate (3) at the two current totals, truncate shares and densities to their admissible intervals, make zero absorbing and omit all finite-capacity mean corrections. The multiplier 18 maps the orthonormal coordinate to a within-block bias at balance. The variance shrinkage and clipping at the boundary are heuristic. This approximation can lose one pair but can never make an entire block or the last pair in one block disappear while density is positive. These composition and noise assumptions need checking against [the complete finite process](../../experiments/regular.cpp).
