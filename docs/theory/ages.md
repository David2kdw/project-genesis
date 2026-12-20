# Relational records with no inherited zero

[D2a design](../../research/design/D-ages.md) · [Tests](../../results/ages/README.md) · [Success thresholds](tolerance.md) · [Noisy time tags](tags.md) · [Precedents](../../literature/notes/relations.md)

## What has and has not been relaxed

Consider a landscape of sites with a scalar field \(x(t)\). A transient activity can compare two sites at the same instant. Its reading at either site includes an arbitrary additive origin specific to the episode. Only the difference survives. The episode ends completely. Much later a system consists of the surviving records and a new local measurement. Can the records help it act elsewhere? A concrete task is to bring a response within \(w\) field units of the current target value after measuring the field once, exactly, at a reference site. The reference as well as the desired response are in the new system's frame.

This permits storage without retaining an individual, a teacher or a universal additive origin. It still supplies common units, orientation, identities of sites, a linear medium, correct interpretation of a difference, a specified goal and, in the ideal readings, access to the entire component. It cannot explain the origin of all compatibility. Cost, speed and a process maintaining the records are separate questions. A stationary Gaussian signal with known absolute level statistics could supply an informative prior. We allow arbitrary initial levels.

For a connected, finite, undirected multigraph give each of \(m\) edges any orientation, with incidence row \(b_e^\top\) equal to minus one at the tail and plus one at the head. Let \(B\) stack the rows. Each edge stores a single difference of age \(T_e\ge0\),
\[
 y_e=b_e^\top x(-T_e)+\epsilon_e .
\]
Errors have zero mean and covariance \(sI_m,\ s>0\), independent of recording times and field. We assume the timing and graph design do not depend on the field or the errors. If actions create new records conditional on earlier errors this independence can fail.

For a distinct pair of sites \(a,b\), take \(z=e_b-e_a\). A linear reader returns \(x_a(0)+f^\top y\). To handle all static fields, it must satisfy
\[
 B^\top f=z. \tag{1}
\]
This is precisely the condition for a unit flow from \(a\) to \(b\). It removes unknown initial levels from the error, which is unbiased in the ensemble of centered increments at fixed sampling times. We do **not** condition that ensemble on the current measured level. Linear weights are fixed before reading field values, but may depend on tags about record age. Denote the minimum-norm flow and the squared norm by
\[
 f_0=B(B^\top B)^+z,\qquad R=\|f_0\|^2.
\]
Every other feasible flow adds an orthogonal circulation from \(\ker B^\top\). The effective resistance \(R\) controls optimal linear variance \(sR\) in the static problem, a classical result [reviewed here](../../literature/notes/relations.md).

For an arbitrary contrast, the sum of its entries must vanish on **each** connected component. This is necessary by summing (1) and sufficient by routing along spanning trees. If the condition fails, adding an arbitrary constant to a component leaves the entire distribution of its stored differences unchanged. Even a nonlinear reader cannot achieve uniformly bounded squared error on such a contrast from differences alone. For two indistinguishable target levels separated by \(h\), at least one MSE is at least \(h^2/4\). Conversely, in a static noiseless component the differences determine all levels up to an additive constant. One new anchor fixes them all. This observation has a physical premise about the records, independent of any cognitive label.

## Marginal age is insufficient

Put \(D_t=x(0)-x(-t)\). First suppose centered increments with separable covariance
\[
 \mathbb E[D_tD_u^\top]=
 \tfrac12[F(t)+F(u)-F(|t-u|)]K.
\]
Here \(K\) is a symmetric positive semidefinite site covariance and \(F(0)=0\). Assume this gives a valid process. Brownian increments give \(F(t)=t\). A stationary field with separable time covariance \(r\) gives \(F(t)=2[r(0)-r(t)]\). Stationary increments alone do not force the stated symmetry for multivariate processes. Positive and negative time lags may have different cross-covariance.

Compare **S**, one common random age \(T\), to **I**, independent copies of \(T\) across all edges. Let \(A=\mathbb EF(T)<\infty\) and \(d=\tfrac12\mathbb EF(|T-T'|)\) with \(T'\) an independent copy. Then \(0\le d\le A\), assuming a nonzero field, since \(A-d\) is the factor in the covariance of the time-averaged increment \(\int D_t\,dP_T(t)\). If \(K=0\), no drift terms contribute.

**Proposition.** With fixed weights satisfying (1), the two MSEs are
\[
 \begin{split}
 V_S(f)&=s\|f\|^2+A z^\top K z,\\
 V_I(f)&=s\|f\|^2+(A-d)z^\top K z+d\sum_e f_e^2 b_e^\top K b_e .
 \end{split} \tag{2}
\]
Indeed the only errors are \(f^\top\epsilon-\sum f_e b_e^\top D_{T_e}\). Under S all pairs of increments have covariance \(AK\) after averaging over the clock. Under I the same holds on the diagonal, but off the diagonal the factor is \(A-d\). Expanding the variance and using (1) proves (2).

When \(K=I\), the minimizer of each expression is \(f_0\). The optimal difference is
\[
 V_I-V_S=2d(R-1). \tag{3}
\]
For unit Brownian drift the multiplier is the **mean absolute age difference**. On a long simple path the intermediate increments cancel when acquired together. Timing dispersion breaks that cancellation. With enough redundant parallel paths, independent timing averages down changes at the endpoints, which no number of simultaneous measurements can remove. A single unit edge gives exactly zero difference. A common shift \(K=\mathbf1\mathbf1^\top\) has no effect in either design.


For general \(K\) the fixed independent-age optimum instead minimizes a weighted resistance with edge weights \(s+d\, b_e^\top K b_e\). Even on a single path of \(m>1\) unit steps the order can reverse. Take a common fluctuating gradient, \(K=xx^\top\) for coordinates \(x_i=i\). The endpoint variance factor is \(m^2\) and the sum over edges is \(m\). Dispersing the ages now reduces error. A spatially smooth, translation-invariant covariance can also give the reversal. With \(K_{ij}=\exp[-(i-j)^2/(2\ell^2)]\), the change has the sign of \(m(1-r)-(1-r^{m^2})\) for \(r=\exp[-1/(2\ell^2)]\) and \(d>0\). The sum \(1+r+\cdots+r^{m^2-1}\) increases from 1 to \(m^2\), so exactly one finite positive length scale separates the rankings.

If edges are grouped into simultaneous batches with independent ages across batches, replace the last sum of (2) by
\(\sum_j (B_j^\top f_j)^\top K (B_j^\top f_j)\)
using the corresponding subsets of rows. This makes the agreement of opposite incoming and outgoing weights at intermediate sites explicit.

## Known ages and the limits of a static reading

Under Brownian drift, conditional on the ages, the covariance governing a contrast is
\[
 H_{ej}=s\,1_{e=j}+\min(T_e,T_j)b_e^\top K b_j.
\]
Equivalently the MSE is
\[
 s\|f\|^2+\int_0^\infty
 \left\|K^{1/2}B^\top\operatorname{diag}(1_{T_e\ge t}) f\right\|^2\,dt. \tag{4}
\]
Each part of the past contributes only through records already present in that part. With common times (1) fixes the entire second term, so the times cannot improve the MSE. With variable times choose an orthonormal basis \(C\) of the circulation space as columns. Minimizing the quadratic in \(f=f_0+Cu\) gives
\[
 f_\star=f_0-C(C^\top H C)^{-1}C^\top H f_0.
\]
On a tree there are no free coordinates. Because \(s>0\), the inverse exists whenever the basis is nonempty. Alternatively, dropping the column of the reference site from \(B\) to get \(B_-\), the solution is \(H^{-1}B_-(B_-^\top H^{-1}B_-)^{-1}z_-\). Both are checked in the [experiment](../../results/ages/README.md). Positive weights on complete paths are not required.

With Gaussian increments and errors independent of the acquisition, error at a given mask is centered normal. At known ages the same optimum maximizes the chance of falling inside every symmetric tolerance interval within the unbiased linear class. For unknown ages its mixture distribution need not have this property. [How often the ordering can switch](tolerance.md) and [the value of even noisy age tags](tags.md) require separate results.
