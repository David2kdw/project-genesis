# Forecasting finite-size establishment before observing paths

[F3 design](../../research/design/F-capacity.md) · [Census model](conventions.md) · [Frozen forecasts](../../results/conventions/forecast.csv) · [Implementation](../../genesis/formation.py)

This note separates a fixed-time covariance formula from a long-horizon approximation. The latter can fail even if the former works. Entry requires full capacity and a fraction at least .9 of all sites having one and the same reading, writing and previous offset. Time is bounded by 1200. The initial writing and reading signs are unbiased and independent. A separate set of controls changes this event or horizon.

## Random deviations from a symmetric population

Use the binary notation in equation (2) of the [model](conventions.md). At a symmetric fluid trajectory the four odd moments vanish. Let \(M_t\) be the linear map on the odd coordinates in the right side of (2), using the current even trajectory. Odd derivatives with respect to the even coordinates are zero there. In each of the eight primary cases \(\lambda<\lambda_*\), so every fixed step before and including the projection time has strict slack at the capacity boundary. Let \(\Sigma_t\) denote the covariance on the scale \(\sqrt K\) for \((W,J,U_3,K_1)\). Initially \(\Sigma_0=\operatorname{diag}(1,1,0,0)\). Then, at any **fixed** t as K tends to infinity,
\[
 \Sigma_{t+1}=M_t\Sigma_t M_t^\top+Q_t^{\rm site}+Q_t^{\rm pair}. \tag{1}
\]

Here is the innovation calculation. All quantities on the right use the balanced trajectory. Set
\[
 H=hn+jT,\quad V=1-H,\quad S=mn+lT,\qquad d_p=v^2(mD+lF),\quad b=(d_p,S)^\top .
\]
Given an operation of type \((w,r,k)\), let \(I\) be the indicator of a reservation and P the number of tickets it pools. Preassign independent copied signs \((a,c)\) to each viable ticket. The centered site noise can be calculated using the following *uncentered* contributions, centered within each parent type when taking the covariance:
\[
 L=(a,c,w[ac-d_p/V], w[1-S/V])^\top,\qquad
 Z=(a,c,0,0)^\top,\qquad
 Q_t^{\rm site}=\sum_{wrk} z_{wrk}\operatorname{Cov}\left(I L+\sum_{j=1}^{P} Z_j\mid w,r,k\right). \tag{2}
\]
A reservation leaves k equal to its parent's w. It also **removes** that sign from the free destinations, changing the pooled expectation in the last two coordinates by \(-wb/V\) to first order. This is the negative term in L. The derivative from changes in the denominator V and in the pooled sign composition multiplies the zero balanced mean mark. No new masks need to be sampled for the innovation of the signed census. A blank counts as zero while the thermal operation on the next round integrates its uniform random symbol. The random sizes of the two channels are coupled. For \(p_2=\Pr(\text{two viable}\mid w,r,k)\), \(E[IP]=\lambda p_2,\ E[P(P-1)]=2(1-\lambda)p_2\).

For the assignment term, pair each free mark, counting blanks, with a uniformly permuted list of pooled tickets padded by zero-valued dummies. A real ticket supplies the vector \((ac,1)^\top\), multiplied by the sign of the mark in the last two coordinates. The finite permutation identity for fixed lists \(x_i\in\mathbb R\), \(y_i\in\mathbb R^2\), each of length N, gives
\[
 \operatorname{Cov}\left(\sum x_i y_{\pi(i)}\right)
 =\frac{\sum(x_i-\bar x)^2}{N-1}
      \sum (y_i-\bar y)(y_i-\bar y)^\top .
\]
This follows from the equal covariance between different draws without replacement. At \(N=1\) the permutation adds no variance. After division by K and passage to the limit, only the bottom right block is nonzero:
\[
 [Q_t^{\rm pair}]_{3:4,3:4}=
 \frac{n-H}{V}\left(\begin{pmatrix} S&d_p\\d_p&S\end{pmatrix}-\frac{bb^\top}{V}\right). \tag{3}
\]
This residual has zero conditional mean and is uncorrelated with the first-order ticket noise. Sampling destinations independently would drop the finite-population subtraction.

For (1), apply total covariance at each fixed step. The elementary bounded-sum and sampling tails give fourth moments of order \(K^{-2}\) for one-step fraction errors in a neighborhood with strict capacity slack and \(V>0\). Events outside that neighborhood at any fixed step have exponentially small probability. Taylor expansion of the conditional placement mean there has remainder of order \(K^{-1}\) in root mean square, including the bias from the random denominator. Iteration for a fixed number of rounds justifies neglect of this remainder on the \(\sqrt K\) scale. The conditional quadratic terms converge by concentration and boundedness. Thus (1) requires no Gaussian law over the late stages. [Independent checks](../../results/conventions/noise.csv) compare raw second moments at three reservation probabilities. Means are zero by sign symmetry.

## A deliberate extrapolation

Let \(g_0=(1,1,0,0)^\top,\ g_{t+1}=M_tg_t\). A product bias e in the two founder signs induces a first-order odd change \(e g_t\), since the initial cross moment has only a second-order term. The least-squares projection onto this direction has approximate initial-bias variance \(\sigma_t^2/K\), where
\[
 \sigma_t^2=\frac{g_t^\top\Sigma_tg_t}{(g_t^\top g_t)^2}.
\]
Estimate the positive initial bias \(e_*\) giving entry before the horizon using (2) in the model without noise. At a step returning to capacity, the ternary k sign is zero on formerly vacant sites. To compute the exact mass of concordant nonblank triples of sign s, start with
\(\langle (1+s w)(1+s r)(1+s k)\rangle/8\).
Subtract half the fraction with both current signs equal to s on a blank. At full occupancy all blanks are filled from the pool. This latter fraction is the preceding vacant density times the fraction of pooled tickets with both signs equal to s. This correction matters in evaluating an entry that coincides with the return to capacity.

A geometric scan on \([10^{-12},1]\), plus zero, followed by five bracket subdivisions into 128 parts checked for a single transition in the sampled grid. A narrower numerical bracket does not establish exact monotonicity or a rigorous threshold. Model the projected deviations as a centered normal random variable entirely carried by the common bias. Predict
\[
 \widehat P_K(\mathrm{entry})=2\Phi(-e_*\sqrt{K}/\sigma_{60}).
\]
The accompanying columns suppress all innovations after initialization (**initial**) or only the conditional assignment noise (**no_pairing**). Other projection times are fixed sensitivity checks. Nothing in the fixed-time calculation proves this long-horizon substitution. In particular it ignores early extinction, noise transverse to the fitted direction, changes of variance along asymmetric paths, late fluctuations, and discreteness of the event. It always forecasts a decrease as K grows at fixed threshold. Any interior peak is a qualitative failure. The projection time was not chosen to minimize an observed error.
