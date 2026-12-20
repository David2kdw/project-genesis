# When more access classes change the leading lifetime law

[Question after a failed small-size approximation](../../research/design/H-contrast-drift.md) · [Fixed graphs](critical-graphs.md) · [Homogeneous constants](saddle.md)

A complete multipartite access graph has no growing contrast. For a **fixed** number of equal parts, its leading critical lifetime agrees with the homogeneous diffusion clock. When the number grows, each part can have many occupants and yet fluctuations in relative shares can collectively affect even the leading clock. This note derives a family of time-dependent clocks for the model. The number of classes is a count of distinct sets of readable labels. The model has no direct calibration to species, polities or languages.

## Claim

Use K sites and group the labels by part. There are h parts, \(2\le h\le K\). An occupant reads a previous mark exactly if it belongs to a different part, all occupants perform the same operation and each passes on its own part unchanged. With this access rule grouping is exact regardless of internal label counts. All other operations follow [H4b](critical-graphs.md). The uniform exposure is \(\rho=1-1/h\). Tune the source in the interior of the feasible range so
\[
 b_K\rho=B_*+\lambda L\epsilon^2/(D\alpha)+o(\epsilon^2),\qquad
 \epsilon=K^{-1/3}.
\]
Here \(B_*,\theta,a,L,D,\alpha,\kappa,\beta\) are the [scalar constants](saddle.md) independent of h. Let \(n_t\) be the occupied fraction and \(p_t\) the vector of part shares among the occupied. Start both densities within \(O(\epsilon)\) of \(\theta\), with the scaled slow projection tending to x. In each layer distribute the occupied counts as evenly as integers allow, so initial shares differ from \(1/h\) by at most \(1/(K n_t)\) per part. Which parts receive the extra units can differ between layers.

Let \(h\to\infty,\ h\epsilon\to\gamma\in[0,\infty]\). Put
\[
 \begin{split}
 A&=a+B_*\theta,\quad P=\theta A,\quad c=B_*\theta/A,\quad
 V_0=\mathrm{Var}(\text{viable tickets from one user at balance}),\\
 \Omega&=\theta V_0/P^2+(1-\theta/P)/\theta,\qquad C=D\alpha B_*/L.
 \end{split}
\]
Here \(V_0\) is a single-user variance **before** the negative covariance correction for distinct users, with success-symbol mass equal to the reference mass plus \(B_*\theta/(gR)\). Let
\[
 m_\gamma(s)=
 \begin{cases}
 0&\gamma=0,\\
 \dfrac{\Omega\gamma}{2c}(1-e^{-2cDs/\gamma})&0<\gamma<\infty,\\
 D\Omega s&\gamma=\infty.
 \end{cases}                                                        \tag{1}
\]
The time to first cross any fixed positive density below \(\theta\), and the time to extinction, multiplied by \(\epsilon/D\), converge in distribution and in all positive moments to the **same** time to exit at \(-\infty\) of
\[
       dX=(\lambda-X^2-C m_\gamma(s))\,ds+dW_s,\qquad X(0)=x.         \tag{2}
\]
Crossing here means first reaching or falling below the lower level, and the date of extinction is the first zero count. For bounded h the fixed-graph result at x equal to zero is consistent with (1). We do not assume a rate of convergence uniform in all settings. In particular, the formula with \(h\epsilon\) substituted for \(\gamma\) is a finite-size prediction requiring a test.

Equation (1) is the accumulated squared departure of part shares from uniformity in units \(\epsilon^2\) on the critical time scale. For \(0<\gamma\le\infty\) it is **zero at the start**, even when a stationary linear estimate of that cost would be positive or very large. For increasing \(\gamma\) the extra downward drift in (2) is nondecreasing in magnitude at every s. A common Brownian motion thus orders the limiting passage times. This is an order of *limiting laws in this family*, without a finite-K stochastic ordering of different graphs.

## Dimension-independent one-step bounds

While both densities are bounded away from zero, denote current and previous densities by n and v and shares by p and w. Define
\[
 u_i=1/h,\quad z=p-u,\quad y=w-u,\quad M=\|z\|^2,\quad
 e=1-p^\top w=\rho-z^\top y,\quad
 f=S(n(a+b_K v e)).
\]
All vector norms here are Euclidean unless indicated. The next deterministic share vector and its deviation obey
\[
 \bar p=p-\delta J_p y,\qquad
 \delta=\frac{b_K v}{a+b_K v e},\qquad J_p=\operatorname{diag}(p)-pp^\top .
                                                                    \tag{3}
\]
This follows by normalizing the expected ticket counts. The matrix is positive semidefinite, with operator norm at most \(\max_i p_i\). Write \(p'=\bar p+\xi\), taking a fixed share vector if the new count vanishes. With conditional expectations throughout the step,
\[
 \begin{split}
 &|\mathbb E\xi_i|\le C_1p_i/K+O(e^{-c_1K}),\quad
   \Pr(|\xi_i|>x)\le C_1\exp(-c_1 Kx^2/p_i)+C_1 e^{-c_1 K},\\
 &\mathbb E\|\xi\|^2\le C_1/K,\quad \mathbb E\|\xi\|^4\le C_1/K^2,\quad
   \mathbb E(\ell^\top\xi)^2\le C_1\|\ell\|^2(\max_i p_i)/K.          \tag{4}
 \end{split}
\]
In the first tail, take the first term as zero for \(p_i=0,\ x>0\). We will truncate the exceptional small-total steps in one maximal estimate.

Here are proofs and the limiting covariance traces. Let \(V_i\) be viable ticket counts by class, \(V=\sum V_i\), Y the number seated and \(P_0=\mathbb E V/K\). Assignment of old marks is a uniform permutation including blanks. One class sees a hypergeometric number of usable marks followed by bounded independent draws. Thus \(V_i-\mathbb E V_i\) has sub-Gaussian tails at scale \(\sqrt{Kp_i}\). For V the scale is \(\sqrt K\), by exposing a permutation with transposition coupling and bounded individual draws. For different users the covariance is \(O(1/K)\) by sampling without replacement, uniformly over parts. Consequently
\[
 |\mathrm{Cov}(V_i,V)|\le C_1 Kp_i,\qquad
 \mathrm{Var}\left(\sum_i a_i V_i\right)\le C_1 K\sum_i p_i a_i^2
\]
using weighted Cauchy–Schwarz. As in the scalar proof the mean of \(Y/K\) differs from f by \(O(1/K)\) and its tails have scale \(1/\sqrt K\), uniformly. V and Y thus exceed fixed positive multiples of K except with exponentially small probability.

Given viable counts and Y, winners are a uniform sample from the V tickets. The conditional center of the share is \(V_i/V\), and the sampling error has sub-Gaussian tails at scale \(\sqrt{p_i/K}\) on these good totals by exposing inclusion of the \(V_i\le2Kp_i\) tickets in the sample. For the ratio \(V_i/V\), the same tail follows from concentration of \(V_i\) and V and \(\bar p_i\le C_1p_i\). The bias bound follows by expanding the reciprocal about \(\mathbb E V\), using the covariance bound and \(V_i\le2Kp_i\) for the quadratic remainder. Integrating the tails and summing with Cauchy–Schwarz proves the norm bounds since \(h\le K\). For projections on \(\ell\) apply the ticket variance bound to weights \(\ell_i-\ell^\top\bar p\) and divide by the lower bound on V squared. The conditional sampling variance is bounded by a constant times \(\sum p_i\ell_i^2/K\). This proves (4).

When \(n,v\to\theta\) and \(\max_i p_i+\max_i w_i\to0\),
\[
 K\mathbb E\|\xi\|^2\to\Omega,\qquad
 K\mathrm{Var}(Y/K)\to U.                                         \tag{5}
\]
Indeed each class has single-user ticket variance tending uniformly to \(V_0\). Within-class covariance corrections to \(\sum\mathrm{Var}(V_i)/K\) have size at most \(C_1\sum p_i^2=o(1)\). In
\((V_i/V-\bar p_i)_i\), subtracting \(\bar p(V-\mathbb E V)\) from the centered vector of counts before division has negligible effect on this limit since \(\|\bar p\|\to0\). Replacing V in the denominator by its mean is justified by fourth moments and concentration. This gives the first term of \(\Omega\). The conditional trace added by winner sampling is
\[
              \frac{V-Y}{(V-1)Y}\left(1-\sum_i (V_i/V)^2\right)
\]
for good totals. Since \(\max V_i\le2K\max p_i\), this gives the second term after multiplication by K. For total density noise the covariance correction between **all** distinct users still matters. In the covariance formula of H4b the fraction of previous marks readable by either one or by both users tends uniformly to one among occupied previous sites, since at most two parts are excluded. This gives the scalar correction \(-B_*^2\theta^3(1-\theta)\) in \(\mathrm{Var}(V)/K\). The occupancy calculation then gives U. All these limits hold uniformly on shrinking neighborhoods. In particular the variance of total activity is bounded below by a positive constant divided by K in a sufficiently small fixed neighborhood of such states.

## Accumulation in the part shares

Fix a finite scaled time horizon. Work until either density leaves a small fixed interval about \(\theta\). Put \(M_i=\|p_i-u\|^2\) with i now a date, \(z_i=p_i-u\), and use a provisional stop at the first \(M_i>B\epsilon^2\) for a large fixed B. Initially \(M_{-1},M_0=O(1/K)\). All estimates through a stop include the update producing the crossing.

### Case \(h\epsilon\to\gamma>0\), including infinity

Here \(1/h=O(\epsilon)\) and \(\max p_i=O_B(\epsilon)\) before stopping. On this interval
\[
                  \sup_i\|z_i\|_\infty=o_p(\epsilon).              \tag{6}
\]
To see this, replace \(\xi\) by zero on the exponentially rare small-total events above. The resulting coordinate errors, after subtraction of their conditional means, have conditional sub-Gaussian bounds at scale \(O_B(\sqrt{\epsilon/K})\) by (4). This follows by integrating the two-sided tail to bound the centered exponential moment, or symmetrizing with an independent copy conditional on the past. Stopped cumulative errors of any coordinate over \(O(1/\epsilon)\) dates have tails at scale \(O_B(K^{-1/2})\), by multiplying the conditional moment bounds. A union bound over all dates and coordinates gives \(O_p(\sqrt{\log K/K})\) uniformly. Cumulative conditional means are \(O_B(1/K)\) by (4). In (3) each coordinate drift has magnitude at most \(C_B\epsilon\|y\|_\infty\). Sum the recursion and use the discrete Gronwall bound on \(O(1/\epsilon)\) steps, starting from \(O(1/K)\) in each coordinate. Removal of the truncation costs vanishing probability. This proves (6).

Write the deterministic innovation of z as \(D_i=-\delta_i J_{p_i} z_{i-1}\). It is \(O_B(\epsilon^2)\) in norm. Also \(\sup_i\|z_i-z_{i-1}\|=o_p(\epsilon)\) by the fourth moment in (4) and a union bound. Consequently,
\[
 \begin{split}
 z_i^\top J_{p_i}z_{i-1}
   &=h^{-1}z_i^\top z_{i-1}+
       \sum_j z_{ij}^2 z_{i-1,j}-M_i z_i^\top z_{i-1}\\
   &= h^{-1} M_i+o_p(\epsilon^3).
 \end{split}
\]
The cubic term uses (6), not just the norm bound. Conditional means of the squared norm increments are therefore
\[
 \mathbb E_i(M_{i+1}-M_i)=
   -2\delta_i M_i/h+\mathbb E_i\|\xi_{i+1}\|^2+o_p(\epsilon^3),        \tag{7}
\]
uniformly. The omitted terms include \(\|D_i\|^2\) and the cross product with the conditional bias of \(\xi\), bounded by (4). The conditional variance is \(O_B(\epsilon^6)\) by the projection and fourth moment bounds applied to \(z_i+D_i\). Hence the accumulated centered noise is \(o_p(\epsilon^2)\) uniformly by the martingale maximal inequality. Dropping the negative term in (7) and using (4), the probability of hitting the provisional stop before the density or time stop tends to zero for B sufficiently large depending on the horizon. On compact intervals of the scaled density both densities tend uniformly to \(\theta\), as detailed below. There (5) and (7) give the Euler integral equation in time \(s=i\epsilon/D\) for
\[
            m'=D\Omega-2Dc\,m/\gamma,\qquad m(0)=0 .
\]
With \(1/\infty=0\), this proves convergence in probability of \(M_i/\epsilon^2\) to (1) uniformly through such stops, and also of \(z_i^\top z_{i-1}/\epsilon^2\) to the same function.

### Case \(h\epsilon\to0\)

For fixed B, uniformly before the provisional stop, \(\max_j|p_j-1/h|\le\sqrt B\epsilon=o(1/h)\). In particular \(J_p\) is bounded above and below by positive constant multiples of \(1/h\) on contrasts, since \(z z^\top\) has norm \(M=o(1/h)\) there after projecting the output to contrasts. The constants can be made independent of B by taking K sufficiently large after fixing B. Also \(\delta_i\) is bounded above and away from zero. The same squared norm expansion, now using Young's inequality for the difference \(z_i-z_{i-1}\), yields
\[
 \mathbb E_i(M_{i+1}-M_i)
 \le -c_2 M_i/h + C_2\|z_i-z_{i-1}\|^2/h
                       + C_2 M_{i-1}/h^2+C_2/K .                    \tag{8}
\]
In detail, pair \(z_i\) first with \(-\delta_i J_{p_i}z_i\) and bound the difference using the operator norm. The squared drift is at most \(C_2 M_{i-1}/h^2\) and noise and bias cost \(O(1/K)\). For \(i\ge1\) use
\[
       \|z_i-z_{i-1}\|^2\le C_2 M_{i-2}/h^2+2\|\xi_i\|^2 .
\]
Sum (8) to the stopped duration \(\tau\). Lagged sums of M are bounded by the current sum plus the two initial values. For \(\xi_i\) bound the expectation with indicator \(i<\tau\) by using \(i-1<\tau\) first. Since \(h\to\infty\) the lagged terms are absorbed. Thus
\[
         \mathbb E M_\tau+(c_2/2h)\mathbb E\sum_{i<\tau}M_i
                \le C_3\epsilon^2 .
\]
The provisional stop costs at most \(C_3/B\) in probability. Sending K to infinity first and B to infinity next gives \(\sup_i M_i=O_p(\epsilon^2)\) and \(\sum_{i<\tau}|z_i^\top z_{i-1}|=o_p(\epsilon)\) without that stop (using \(h\epsilon\to0\)). This integrated estimate suffices for the density limit. No uniform pointwise convergence of the scaled squared norm is needed in this case.

## From density to stopping times

Write \(Z_i\) for the scalar slow projection of the two densities in H4 (2), and \(d_i=n_i-n_{i-1}\). The one-step mean uses the actual coefficient
\[
                   b_K e_i=B_K-b_K z_i^\top z_{i-1},\qquad
                   B_K=b_K\rho .
\]
On any fixed scaled horizon within the density neighborhood the extra term is \(O_p(\epsilon^2)\) uniformly by the preceding bounds. Use provisional deterministic cutoffs for that term when localizing. Through compact intervals of \(X_i=Z_i/(L\epsilon)\), the fast variable \(d_i\) contracts with factor \(-\beta\) and forcing \(O_B(\epsilon^2)+O_p(\sqrt{\log K/K})\) uniformly, by (6) of [H4](saddle.md). This keeps the two densities within \(O(\epsilon)\) of tangency up to those stops, and after \(O(\log K)\) transient updates makes \(d_i=o_p(\epsilon)\). The estimates can be localized by stopping also on violation of this bound. The initial transient changes the scaled projection by \(o_p(1)\). None of the squared norm bounds required this fast estimate in advance.

The new projected drift in unscaled density units is \(-\alpha b_K z_i^\top z_{i-1}\) in addition to H4 (6), up to uniformly negligible errors in the sum divided by \(\epsilon\). For positive \(\gamma\) the Riemann sum gives the extra term in (2), and for zero \(\gamma\) the integrated bound following (8) makes it vanish. Conditional density variance has the same limit by (5), and centered tails are sub-Gaussian at scale \(K^{-1/2}\). Thus the localized, extended martingale and integral equation proof of H4 gives (2) through compact exits. This step needs no independence between density and share noise, since the extra term converges in probability to a deterministic function.

The solution exits at the lower end in finite time almost surely by comparison with the homogeneous diffusion up to compact stops. Its positive excursions on each compact time interval are bounded above by the same comparison. After reaching a large negative scaled level, the drift is at most \(-X^2/2\) there and below for sufficiently large magnitude. The [dyadic descent argument](saddle.md) applies with the same probability bounds. In the count chain, fix a finite scaled horizon first, then a high-probability bound B for the forced term. Beyond a sufficiently large negative level in scaled coordinates, this \(O_B(\epsilon^2)\) drift perturbation is dominated by the quadratic term. In the successive intervals of unscaled size \(u\ge A L\epsilon\), the typical fast-variable bound is \(O_B(u^2+\sqrt{\log K/K})\), and the probability of a martingale deviation exceeding a fixed fraction of u in \(O(1/u)\) steps is \(O(1/(K u^3))\). Summing over doublings gives \(O(A^{-3})\) and additional scaled time \(O(1/A)\). Choose A after B and send the time horizon to infinity last. Once below tangency by a fixed amount, comparison with all marks readable bounds the deterministic density from above by the scalar map at \(b_K\to B_*\), regardless of shares. A fixed number of steps takes the pair to a small rectangle with high probability. The stopped small-count upper bound in H4c gives extinction in \(O_p(\log K)\) more steps. Choose the fixed drop small compared to the chosen low crossing. Both scaled durations therefore converge in law as claimed.

## Uniform control of long residence and moments

We give details because a distributional limit need not control a mean, as [H4c](moving-gap.md) illustrates. The goal is a fixed positive probability of extinction within \(O(1/\epsilon)\) steps **from every initial pair**, uniformly in h along the specified sequence. The fixed-h proof by compactness over share vectors does not directly apply when their dimension grows.

**An upper comparison independent of the parts.** Choose a sufficiently small fixed \(\zeta>0\). The deterministic density at any step is at most the scalar map at \(b_K\to B_*\). From the maximal pair (1,1), the limiting scalar evolution tends to \(\theta\). A fixed number of updates with concentration thus gives two consecutive densities below \(\theta+\zeta\) with probability tending to one uniformly in the initial state. If either of this pair is already below \(\theta-4\zeta\), or on a subsequent first lower exit from the band \([\theta-4\zeta,\theta+\zeta]\), there is a uniform downward comparison. For a lower current density the next one is at most \(\theta-(4-5\beta)\zeta+O(\zeta^2)+o_p(1)<\theta-\zeta\), by the upper comparison and \(\beta<1/2\). If just the older density is below the band after the initial fixed steps, a high current density might lift the next one. To avoid this case, first bound both densities by \(\theta+\zeta'\) for \(\zeta'>0\) arbitrarily small compared with \(\beta\zeta\). Then a previous density below \(\theta-4\zeta\) also makes the next two densities strictly below \(\theta\) by fixed margins, by the same expansion at \(\theta\) with positive \(\beta\). Equivalently, in the initial comparison obtain *three* successive upper bounds and if an older low value occurs use the preceding upper bound and the lower-current case. Once two densities are strictly below tangency by fixed margins, the preceding small-count argument gives rapid extinction. The upper corner \((\theta+\zeta,\theta+\zeta)\) maps strictly down in its first coordinate, so upper exit from the band is negligible over any fixed multiple of \(1/\epsilon\) steps.

**Share bounds on trajectories staying in the band.** It suffices to consider original-law paths with all density innovations from the deterministic map below \(\zeta\) in magnitude, and \(\|\xi_i\|\le\epsilon\) in the band. The complementary probability over the required interval tends to zero, by the tails and the fourth-moment bound in (4) with a union bound \(O(\epsilon^{-1}K^{-2}\epsilon^{-4})=O(\epsilon)\). Whenever the density after an update also belongs to the band,
\[
             p_i^\top p_{i-1}\le C_4\zeta .
\]
Indeed the all-readable comparison is at most \(\theta+O(\zeta)\) and the derivative of f with respect to e is bounded below by a fixed positive number on the whole range of e in the band. The deterministic new shares are between fixed positive multiples of the old ones, componentwise by (3) and \(a>0\). Since \(p_i=\bar p_i+\xi_i\) with \(\bar p_i\) proportional componentwise to \(p_{i-1}\) up to these factors, the overlap bound implies \(\|p_{i-1}\|^2\le C_5\zeta\). The upper multiple propagates this bound two more steps, with changed fixed constants. Thus after a fixed number of updates in the band the last three squared norms are \(O(\zeta)\) until exit, using only past and present information. In particular \(\max_j p_{ij}\le C_6\sqrt\zeta\). All constants here can be chosen independent of small \(\zeta\) and large K.

By (3) the actual share displacement consequently satisfies
\[
 \|p_i-p_{i-1}\|^2\le C_7\zeta M_{i-2}+2\epsilon^2 .
\]
Subtract the uniform vector at both dates. Polarization gives
\[
            z_i^\top z_{i-1}\ge
       (M_i+M_{i-1}-C_7\zeta M_{i-2}-2\epsilon^2)/2.                \tag{9}
\]
It also has absolute value at most \(C_8\zeta\). Stop when the band is left, a required past bound fails, or at the time cap. The extra stopping conditions have vanishing original probability before a genuine band exit.

**Negative drift with a two-step correction.** Use the density polynomial Y from [H4b (6)](critical-graphs.md), where its quadratic term in the fast density difference is chosen to give strictly negative definite quadratic drift. Write Y here as \(Y_i\), distinguishing it from the earlier one-step winner count. At uniform exposure its conditional drift is at most \(C_9\epsilon^2-c_3(Z_i^2+d_i^2)\). Changing exposure to the actual value contributes
\[
          -a_i z_i^\top z_{i-1}+O(1/K),\qquad
          \tfrac12\alpha B_*\le a_i\le2\alpha B_* ,
\]
by the mean value theorem, \(|z_i^\top z_{i-1}|=O(\zeta)\), and continuity of the density derivative of the polynomial. The mean map error costs \(O(1/K)\) by smoothness and concentration. By (9), choose a small fixed \(b_0>0\), for example \(\alpha B_*/8\), then \(\zeta\) sufficiently small. For
\[
                      U_i^*=Y_i+b_0 M_{i-2}
\]
the change of the added term absorbs the positive coefficient on \(M_{i-2}\), using only part of the negative term on \(M_{i-1}\). Before stopping this gives
\[
 E_i\Delta U^*\le C_{10}\epsilon^2-c_4
     (Z_i^2+d_i^2+M_i+M_{i-1}+M_{i-2})
            \le C_{10}\epsilon^2-c_5 (U_i^*)^2 .
\]
The added term's increment is predictable. Conditional variance of \(\Delta U^*\) is between fixed positive multiples of \(\epsilon^3\) by (5) and the nonvanishing derivative with respect to the new density. The centered increment has uniform sub-Gaussian tails at scale \(\epsilon^{3/2}\). Also \(|U_i^*|\le C_{11}\zeta\).

The [tilt and bounded arctangent argument of H4b](critical-graphs.md) now applies with this single potential. It needs only the **upper** mean bound. In summary, tilt by the exponential of minus a fixed large multiple of the centered increment divided by \(\epsilon\), normalized conditionally. Its conditional second moment is \(\le\exp(C\epsilon)\). Under the tilt the drift is at most \(-A\epsilon^2-c_5(U_i^*)^2\) for arbitrarily large fixed A and the centered conditional variance is \(O(\epsilon^3)\) with a constant independent of fixed A for K large. Replace the drift by this upper bound in the increasing function \(\epsilon^{-1}\arctan(U^*/\epsilon)\). Taylor's estimate in H4b gives a negative constant drift for this bounded potential when A is large. Summation up to a sufficiently large fixed multiple of \(1/\epsilon\) forces a positive probability of stopping early. The second moment of the product likelihood is bounded on that time interval. Cauchy–Schwarz transfers a positive lower bound to the original law. All spurious exits have vanishing original probability. Early exits during the fixed preliminary steps are already covered by the downward comparison. We have proved the required uniform block bound. Restarting at successive blocks gives geometric tails in scaled time and hence convergence of all positive moments in the claim.
