# Two logarithmic contributions to the mean lifetime

[Leading limit and notation](saddle.md) · [Question](../../research/design/H-second.md) · [Delivery coefficients](traffic.md)

The leading term takes order \(K^{1/3}\) steps, but a difference of order \(\log K\) can matter at finite K. This note derives an additive bounded-error expansion for the homogeneous model. It concerns **expectations**. The sampling variation of a single passage remains of order \(K^{1/3}\).

## Result

Use all hypotheses of [the leading limit](saddle.md) with the strengthened tuning
\[
 B_K=B_*+\lambda L\epsilon^2/(D\alpha)+O(\epsilon^3),\qquad
 \epsilon=K^{-1/3}.                                                  \tag{1}
\]
Write \(z,d\) for the slow projection and current-minus-previous difference in that note. At \(B_*\), expand the deterministic change of z as
\[
 f(z,d)=-\kappa z^2+c z d+e d^2+t z^3+
             O(|z|^4+|z|^2 |d|+|z|d^2+|d|^3).
\]
Let
\[
 \gamma=t-\kappa c,\qquad C_{\rm start}=(1-\gamma/\kappa^2)/3,\qquad
 C_{\rm end}=1/|\log a|.
\]
Here are the means in **unscaled updates**.
\[
\begin{array}{ll}
 E T_K=D K^{1/3} M(\lambda)+C_{\rm end}\log K+O(1),
   &\text{fixed starting densities above }\theta,\\[2mm]
 E T_K=D K^{1/3} m_\lambda(u)+(C_{\rm start}+C_{\rm end})\log K+O(1),
   &z_0=L\epsilon u+O(\epsilon^2),\quad d_0=O(\epsilon).
\end{array}                                                         \tag{2}
\]
The first line allows any two initial densities bounded a fixed distance above \(\theta\). In the second, u is fixed and \(m_\lambda(u)\) is the mean diffusion time from u to \(-\infty\). For the first time the current density is at or below any **fixed** \(\ell\in(0,\theta)\), remove the term \(C_{\rm end}\log K\) in each line. For both preparations the remaining time from that crossing to extinction differs from \(C_{\rm end}\log K\) by a bounded amount in mean absolute deviation. No such additive bound for the first time hitting exactly \(\theta\) from above is claimed. A discrete overshoot there can matter.

The constants hidden by \(O(1)\) need not be small, or independent of the fixed parameters, starting point or chosen \(\ell\). In particular (2) does not justify dropping the nonlogarithmic terms in a regression through the origin. We give a proof below for this model. This is a model-specific calculation. No claim of priority for logarithmic passage corrections or for noisy saddle-node scaling is made.

## Coefficients

At pre-update state \(v=n_t\), \(w=n_{t-1}\),
\[
 v=\theta+z+\frac{\beta}{1+\beta}d,\qquad
 w=\theta+z-\frac{1}{1+\beta}d.
\]
In the viable load \(v(a+B_* w)\), the coefficients of z, d and zd are respectively
\(l=a+2B_*\theta,\ j=[\beta(a+B_*\theta)-B_*\theta]/(1+\beta)\) and
\(k=B_*(\beta-1)/(1+\beta)\). Thus
\[
 c=\frac{S'k+S''lj}{1+\beta},\quad
 e=\frac{-S'B_*\beta/(1+\beta)^2+S''j^2/2}{1+\beta},\quad
 t=\frac{S''lB_*+S'''l^3/6}{1+\beta}.
\]
Use the adjusted coordinate
\[
 y=z+\frac{c}{1+\beta}z d+\frac{e}{1-\beta^2}d^2.                    \tag{3}
\]
At criticality \(z'=z+f,\ d'=-\beta d+(1+\beta)f\). Substituting in (3) cancels the two quadratic terms involving d. It adds \(-c\kappa z^3\) to the pure cubic term. Replacing z by y in the quadratic and cubic terms affects only higher or mixed orders. Omitting the adjustment can leave a transverse random contribution too large for a bounded-error estimate by absolute summation.

## Moment estimates used in the proof

All constants may depend on fixed model parameters. For the density innovation in one step we use the uniform sub-Gaussian tail and \(O(1/K)\) conditional mean error from the leading proof. Near the saddle we also need a variance estimate with error \(O(K^{-3/2})\) about the smooth leading coefficient divided by K, and a **signed** centered third moment of order \(O(K^{-2})\).

To see the third moment bound, generate four random counts successively. Normalize each by K.

1. Draw the overlap of users and old marks without replacement. For three distinct sampled indicators, the joint success probabilities on j designated indices are \((K w)_{\underline j}/K_{\underline j}\) for \(j=1,2,3\), using falling factorials. They equal \(w^j-\binom j2 w^{j-1}(1-w)/K+O(K^{-2})\), uniformly. The centered three-way product has expectation \(O(K^{-2})\) by cancellation, the two-way product \(O(K^{-1})\). Repeated indices add only \(O(K^{-2})\) to the normalized third moment after summing, since a squared centered indicator is affine in the indicator.
2. Given overlap, add the viable ticket counts from independent bounded trials. Its conditional mean is affine in overlap and its conditional variance is affine divided by K. The normalized third central moment is \(O(K^{-2})\) by independence.
3. Given \(K P\) viable tickets draw first coverage.
4. Given that coverage f draw the increment in coverage of the remaining \(K(1-f)\) positions by the \(K(P-f)\) first failures, each trying with probability \(\eta\).

For steps 3 and 4 the probability that j specified eligible sites are empty is \((1-j h/K)^{Kp}\), with \(h=1,p=P\) or \(h=\eta,p=P-f\). For j at most three it equals
\[
 e^{-jhp}\{1-j^2 h^2p/(2K)+O(K^{-2})\}.
\]
The same cancellation for three distinct sites follows since the alternating third difference annihilates a quadratic in j. Centering uses the exact marginal. The repeated-index argument again applies. At each stage the mean, variance times K and their needed derivatives in the preceding normalized counts are uniformly bounded, from the displayed formulas and the explicit one- and two-site expressions. The variance times K differs from its smooth limit by \(O(1/K)\).

Here is why these conditional statements suffice. At a given starting pair, append each count to the vector of previous counts, centering all coordinates at their expectations. Its conditional mean minus its unconditional mean is a linear combination of the earlier centered coordinates plus a centered remainder of \(L^p\) norm \(O(1/K)\) for every fixed finite p, by smoothness and the concentration bounds. In an expected product of three centered coordinates the new centered innovation occurring once gives zero. Two occurrences paired with any centered previous or conditional-mean term cost \(O(K^{-2})\), by the Lipschitz bound \(O(1/K)\) on conditional variance and Cauchy–Schwarz. Three occurrences are covered by the preceding calculations. Terms with a remainder cost \(O(K^{-2})\) by Hölder. Induction gives the same third-moment order for every linear combination, including the sum of the two coverages. Linearizing conditional means in the identical way yields the smooth variance coefficient of the leading proof with error \(O(K^{-3/2})\) by Cauchy–Schwarz. The same estimates apply to the smooth transformation (3), with the standard derivative factors in the leading variance.

## Stopped step in the narrow region

Fix a sufficiently small constant \(\delta>0\) and work while \(|z|\le 3\delta\) and
\[
                   |d|\le C_0(z^2+\epsilon).                          \tag{4}
\]
This wider bound than in the leading proof propagates by exactly the same contraction argument if the innovation never exceeds \(\epsilon\). For a start within the window take \(C_0\) large enough for that initial pair. The chance of a violation on a polynomial time interval is smaller than every inverse power of K, since \(K\epsilon^2=1/\epsilon\). In this region \(r=\epsilon+|y|\) is comparable to \(\epsilon+|z|\), and \(d=O(y^2+\epsilon)\).

Write \(h=\Delta y\), with conditional expectation \(\mu\), and put \(\mu_0=\lambda L\epsilon^2/D-\kappa y^2\). The moment bounds, (1) and (3) give
\[
 \begin{split}
 \mu&=\mu_0+\gamma y^3+O((\epsilon+y^2)r^2),\\
 \mathrm{Var}(h)&=\sigma^2\epsilon^3+O(\epsilon^3 r),\\
 E[(h-\mu)^3]&=O(\epsilon^6),\qquad E[(h-\mu)^4]=O(\epsilon^6).
 \end{split}                                                        \tag{5}
\]
For example, the mixed cubic terms are bounded by \(C r^2(y^2+\epsilon)\) from (4). The change in the parameter perturbation across the region is \(O(\epsilon^2 r)\), and all \(O(1/K)\) mean errors fit the same remainder. The variance at the origin uses derivative \(1/(1+\beta)\) with respect to the new density. Centered h has the same type of concentration as that density because (3) has bounded derivatives on the range of possible counts. Consequently \(|h|>r/2\) has probability \(O(\exp(-c/\epsilon))\), after taking \(\delta\) sufficiently small.

## A potential whose total error is bounded

Define
\[
 H(y)=\frac{D}{\epsilon}m_\lambda(y/(L\epsilon)),\quad
 J(y)=\log(y^2+\epsilon^2),\quad
 P(y)=H(y)+\frac{\gamma/\kappa-\kappa}{2\kappa}J(y).
\]
The diffusion equation gives
\(H'\mu_0+H''\sigma^2\epsilon^3/2=-1\) exactly. For \(1\le j\le4\),
\[
 |H^{(j)}(y)|\le C r^{-1-j},\qquad |J^{(j)}(y)|\le C r^{-j}.
\]
For \(|y|\ge\epsilon\),
\[
 H'(y)=\frac{1}{\kappa y^2}+O(\epsilon^2/|y|^4),\qquad
 H''(y)=-\frac{2}{\kappa y^3}+O(\epsilon^2/|y|^5).
\]
Indeed \(m_\lambda'(x)=2\int_0^\infty \exp[-2h(x^2+x h+h^2/3-\lambda)]dh\). Set \(h=v/x^2\) for large \(|x|\). The remaining integral and three derivatives with respect to \(1/x\) are bounded by integrable polynomial times exponential envelopes, since \(x^2+x h+h^2/3\ge x^2/4\). The integral including the factor 2 has leading value 1 and no first-order term in \(1/x\). Compact x values follow by smoothness.

Taylor expansion with (5) now gives
\[
 E\Delta H=-1+(\gamma/\kappa-\kappa)y+O(\epsilon+y^2),\qquad
 E\Delta J=-2\kappa y+O(\epsilon+y^2).                                \tag{6}
\]
In detail, the two linear errors in the first equation are \(H'\gamma y^3\) and \(H''\kappa^2 y^4/2\), the latter from the square of the deterministic step. The asymptotic derivatives above suffice when \(|y|\ge\epsilon\), and both terms are \(O(\epsilon)\) otherwise. Replacing \(\mu^2\) by \(\kappa^2 y^4\) costs \(O((\epsilon^2 r^2+r^5)/r^3)\). The variance error costs \(O(\epsilon^3/r^2)\). The signed third and fourth remainder terms are bounded by constants times
\[
 (r^6+\epsilon^3 r^2+\epsilon^6)/r^4,\qquad
 (r^8+\epsilon^6)/r^5
\]
respectively. Each is \(O(\epsilon+y^2)\). Taylor remainders on \(|h|>r/2\) are negligible by the exponential bound and polynomial bounds on the functions and derivatives. For J the first derivative times \(-\kappa y^2\) gives the leading term and the entire second-order remainder is \(O((r^4+\epsilon^3)/r^2)\). This proves
\[
                    E\Delta P=-1+O(\epsilon+y^2).                     \tag{7}
\]

Start at the fixed entry date of the leading proof for a high equal preparation, or immediately for a window preparation. Stop at the first crossing of \(z\le-\delta\), an upper exit \(z>3\delta\), a failure of (4), extinction, or K steps, whichever comes first. Let \(\tau\) be this stopped duration (set it to zero if the starting bounds fail). It has expectation \(O(1/\epsilon)\) by the leading result. Apart from an event smaller than any inverse power of K, the stopping reason is the lower crossing. The fixed-time entry has exponential concentration within the chosen bounds, (4) propagates and the time cap is negligible by the uniform geometric bound of the leading proof. On the event that every innovation is at most \(\epsilon\) the drift dominates this increment for \(\delta\le z\le 3\delta\) and no single upward step from below \(\delta\) can reach \(3\delta\). Extinction cannot precede the lower crossing on this event for small \(\delta\). At the crossing both densities lie in a fixed compact subinterval of \((0,\theta)\) and \(-2\delta\le y\le-\delta/2\).

By (5), \(E\Delta y\le C\epsilon^2-c y^2\) in the stopped region. Summing this inequality and using bounded y gives \(E\sum_{j<\tau} y_j^2=O(1)\). Thus the total expected error in (7) is bounded. At the lower crossing \(P=O(1)\), using the integrable tails of \(m_\lambda'\). On exceptional stops even \(O(1/\epsilon)\) times their probabilities is negligible. Telescoping (7) gives
\[
 E\tau=E P(y_{\rm entry})+O(1).
\]
For high starts the potential at entry is \(D M(\lambda)/\epsilon+O(1)\). For the second preparation \(y_{\rm entry}=L\epsilon u+O(\epsilon^2)\), so \(H=Dm_\lambda(u)/\epsilon+O(1)\) and \(J=2\log\epsilon+O(1)\). This yields the starting logarithm in (2).

Choose \(\delta\) also small relative to \(\theta-\ell\). On the same high-probability events no crossing of \(\ell\) occurs up to the lower exit. Afterwards both the crossing of \(\ell\) and entry into an arbitrarily small fixed rectangle of two positive densities take at most a fixed number of steps, with exponentially small exception. This follows from comparison by constant pairs at the ends of the compact interval, positivity of each finite deterministic iterate and finite-step concentration. Take the rectangle entirely below \(\ell\), bounded away from zero, with its upper end as small as needed next. Exceptional times contribute \(o(1)\) in expectation by Cauchy–Schwarz and the uniform second moment bound. This proves the fixed-lower-level result for equal high starts and for window starts. We return to mixed high starts below.

## The last users

Take a small \(c>0\) such that \(a+B_K c\le\rho<\sqrt a\) uniformly, possible since \(0<a<1\). Start with both densities at most c and the current one at least a fixed \(c_1>0\). Let X be the current count and Y the next. In this region
\[
 a X-C X^2/K\ \le E[Y\mid\mathcal F_t]\le (a+B_K N_{t-1}/K)X,\qquad
 \mathrm{Var}(Y\mid\mathcal F_t)\le C X .                              \tag{8}
\]
The upper mean bound is the expected number of viable tickets and the lower uses blank tickets and at most \(\binom{2X}2/K\) expected coincident pairs on the first pass. The variance estimate follows by the same stage decomposition as above with at most X overlap draws, X independent bounded ticket counts and \(2X\) visits per pass. The conditional mean number occupied after each pass has a uniformly bounded Lipschitz constant in the input counts, from \(1-(1-h/K)^j\) and at most K eligible positions. Conditional variance at each pass is \(O(X)\) by bounded differences. Reduce c if needed so the lower mean bound is at least \(a X/2\).

At each step in the rectangle the chance of escaping above c is exponentially small in K by concentration and the upper mean in (8). Up to time K the union bound applies. Beyond that time the geometric tail from the leading proof applies. Thus the probability of escape before extinction is smaller than any inverse power of K. In mean and mean absolute deviation, stopping at escape costs \(o(1)\) by the uniform second moment bound.

**Upper tail.** Kill on escape and write \(u_j\) for the remaining density, with zero after killing or extinction. Then \(E u_j\le c\rho^j\) and
\[
 E u_{j+1}^2\le\rho^2 E u_j^2+C E u_j/K,\qquad
 E u_j^2\le C(\rho^{2j}+\rho^j/K).
\]
By (8), \(E u_{j+1}\le a E u_j+B_K E(u_j u_{j-1})\). Use the second-moment bound and \(2u_j u_{j-1}\le u_j^2+u_{j-1}^2\). Iterating, with \(\rho^2<a<\rho\), gives
\[
                         E u_j\le C(a^j+\rho^j/K).
\]
For \(J_K=\log K/|\log a|\), the positive part of the duration in excess of \(J_K\) has bounded expectation by summing \(K E u_j\) from \(\lfloor J_K\rfloor\).

**Lower mean.** A positive constant offset R in \(\log(X+R)\) controls small counts. Write \(\mu=E[Y\mid\mathcal F_t]\). For some \(b_0,c_0>0\), \(\Pr(Y<b_0 X\mid\mathcal F_t)\le C e^{-c_0 X}\) uniformly. Indeed the first coverage alone from independent blank tickets has mean at least \(aX-C X^2/K\) and a bounded-difference tail in X independent user draws including their first visits. The full process dominates this coverage. It follows that for **all** \(R\ge1\),
\[
 E\left[\frac{(Y-\mu)^2}{Y+R}\ \middle|\ \mathcal F_t\right]\le C_8
\]
by (8) on \(Y\ge b_0 X\), and \(O(X^2 e^{-c_0 X})\) on its complement. Use \(\log u\ge1-1/u\) with \(u=(Y+R)/(\mu+R)\), expand the reciprocal once and take expectations. A second use of the inequality comparing \(\mu+R\) with \(a(X+R)\) gives
\[
 E[\log(Y+R)-\log(X+R)\mid\mathcal F_t]\ge
 \log a+\frac{(1-a)R-C X^2/K-C_8}{\mu+R}\ \ge\ \log a-C_9 X/K
\]
with R fixed sufficiently large. Stop at extinction or escape, retaining the actual final count. The expected sum of \(X/K\) before stopping is bounded by \(c/(1-\rho)\), and the terminal expected logarithm is \(\log R+o(1)\). The initial logarithm is \(\log K+O(1)\), giving a mean duration at least \(J_K-O(1)\). Together with the upper tail this gives \(E|T_{\rm low}-J_K|=O(1)\) uniformly over the stated low starts.

**Finishing the comparison for mixed high starts.** For any fixed \(\ell\in(0,\theta)\), let \(T_\ell\) be the first time \(n_t\le\ell\). The ordering proved in the leading note applies separately to \(T_\ell\) and to \(T_K\). This gives the two mean expansions by squeezing, since both hold for constant pairs. Choose a smaller fixed \(b_1<\ell\) with \(b_1<c/4\). Then \(E(T_{b_1}-T_\ell)=O(1)\), by subtraction and ordering of the levels. At the first \(b_1\)-crossing the current density is at least \(S(a b_1)/2\) except with negligible probability, by one-step concentration on a polynomial time interval and the global time tail. The following pair lies in the small rectangle with current density bounded below by a positive constant except with negligible probability, since \(a+B_K<2\). Apply the absolute deviation bound there and add the bounded expected intervening time. This proves the last assertion for all the starts, and completes (2).

The two logarithms have different origins. A change to the initial projection changes the first. A change to the final observable changes the second. Resolving one by changing the observation protocol gives no reason to omit the other.
