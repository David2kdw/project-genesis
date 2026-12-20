# Why an aggregate record hides the access rule for different lengths of time

[Statements and notation](audience.md) · [Questions before sampling](../../research/design/H-statistics.md)

This is a proposed proof for the strictly interior fixed-parameter regimes in H2. There are two different approximations. The logarithmic window allows an error of smaller order than the leading Gaussian noise per step. At the linear window even a small systematic shift accumulates. For that regime we compare to a tilt of the **exact** neutral experiment and check the first local correction. We use total variation \(\|P-Q\|_{\rm TV}=\sup_B|P(B)-Q(B)|\). The power calculation concerns simple equal-prior hypotheses. Superscripts on observations A and B have the meanings in the statements.

## 1. Conditional estimates

Work on a fixed small neighborhood of \(n=m=N,\ y=w=0\). Each current label, old label, and empty category has strictly positive fraction bounded away from zero. Ticket probabilities for 0, 1, 2 are all bounded below for blanks and visible marks, using \(0<g<1,\ q<p<1,\ q<x<1,\ R>0\). These properties hold even for an extreme filter with some erasure probabilities zero or one.

### Concentration

Every count at one update minus its deterministic conditional prediction in count units has tails bounded by \(C\exp(-c t^2)\) at deviations \(t\sqrt K\), uniformly in the neighborhood. Constants may differ between occurrences. To see this, expose the random old mark permutation one position at a time. Swapping two assigned categories changes a conditional expected ticket count by at most four. Conditional independent ticket counts are bounded by two. The martingale exponential bound for bounded differences gives the assertion for the ticket vector. At fixed load at most two, conditional first occupancy obeys the same bound by exposing each draw. The conditional second coverage exposes at most \(2K\) independent draws including the decision to retry. Its conditional mean is a smooth function of the first coverage and load to error \(O(1)\) in counts. Sampling labels of winners without replacement has the permutation bound again. Combining the estimates through smooth maps locally and using bounded support off a slightly larger neighborhood proves the assertion. In particular all fixed moments on the \(\sqrt K\) scale are bounded. The per-step deterministic predictions center to \(O(1)\) in count units by Taylor expansion. This argument gives (7) in the [statements](audience.md), using (6) and the exact ticket mean and limiting conditional variance there.

### A lattice estimate used below

Here is the local calculation for the finite-dimensional sums used in this proof. Consider independent integer vectors of fixed dimension d with a bounded number of different laws in compact smooth families, uniformly bounded exponential moments near zero, uniformly positive covariance for the sum divided by K, and a uniform lattice condition. By this condition we mean that the modulus of the product characteristic function outside any fixed neighborhood of zero in \([-\pi,\pi]^d\) is at most \(e^{-cK}\), with c depending on the neighborhood. Denote the sum by S, let \(a=(j-E S)/\sqrt K\) and \(\Sigma=\operatorname{Cov}(S)/K\). For the sums below,
\[
 K^{d/2}\Pr(S=j)
 =\varphi_\Sigma(a)\left[1+\sum_{v=1}^M K^{-v/2}P_v(a)\right]
       +O(K^{-(M+1)/2}).                                    \tag{11}
\]
The error is uniform in j for each fixed M. Coefficients are smooth functions of the component proportions and laws. \(P_1\) comes from the third cumulant divided by K applied to the cubic Hermite tensor with factor \(1/6\).

For clarity, use Fourier inversion at frequency \(t/\sqrt K\). On \(|t|\le C_M\sqrt{\log K}\), Taylor-expand the log of the centered product through degree \(M+2\), starting at \(-t^T\Sigma t/2\). The remainder is bounded by \(C K^{-(M+1)/2}|t|^{M+3}\) by the exponential moment assumption. Expand the residual exponential, keeping the powers through \(K^{-M/2}\). The integrated remainder is \(O(K^{-(M+1)/2})\), since a Gaussian bound times a fixed polynomial dominates the rescaled integrand there. Between this region and a small fixed multiple of \(\sqrt K\), positive covariance and the same log expansion to second order bound the modulus by \(e^{-c|t|^2}\). Choose \(C_M\) sufficiently large. The outer integral uses the lattice condition. Inverse transforms of monomials times the leading Gaussian give (11), including the sign convention \(H_3(x)=x^3-3x\) at variance one. Thus on any prescribed box \(|a|\le C_0\sqrt{\log K}\), M can be chosen high enough that retaining the first correction has **relative** remainder \(O((1+\log K)^c/K)\) for some finite c. Throughout the proof polylog means some fixed power of \(1+\log K\). Conditioning on a subvector being exactly at its integer mean divides two such expansions. The leading Gaussian is the conditional one with Schur-complement covariance. The first denominator correction at the mean vanishes by oddness.

The uniform hypotheses can be checked in each use as follows.

1. In the permutation experiment assign each current individual or empty position an independent old category with probabilities \(x^-_j\) and \(1-m\) for a blank. Condition on the old label totals taking their given values, exactly their means. Per position use the k indicators for the old nonempty labels and **either** the viable tickets by current label **or** the single aggregate viable count. The current labels of the K positions are given, without loss of generality in fixed order. This performs the uniform permutation. Old indicator differences span the first k coordinate lattice, and conditional 0 versus 1 ticket counts span every ticket coordinate using positive fractions of each label. Compactness and these positive masses give the uniform lattice and covariance conditions even though a single summand may have degenerate coordinates. The Schur complement is the covariance in the statements obtained by excluding replacement.
2. For first coverage at a known viable load z use K independent Poisson variables of mean z and their nonzero indicators, conditioning total proposals on their integer mean. For the second coverage use one independent Poisson variable of mean \(\eta(z-F)\) and its nonzero indicator on each of the \(K(1-F)\) still free sites. Add K independent Poisson counts of mean \([1-\eta(1-F)](z-F)\) to the first coordinate only, for attempts ignored or sent to an occupied site. Condition the total on \(K(z-F)\). This is exactly the multinomial law for that stage. For \(\eta=0\) omit this stage. Positive load and positive expected first collisions give the required interior bounds in high-probability neighborhoods. Counts 0, 1, 2 per candidate site give a full two-dimensional lattice. The variances from conditioning agree with (6).
3. Given viable label counts and the total seated count, use independent Bernoulli selection of the viable tickets with probability equal to the observed fraction seated. Condition the total selected to equal its mean. Take the total and the first k−1 selected label counts as coordinates, a full lattice with positive covariance. Since \(0<S(L)<L\), this argument is uniform locally. Linear projection gives the covariance in (4).

### Jittered observations

For an integer count add an independent uniform displacement in \([-1/2,1/2)\). This preserves all total variations between its laws by rounding. For vector counts with a designated total, first displace the total as above. Conditional on that integer total the contrast coordinates have an affine lattice of differences generated by \(E^T(e_i-e_k)\), \(1\le i<k\), where \(e_i\) is a coordinate unit vector. Add a uniform displacement on its centered fundamental parallelepiped independent of the total's displacement. This gives recoverable coordinates and the correct marginal displacement for every observed total. Use independent displacements at each new observation. The initial counts remain given.

Apply (11) on the central regions, using concentration outside. After rescaling and displacement, a conditional Gaussian approximation costs \(O({\rm polylog}(K)/\sqrt K)\) in TV. Replacing a Gaussian by cell averages has this accuracy by integration of the first derivative, since cell diameters in standardized coordinates are \(O(K^{-1/2})\). For the sequence of stages, integrate their kernels in order. Replacing a rounded argument by the displaced one changes a smooth leading mean by \(O(1/K)\) as a fraction and changes the covariance by \(O(1/K)\) in noise units. Taylor linearization of downstream means about upstream predictions costs \(O({\rm polylog}(K)/K)\) as fractions at typical fluctuations. Gaussian densities with uniformly positive covariance are locally Lipschitz in TV in the standardized mean and covariance parameters by integrating their derivatives. Each random conditional stage has nondegenerate covariance in its own independent coordinates. Consequently, after dropping intermediate variables, the law of **viable total, next active total, next label contrasts** as fractions is within \(O({\rm polylog}(K)/\sqrt K)\) in TV of a Gaussian with the nonlinear means (1)–(2) and smooth leading covariance divided by K. At exact balance and N the latter covariance in noise units is (5). It is positive definite. The approximation holds conditional on the full count state, uniformly on the chosen neighborhood.

### Why a cubic correction cancels

For a linear horizon concentrate on the aggregate viable total Z at this step. Regress the unconditioned independent sum of ticket counts in step 1 above on the centered sum of old-category indicators. Denote by R the residual centered sum. The covariance of residual and conditioning coordinates is zero, so in these transformed coordinates the leading Gaussian factors. The first conditional correction in (11), evaluated at zero centered old totals, is the cubic term from R alone. The only other possibly nonzero term has one residual coordinate and two old coordinates, yielding a linear polynomial in the standardized residual. Its coefficient is zero. Indeed the centered quadratic functions of a single categorical indicator vector are linear combinations of its centered components. All positions have the same old-category probabilities. The mixed third cumulant with one residual and two old coordinates therefore vanishes after summation by the zero regression covariance. Equivalently the conditional mean is exactly the original mean.

At exact balance and any interior n,m the regression coefficients are \(b\kappa n\) on all nonblank coordinates. Within a current active position the law of the ticket count and the nonblank indicator depends only on the mean visibility κ, by averaging that row over old labels. Empty positions contribute no tickets. Thus the residual third cumulant per site is identical for all δ. The leading variance at fixed n,m has zero first derivative in both contrasts by permutation symmetry. All coefficients are smooth. On
\[
  \sqrt K(|n-N|+|m-N|+\|y\|+\|w\|)\le C_0\sqrt{\log K},
 \qquad |X|\le C_1\sqrt{\log K},\quad X=(Z-KP_0)/\sqrt K,
\]
we obtain the conditional probability ratio
\[
 \frac{p_\delta(Z\mid n,m,y,w)}{p_0(Z\mid n,m)}
  =1+\frac{b\delta}{V\sqrt K}(\sqrt K y)\cdot(\sqrt K w)\,X
        +O({\rm polylog}(K)/K).                                \tag{12}
\]
In fact the change in the leading variance is \(O(\log K/K)\), the change in the cubic coefficient is \(O(\sqrt{\log K/K})\) before multiplication by \(K^{-1/2}\), and the displacement of the standardized mean follows from (1). The ratio in (12) concerns exact integer probabilities on the same support. The estimate is uniform for any fixed \(C_0,C_1\). This is stronger than equality of two limiting variances.

## 2. Growing contrasts and the logarithmic horizon

Take \(\delta>0\). Start at exact balance at both dates and the rounded density N specified in the statements. Let \(T\le(\log K)/(4\log r)+O(1)\), enough to cover all bounded values of (8). Use displaced count fractions with the same notation as their original versions. Consider the approximation with independent normal draws as in (5), from t to \(t+1\):
\[
 \begin{aligned}
    P_t^o &= P_t + \xi_{t+1}/\sqrt K,\\
    n_{t+1} &= S(P_t^o)+\zeta_{t+1}/\sqrt K,\\
    y_{t+1} &= c(P_t) E^T z_t+e_{t+1}/\sqrt K.
 \end{aligned}                                                  \tag{13}
\]
Here \(P_t^o\) stands for the displaced viable total divided by K and \(P_t,z_t\) denote (1) from the current state. In Gaussian approximations one can extend smooth functions arbitrarily outside a small neighborhood, with bounded derivatives. The probability of needing this extension vanishes. The same extensions can be used under both mechanisms for the observation transforms. Replacing the conditional covariance of section 1 by its value at balance costs \(O(|n-N|+|m-N|+\|y\|+\|w\|)\) in TV per step. Replacing the linear expression \(S(P_t)+s\xi_{t+1}/\sqrt K\) by \(S(P_t^o)\) in the second line has this same cost plus \(O(K^{-1/2})\), by smoothing by the independent \(\zeta\). The placement variance W is strictly positive. These statements apply conditional on the already displaced past by rounding its latent coordinates.

### Uniform errors and the growing mode

Use the linear comparison
\[
       Y_{t+1}=Y_t+C Y_{t-1}+e_{t+1},\qquad Y_{-1}=Y_0=0 .
\]
On the event all Gaussian draws through T are at most \(\log K\) in norm, whose probability tends to one, the recursion (13) satisfies
\[
\begin{aligned}
  \|y_t\| &\le C_2(\log K) r^t/\sqrt K,\\
  |n_t-N| &\le C_3\{(\log K)/\sqrt K+(\log K)^2 r^{2t}/K\},\\
  \|y_t-Y_t/\sqrt K\| &\le C_4(\log K)^2 r^{2t}/K .             \tag{14}
\end{aligned}
\]
Indeed the stable aggregate two-date linearization has summable powers. Its residual is bounded by a constant times the squared last two aggregate deviations, squared contrasts and the additive \(O(\log K/\sqrt K)\) noise. The contrast two-date linearization has powers bounded by \(C' r^t\), and the nonlinear residual is bounded by a constant times the sum of squared deviations of the four inputs. To see the resulting induction, first bound the linear solution by half the first right side using the geometric sum and choose \(C_2\) accordingly. Given that bound up to any step, convolution with the stable powers gives the second bound at the next step, taking \(C_3\) large relative to \(C_2^2\) and absorbing its own squared term since the displayed envelope is uniformly small. For the third bound sum the contrast residuals times \(O(r^{t-1-j})\). Their size is \(O((\log K)^2 r^{2j}/K)\), and this geometric convolution gives the third line, uniformly a vanishing fraction of the first. This closes the induction. Summing the conditional TV errors into (13) now costs \(o(1)\) up to T. One can stop on first failure of the bounds and couple successive kernels there, since the Gaussian chain fails with vanishing probability. Under neutrality the observed two-count law is autonomous and the same approximation for the first two lines holds with \(P_t=P_0(n_t,n_{t-1})\).

It would be unjustified to discard all quadratic terms in the **latent** path law at the last steps. Instead, in (13) condition on the infinite sequence of contrast noise draws, independent of the other primitives. Given this sequence, y is determined by the aggregate trajectory. Replace only the contribution \(b\delta y_t\cdot y_{t-1}\) to \(P_t^o\) by \(b\delta Y_t\cdot Y_{t-1}/K\). Use the same computation of the hidden trajectory from each common past when comparing conditional kernels. By (14) the sum of mean differences in standard deviation units is at most
\(O({\rm polylog}(K) r^{3T}/K)=o(1)\)
on the high-probability histories. Gaussian translation and a stopped coupling prove TV equivalence of the observations, even retaining the common contrast random seed.

Solve the linear recursion:
\[
 Y_t=\sum_{i=1}^t\frac{r^{t-i+1}-l^{t-i+1}}{r-l}e_i,\qquad
 \Xi=\frac{r}{r-l}\sum_{i\ge1}r^{-i} e_i.
\]
Then \(\Xi\) is normal with covariance \(F_* I_{k-1}\). Since \(|l|<1\), \(Y_t-r^t\Xi\) has uniformly bounded second moment. Replacing the product in the observation shift by \(r^{2t-1}\|\Xi\|^2\) therefore costs at most \(O(\sum_{t<T}r^t/\sqrt K)=o(1)\) in TV by Cauchy–Schwarz and the same translation estimate. At t = 0 the replacement of the zero product also costs \(O(1/\sqrt K)\). The infinite series is a way to express a mixture law, without using future population events to choose any finite-system intervention.

### Reduction of the observations

For A take the invertible triangular transform to
\(\sqrt K(P_t^o-P_0)/\sqrt V\) and \(\sqrt K[n_{t+1}-S(P_t^o)]/\sqrt W\), where \(P_0=n_t A(n_{t-1})\) at every step. Conditional on \(\Xi\), these are independent unit normals with first-coordinate shifts
\[
             \frac{b\delta J_{\cal A} r^{2t-1}\|\Xi\|^2}{\sqrt K}
\]
and zero second shifts. Under neutrality both shifts vanish.

For B in the conditional approximation integrate over the unobserved viable counts. Replace \(S(P_t^o)\) by \(S(P_0)+s(P_t^o-P_0)\). Since the noise-unit shifts remain bounded up to random factors with all moments, (14) and smoothing by \(\zeta\) give integrated TV error \(O({\rm polylog}(K)/\sqrt K)\). For example one can restrict \(\|\Xi\|\) and each primitive to \(\log K\), expand at \(P_0\) and use (14) with an enlarged polylog factor. The observed triangular transform \(\sqrt K[n_{t+1}-S(P_0)]/\sqrt U\) then has independent unit normal noises conditional on \(\Xi\) with the same shifts as above using \(J_{\cal B}\). The correction in (7) costs \(O(T/\sqrt K)\) in these units.

Only the projection on \((r^{2t})_{0\le t<T}\) distinguishes either mixture from the neutral product. All orthogonal components have identical distributions independent of this projection under either law. Since \(\|\Xi\|^2/F_*\) is chi-square with k−1 degrees, this proves (8)–(9) in the displaced experiment, and hence the optimal accuracy statement for integer records. Rounding each count changes the normalized scalar score by \(O(\sqrt{T/K})\) since the transform has bounded derivatives in unscaled coordinates, with probability tending to one. Thus the integer score has the same limiting accuracy for any fixed finite threshold by continuity. If (8) diverges, take a prefix ending at \(\lfloor\log K/(4\log r)\rfloor+M\). Its parameter is bounded above and below by positive multiples of \(r^{2M}\). At large shift a threshold tending slowly to infinity separates the normal from the mixture since Q has no atom at zero. Let M grow **after** the large K limit. Total variation cannot decrease when extending the record. This proves the claim even beyond the window where (14) is useful.

## 3. Corrected contrasts and the linear horizon

Take \(\delta<0\), fixed. Here the first-order Gaussian path approximation in section 2 would accumulate uncontrolled error. We work directly with the conditional probability ratio (12).

### Stability and the hidden lag product

The full deterministic two-date map at balance now has derivative of spectral radius below one, by (3) and the upper branch in H1. In some equivalent norm it is a contraction in a small neighborhood. For instance the positive quadratic form obtained by summing squared Euclidean norms of all iterates of the linearization is finite and strictly decreases in one linear step. Smoothness gives local contraction toward the fixed point in this norm. Thus for times \(t\le C_* K\) all scaled deviations from balance have uniformly bounded moments of every fixed order, and exceed \(C_0\sqrt{\log K}\) with probability smaller than any preassigned inverse power of K by choice of \(C_0\). To verify this stop on exit. The deviation up to and including exit is bounded by the initial deviation plus the geometrically weighted sum of conditional noise norms from section 1, in units \(K^{-1/2}\). Their \(L^p\) norms are at most \(C\sqrt p\), so the same is true of the sum by Minkowski. Take p of order \(\log K\) for the stated bound and of order K with a sufficiently small constant for an exponentially small exit probability, summing over possible exit dates. Bounded counts then remove the stop. For neutral aggregate data the same proof applies to the aggregate map alone.

Write \(Y_t=\sqrt K y_t\) for the *actual* contrasts in this section. Let \(H_t=Y_t\cdot Y_{t-1}\) and \({\cal F}^o_t\) be all observations of A through the current active count but **before** \(Z_t\). We claim
\[
 M_t=E_\delta[H_t\mid{\cal F}^o_t]\ \longrightarrow\
 m_*=\frac{(k-1)D}{-C(1+C)(2-C)}
                       \quad\text{in } L^2                         \tag{15}
\]
along every sequence \(t\to\infty,\ t\le C_* K\) as \(K\to\infty\). This conditional statement is needed since using the hidden product itself would give a different likelihood comparison.

Fix j recent steps and enlarge the conditioning information by the complete two-date hidden state j steps back. Conditional on that state the intervening experiment is independent of the earlier history. For each bounded starting scaled deviation, its displaced, rescaled j-step joint law tends in TV to that of the linear Gaussian recursions with (5), uniformly in such starts. This follows by the fixed-step estimates in section 1, Taylor expansion and truncation to bounded scaled increments. Conditional on the initial state, the limiting contrast process is independent of both aggregate observations. Thus \(E[H_t\mid{\cal F}_t^o,\text{start}]\) differs in \(L^2\) by \(o(1)\) from its j-step linear Gaussian expectation given that start. More explicitly, for a bounded terminal function, convergence of the joint laws to a product implies convergence of the conditional expectation to the constant mean in \(L^1\), by taking the supremum against observation functions bounded by one, and hence in \(L^2\) by boundedness. Truncate the product, remove the terminal and starting-state cutoffs using uniform higher moments and Jensen, and remove displacement with vanishing \(L^2\) cost for the terminal product. The appended independent observation displacements contain the rounded observations and give no other information about the integer state. This establishes the conditional comparison without assuming the finite hidden state is independent of the past.

The j-step Gaussian expectation tends as j grows to the stationary lag product, with error bounded by an exponentially decreasing constant times one plus the squared initial norm. Indeed each contrast satisfies \(Y_{t+1}=Y_t+C Y_{t-1}+e_{t+1}\) in this comparison. With variance \(d_0\) and lag covariance \(d_1\) in stationarity one has \(d_1=d_0+C d_1,\ d_0=(1+C^2)d_0+2C d_1+D\), giving \(d_1=D/[-C(1+C)(2-C)]\). Drop the extra conditioning by \(L^2\) contraction and send j to infinity to get (15).

### An auxiliary observation law

Let \(h_*=\alpha/V=b\delta m_*/V\) and \(X=(Z_t-KP_0)/\sqrt K\). Define an auxiliary law R on A by tilting the exact **neutral** ticket probability at each step by
\[
  \frac{\exp(h_* X/\sqrt K)}{E_0[\exp(h_* X/\sqrt K)\mid n,m]} .          \tag{16}
\]
Keep the conditional occupancy kernel unchanged. Under neutrality the ticket distribution depends only on n and m. The same is true for this auxiliary law, even though the true alternative need not be Markov on these totals. On the central sets of (12), the ratio (16) equals \(1+h_* X/\sqrt K+O({\rm polylog}(K)/K)\) by centering, bounded moments and \(|X|\le 2\sqrt K\).

For \(T=O(K)\) the divergence of the true alternative observation law from R tends to zero. Here are details of the error allocation. Conditional on the observed past, split the latent mixture according to the good scaled state event in (12). The complement has probability \(O(K^{-M})\) after averaging over the past, for arbitrarily large fixed M with adjusted constants. The cost in one-step relative entropy on this part is \(O(K)\) by the common support. Indeed every count from zero to twice the active count occurs under neutral with probability at least \(c_0^K\), using the uniform lower bound on each possible ticket outcome, and (16) is bounded above and below by positive constants. Conditional occupancy given tickets is identical. Use convexity of divergence in the alternative.

On the good part use (12) averaged over its restricted conditional distribution. Write \(M_t^g\) for the resulting conditional mean of \(H_t\), taking any bounded value if this part has zero probability. Outside the central ticket range choose \(C_1\) large enough that both the conditional tail probabilities are \(O(K^{-M})\) by section 1. On that range bound entropy by the sum of squared probability differences divided by the R probabilities, plus the sum of the probability differences there (the latter is bounded in absolute value by the tails). Using bounded neutral second moments, (12) and (16) gives at most
\[
 C'\frac{|M_t^g-m_*|^2}{K}
       +O({\rm polylog}(K)/K^2)+O(K^{1-M})
\]
per good conditional step, including tails. Averaged with the good event weight, the first numerator tends to zero along the sequences in (15). In fact the weighted mean square change on restricting the conditional mean is bounded by \(E[(H_t-M_t)^2{\bf1}_{\rm bad}]\) up to a constant on histories with conditional good probability at least 1/2, by conditional Cauchy–Schwarz. Histories of smaller good probability have vanishing probability and are controlled by higher moments and conditional Jensen with the good weight. Sum over time by the divergence chain rule. The first finitely many steps cost \(O(1/K)\) each and (15) gives a vanishing Cesàro mean over growing horizons. For bounded T the direct uniform moment bound suffices. This proves TV equivalence by the divergence inequality, also for B by projection.

### Likelihood on the two observation spaces

Under the neutral law, the conditional mean of X is zero and its variance is \(V(n,m)+O(K^{-1})\). The aggregate stays near N with the stability estimates above. At times through \(T/K\to\tau\in(0,\infty)\), the log likelihood ratio of R against the neutral probability on A is
\[
       \sum_{t<T}\frac{h_* X_t^{\,v}}{\sqrt K}
                        -\frac{h_*^2 V\tau}{2}+o_p(1),
       \qquad X_t^{\,v}=(Z_t-KP_0)/\sqrt K,                      \tag{17}
\]
with the superscript here denoting a viable fluctuation before variance normalization. Taylor-expand the log denominator using the bounded exponential factor and uniform third moments. The sum has martingale differences with conditional variance sum tending to \(h_*^2 V\tau\) and negligible Lindeberg tails by the uniform moment bounds. Thus (17) converges in distribution to a normal with mean \(-d^2/2\) and variance \(d^2\) for \(d=|\alpha|J_{\cal A}\sqrt{\tau}\).

For B integrate (16) over the conditional neutral ticket counts given \(N_{t+1}\) and the two input counts. This is valid separately at each step because both the neutral and R laws have the stated conditional transitions and do not use earlier viable totals. Write
\[
 L_t=E_0[X_t^{\,v}\mid n,m,N_{t+1}],\qquad
 B_t^o=\{N_{t+1}-E_0[N_{t+1}\mid n,m]\}/\sqrt K.
\]
Locally as \(n,m\to N\),
\[
                  L_t=(sV/U)B_t^o+o_{L^2}(1).                 \tag{18}
\]
Indeed the joint normal TV approximation with displacement gives the Gaussian conditional expectation in \(L^2\) by the bounded-function comparison and moment truncation used for (15), here subtracting the Gaussian linear regression rather than a constant. In detail, subtract \(sV/U\) times the displaced occupancy error from the displaced ticket error. In the limiting normal law this residual has zero conditional mean given occupancy. The displacements and the difference between the deterministic and exact centerings are negligible in \(L^2\) after scaling. This argument holds for every converging sequence of input fractions and therefore along the concentrating neutral paths.

Taylor expansion of the projected log likelihood gives the martingale sum \(h_*\sum L_t/\sqrt K\) and the negative half of its limiting variance. Indeed each second-order term before summing is
\[
 \frac{h_*^2}{2K}
 \left(E_0[(X_t^{\,v})^2\mid n,m,N_{t+1}]
        -E_0[(X_t^{\,v})^2\mid n,m]-L_t^2\right).
\]
Replacing it by its conditional expectation given the past costs \(o_p(1)\) in total by bounded fourth moments. The absolute third-order remainders have total expectation \(O(T K^{-3/2})\), by conditional Jensen and the bounded, uniformly positive exponential tilt. By (18) the martingale term can also be replaced by \(h_* (sV/U)\sum B_t^o/\sqrt K\), now using the **centered** error, with vanishing mean square difference. Its limiting variance is \(d^2=\alpha^2 J_{\cal B}^2\tau\). Replacing the centering by the two leading terms of (7) has vanishing effect even in this sum. Using only the deterministic fluid mean would in general leave an order-one error.

For either observation, the total variation of R from neutral is the expectation under neutrality of \((1-e^{\mathcal L})_+\) for log likelihood \(\mathcal L\). This is a bounded continuous function of the log likelihood. Its Gaussian limit gives TV \(2\Phi(d/2)-1\). Thresholding the indicated standardized score differs from the likelihood rule by a vanishing probability under neutrality, since the limiting central variable has no atom at the threshold. The same holds under R by uniform integrability of the likelihood ratios. They are nonnegative, have expectation one, and converge in distribution to a lognormal with expectation one, which gives that integrability by truncation. TV equivalence transfers the result to the true alternative. This proves (10). For \(T=o(K)\) the likelihood instead tends to one under neutrality and the same bounded-function argument gives zero TV. For \(T/K\to\infty\), taking an arbitrary fixed positive multiple of K as a prefix and then increasing the multiple gives TV tending to one.

## 4. Scope and possible failure

Both comparisons are local near an exactly balanced strictly stable high density. The logarithmic window comes from the **unstable label mode**, not a deterministic difference in the total renewal rates at balance. The linear window uses a stationary lag product of **stable** fluctuations, not just the difference of two stationary expectations. Fixed horizons lose both signals. The leading aggregate covariance equality and the skewness cancellation use the equal row and column sums, conditional log expansion, and uniform destinations. Spatial clustering, assortative migration or selection of first runs after seeing outcomes may destroy them. A measured label, an initial compositional perturbation of the right size, a different historical filter or an instrument that resolves hidden signals is a different statistical problem. None of these limits optimize over how the experiment was prepared or over alternative observation channels.
