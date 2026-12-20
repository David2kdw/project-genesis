# A lifetime distinction for fixed regular access graphs

[Research question](../../research/design/H-critical-graphs.md) · [Two motivating examples](regular.md) · [Homogeneous passage](saddle.md) · [Reciprocal selection](diversity.md)

This is a proposed mathematical result for the count model. All graph sizes and microscopic probabilities except the source repeat probability are fixed as K grows. The distinction concerns a precisely tuned preparation. None of the premises requires a population to choose an access graph.

## Statement

Use a simple undirected regular graph with k labels and degree \(d>0\), adjacency matrix A and \(\rho=d/k\). Self reading is excluded. Every label uses the same interpretation and transmits its own label unchanged. On each date a user reads an old mark exactly when the pair is an edge. All other operations, one-step memory, fresh uniform assignment and one visit with an optional blind retry are as in the [scalar process](saddle.md). Let
\[
 b_K=gR(p_K-q),\quad B_K=b_K\rho,\quad b_*=B_*/\rho,
 \qquad B_K=B_*+\lambda L\epsilon^2/(D\alpha)+o(\epsilon^2).
\]
Assume \(0<b_*<gR(1-q)\), so tuning is feasible in the interior. Use the homogeneous constants at \(B_*\) from the scalar process, including its \(a,\theta,\beta,\kappa,\sigma^2,L,D\). Here \(\kappa\) denotes curvature, and \(\rho\) denotes the common uniform exposure. Let the two starting layers both have \(\operatorname{round}(K\theta/k)\) users of **each** label. Write T for the first empty date.

**Dichotomy.** At these starts and for every fixed \(\lambda\), let \(\mu\) be the largest eigenvalue of A on the zero-sum subspace.

1. If \(\mu\le0\), the scaled time \(\epsilon T/D\) converges in law and in all positive moments to the diffusion passage from **zero** to \(-\infty\) in [the scalar result](saddle.md). Exactly these graphs are complete multipartite with equal part sizes, including the complete graph.
2. If \(\mu>0\), there exist constants \(c_1,c_2>0\) such that
\[
            \Pr(e^{c_1 K}< T < e^{c_2 K})\longrightarrow 1 .           \tag{1}
\]
With probability tending to one activity stays at least \(\theta/2\) through the earlier exponential time. The time to leave a sufficiently small fixed neighborhood of uniform composition is
\[
                 \frac{\log K}{2\log r}+O_p(1),\qquad
 r=\frac{1+\sqrt{1+4 C(\mu)}}2,\quad
 C(v)=\frac{b_*\theta v}{k(a+B_*\theta)}.                              \tag{2}
\]
The neighborhood here can be a small ball in the current shares. Quantitative constants for exponential survival are not inferred from (2).

Both graphs in [the 36-label comparison](regular.md) have \(\rho=11/12\). The triples are in case 1 and the squares in case 2. At fixed time their limiting densities from the stated starts are identical. The different asymptotic laws require increasing observation times. Every finite system empties eventually in this model.

### The graph criterion

For regular graphs the zero-sum space is invariant. If its quadratic form is nonpositive and \(i\ne j\) are nonadjacent, then \(e_i-e_j\) has zero quadratic form and hence is in the kernel of A. Thus nonadjacent vertices have identical neighborhoods. Nonadjacency together with equality is an equivalence relation, and all edges between distinct classes are present. Regularity forces equal class sizes. Conversely for such a graph the contrast quadratic form is minus the sum of squared class totals. This is the regular special case of a classical adjacency-spectrum characterization. It is included to specify the convention about the uniform eigenvector and to separate the graph identity from the delayed stochastic argument.

## One-step estimates

For density n and shares p on the current date, m and w on the previous one, the map at \(b=b_K\) is
\[
 e=p^\top A w,\qquad
 n'=S(n(a+bme)),\qquad p'_i=p_i\frac{a+b m(Aw)_i}{a+bme}.             \tag{3}
\]
At every update the realized state differs from the map by a conditional mean error of order \(1/K\) plus a centered innovation with probability of norm above u at most \(C e^{-c K u^2}\). For shares, require n bounded away from zero and give an arbitrary bounded share vector at an empty next date. These estimates hold up to faces of the simplex. In fact, assignment is a random permutation with at most two users affected by a transposition. The ticket outcomes given assignment are independent and bounded. The [coverage and uniform subset bounds](audience-proof.md) give concentration of winning counts and of the total. Expected viable counts equal their predictions exactly. Ratios for (3) are smooth on the event of positive denominators bounded away from zero in capacity units. With positive n this event has exponentially high probability. Thus Taylor expansion and concentration give the conditional mean bounds. When n is small use the counts instead of shares. The absolute map for current and previous vectors of label densities x and y has entries
\(x_i(a+b(Ay)_i)S(P)/P\), \(P=\sum_i x_i(a+b(Ay)_i)\), with the continuous ratio 1 at zero. It is smooth on the compact domain. Fixed-horizon density concentration is uniform even for zero layers.

At the balanced state \(p=w=\boldsymbol{1}/k,\ n=m=\theta\), regularity removes first-order coupling between total density and contrasts. The density derivative has first row \((1-\beta,\beta)\) and second row \((1,0)\). A contrast eigenvector with eigenvalue v has linear **share** recurrence
\[
                         u'=u+C(v)u_{\rm old}.                       \tag{4}
\]
Here \(|C(v)|\le\beta<1/2\), by \(|v|\le d\) and the tangency condition. The positive modes have a single growing root per direction. The negative modes are strictly stable, and the zero modes have roots 1 and 0.

For states tending to balance, the one-step conditional variance of the next density equals \(U/K+o(1/K)\) with the same U as in [the homogeneous case](saddle.md). Indeed sampling two distinct old sites gives covariance of two users' outputs with labels i and j
\[
 -\frac{b^2}{K-1}
 \left[m\sum_l w_l A_{il}A_{jl}-m^2(Aw)_i(Aw)_j\right].
\]
Averaging over i and j at balance replaces the bracket by \(m(1-m)\rho^2\). The result follows using the same occupancy variance. This formula is about the **total**. Row-level covariances differ from independent erasure.

We also need the fixed-step noise law projected on the top growing eigenspace. Set \(g_0=a+B_*\theta,\ P=\theta g_0,\ f=S(P)=\theta\), and let \(V_0\) be the variance of tickets for a single user at visible probability \(\theta\rho\). For each unit contrast with eigenvalue v the conditional share innovation times \(\sqrt K\) has limiting variance
\[
 H_v=\frac{(\theta/k)V_0-b_*^2\theta^3 v^2/k^3}{P^2}
                 +\frac{1-f/P}{k f}.                                \tag{5}
\]
This follows by projecting the preceding covariance on contrasts and adding the uniform sampling variance of the winners conditional on viable totals and number seated. The share derivative on contrast ticket fractions is division by P. The second term is strictly positive and the first is nonnegative by its variance construction. Orthogonal eigenvectors have zero limiting covariance. Fixed-step joint normality follows directly by sampling a contingency table of old categories versus current categories including vacant positions. For fixed positive row and column proportions, its mass at an integer table with those margins is the product of row and column factorials divided by \(K!\) and the product of all cell factorials. Stirling expansion around the product table on bounded \(\sqrt K\)-windows gives the Gaussian density on the row- and column-zero subspace with exponent \(-\tfrac12\sum_{ij}z_{ij}^2/(r_i c_j)\) for fluctuations z and limiting margins r,c. The expansion is uniform along sequences tending to the interior point. The permutation tails control the omitted range, so lattice summation gives the joint limit. Conditional independent bounded ticket draws have their usual joint central limit. Conditional on ticket fractions and total seated, the winner sample uses the same contingency argument, with the positive limiting sampling fraction \(f/P<1\). Noise in the sample size does not enter the linearized share. This proves the centered Gaussian limit used here. Conditional characteristic functions tending to these deterministic limits give independent innovations at any fixed finite collection of successive updates from balance.

## Graphs without a growing mode

Combine each part into a single label. This is exact because every member reads all and only the other parts and seats have no preference. Let the number of parts be h, so \(\rho=1-1/h\) and
\[
            e=\rho-(p-\boldsymbol{1}/h)^\top(w-\boldsymbol{1}/h)
\]
in the h-class coordinates. The within-part neutral directions never affect the combined process. The class contrasts have only the strictly stable coefficient in (4), with v equal to minus the part size. The density variance at balanced class totals is unchanged. Work in a small rectangle of pairs of densities around \(\theta\). For class shares sufficiently near uniform the deterministic two-layer contrast map contracts toward zero in a fixed equivalent norm. Indeed a matrix with spectral radius below one admits such a norm, for instance the quadratic norm from the sum of squares of its powers. The derivative is continuous and preserves zero contrast for every pair of densities. These assertions hold uniformly for all sufficiently large K.

**Local law from balance.** On any fixed multiple of \(1/\epsilon\) updates while in this rectangle, the contrast pair starting at zero has norm \(O(\sqrt{\log K/K})\) with probability tending to one by geometric contraction and the one-step bound. Thus the extra density drift from the contrasts is \(O(\log K/K)=o(\epsilon^2)\). The projection, stopped martingale argument and lower-side dyadic descent in [the scalar proof](saddle.md) apply with the same drift and variance and starting value zero. After both densities leave below the saddle by fixed margins with shares approaching balance, continuity of (3) over a fixed number of steps takes them into a small low-density rectangle. There the bound \(a+b_K c<1\) for a small c controls the remaining time even without balance. This proves distributional convergence. The issue for moments is the possibility of rare long excursions from atypical compositions. The next argument gives a uniform estimate.

### A uniform block bound for case 1

We prove that from **any** pair of states the probability of extinction within \(C/\epsilon\) dates is bounded below by a positive constant for all large K. This suffices for all moment convergence by the Markov property.

**Getting to a controlled region.** For the limiting deterministic map, every trajectory either decays or has limiting density \(\theta\) and uniform class shares. Indeed the [reciprocal convergence result](diversity.md) requires \(b_* Q(p_\infty)\ge B_*\) in a persistent trajectory. Here \(Q=1-\sum p_i^2\le\rho\), with equality only at uniformity. Initial zero layers cause no problem. With zero current count activity has ended, and with zero previous density and positive current density both deterministic layers are positive after one step. On the compact domain in absolute fractions take open target sets consisting of two densities below a small c and a sufficiently small neighborhood of the uniform tangency. Every deterministic trajectory enters their union. A finite subcover of the inverse images of still smaller open targets gives a uniform finite bound on the required time. Continuity and finite-step concentration in absolute counts imply entry into the original targets with probability tending to one uniformly, also for the tuned parameters. In the small rectangle extinction within \(O(\log K)\) has probability tending to one.

**Staying in the neighborhood or escaping below it.** Choose \(\delta>0\) small and take the density rectangle \([\theta-4\delta,\theta+\delta]^2\), with both densities in its interior initially. The starting target also restricts the class contrasts to a small ball in the contraction norm. The deterministic density at the upper corner for balanced shares is strictly below \(\theta+\delta\), by a fixed margin of order \(\delta^2\). Make the contrast ball sufficiently small after choosing \(\delta\). Monotonicity at fixed exposure and concentration give a negligible upper exit probability in \(O(1/\epsilon)\) steps. Contrast escape is also negligible. On this interval, apart from events of vanishing probability, the norm contracts geometrically up to a fixed multiple of \(\sqrt{\log K/K}\) using an upper bound on all innovations. After \(C_0\log K\) dates it remains below a sufficiently large fixed multiple of \(\epsilon\), which itself is a forward bound on the same events. These estimates are under the original law.

At a first lower exit, the new density is at most \(\theta-4\delta\) and the old one at most \(\theta+\delta\). The next limiting balanced update is at most \(\theta-(4-5\beta)\delta+O(\delta^2)<\theta-\delta\), since \(\beta<1/2\). Thus both densities are below \(\theta-\delta\) after one more step with high probability. As in the local proof a fixed number of steps then suffices for the small rectangle. This argument is uniform on the chosen contrast ball by shrinking it if necessary. In particular an early lower exit during the contraction phase is allowed.

**Forcing a downward passage with probability bounded away from zero.** After contraction stop at the first exit from the density rectangle or from the \(C_1\epsilon\) contrast bound. Use scalar density coordinates z and d (current minus previous density, distinct from graph degree in this paragraph). Put
\[
 Y=z+A_0 z d+A_1 d^2
\]
with \(A_0=c/(1+\beta)\) from [the mean calculation](saddle-mean.md) and \(A_1\) strictly larger than the coefficient of \(d^2\) in (3) of that note. The deterministic quadratic drift is now negative definite, since the added coefficient contributes \(-(1-\beta^2)\) times its excess to the \(d^2\) term. Conditional on any pre-stop state, for suitable fixed positive constants,
\[
\begin{split}
 E\Delta Y &\le C\epsilon^2-c_0 Y^2,\qquad
 |E\Delta Y|\le C(\epsilon^2+z^2+d^2),\\
 c_2\epsilon^3 &\le {\rm Var}(\Delta Y)\le C_2\epsilon^3 .
\end{split}                                                        \tag{6}
\]
Taylor expansion, \(e-\rho=O(\epsilon^2)\) and continuity of the strictly positive density noise coefficient at tangency justify these bounds. The centered increment W has sub-Gaussian tails at scale \(\epsilon^{3/2}\). For a fixed large number H, change each pre-stop transition probability by the factor
\[
       R_j=\frac{\exp(-H W/\epsilon)}
                       {E[\exp(-H W/\epsilon)\mid{\cal F}_j]} .
\]
After stopping use the factor one. This is only a device for bounding probabilities. The tuning and simulator remain unchanged. Under this tilted measure, by expansion of the exponential with the sub-Gaussian bound,
\[
 \widetilde E\Delta Y=E\Delta Y-H\,{\rm Var}(\Delta Y)/\epsilon
                         +O_H(\epsilon^{5/2}).
\]
The centered tail has the same scale, and conditional second moments about the original mean are at most \(2C_2\epsilon^3\) for sufficiently large K with H fixed. Choose H large to make the tilted mean at most \(-A\epsilon^2-c_0Y^2\) for arbitrarily large fixed A. Also \(E(R_j^2\mid{\cal F}_j)\le\exp(C_H\epsilon)\).

For completeness, use the increasing bounded potential
\[
                 F(y)=\epsilon^{-1}\arctan(y/\epsilon).
\]
Its derivative is \(1/(\epsilon^2+y^2)\) and \(|F''|\le C/(\epsilon+|y|)^3\). A large negative deterministic drift when d exceeds Y in magnitude only helps. Explicitly, write the tilted increment as its tilted mean plus centered noise. For an upper bound on \(\widetilde E\Delta F\), **replace the tilted mean by the larger value** \(-A\epsilon^2-c_0Y^2\) in every outcome. Now the replacement has magnitude at most \((\epsilon+|Y|)/4\) for a sufficiently small rectangle and sufficiently large K. Taylor expansion away from exponentially rare larger noise gives
\[
 \widetilde E\Delta F\le
 -\frac{A\epsilon^2+c_0Y^2}{\epsilon^2+Y^2}
 + C_3\frac{\epsilon^3}{(\epsilon+|Y|)^3}
 + C_4(A^2\epsilon+|Y|)+o(1).
\]
The constants in the noise term can be chosen independently of fixed H for sufficiently large K by the second moment bound. Choose A large to absorb the noise term with part of the first term. Choose the rectangle small enough, then K large, to obtain a strictly negative upper bound \(-c_4\) independent of the starting state. These constants can be chosen using uniform derivative and variance bounds on an initial fixed neighborhood before reducing \(\delta\).

The range of F is at most \(\pi/\epsilon\). Telescoping up to a bounded stopping horizon gives exit in \(C_5/\epsilon\) dates with tilted probability at least one half for large enough \(C_5\). The product of likelihood factors to that horizon has original-law second moment bounded by a fixed constant, by the preceding conditional estimate. Cauchy–Schwarz gives a fixed positive lower bound on the original exit probability. Subtract the negligible original probabilities of upper or contrast exit. Starting the argument with contrast norm below half its stopping threshold after the contraction phase ensures the uniform bound on contrast escape. This proves the required uniform probability of lower exit. The preceding comparison and low-density steps yield the claimed block bound and complete case 1.

## Graphs with a growing mode

Let E be the \(\mu\)-eigenspace of A on contrasts, and \(l=1-r\) the other root for this space. The full linearized state Z uses two density displacements and two centered share vectors in the zero-sum subspace. Write R for its derivative at the critical point. Its spectral radius r is attained only on the growing branch for E, with a semisimple eigenvalue. All other eigenvalues have modulus strictly less than r. In particular \(\|R^j\|\le C r^j\), including possible repeated smaller roots in negative modes. We first follow the fluctuations to a small distance, without assuming a long-time Gaussian approximation after that point.

**Early growth.** Fix \(0<\nu<1/2\), put \(j_0=\lfloor(1/2-\nu)\log K/\log r\rfloor\) and \(a_j=r^j/\sqrt K\). Until \(j_0\) the norm of Z is at most \(C a_j\log K\) with probability tending to one, uniformly in j. Indeed the centered noise at every such step is at most \(\log K/\sqrt K\) apart from a negligible event. The conditional deterministic remainder beyond R is \(O(\|Z\|^2+\epsilon^2)\). Iterating R, the initial \(O(K^{-1})\) and noise terms give the stated bound with an initial constant. Inserting a doubled bound for each earlier time gives a remainder at j of at most
\[
             C' a_j^2\log^2 K+C' r^j\epsilon^2=o(a_j)
\]
uniformly, closing the induction. Lower-order linear modes and the aggregate innovations contribute \(o_p(a_{j_0})\) at \(j_0\) by their smaller spectral radii, using the same bounds.

Project the scaled state at \(j_0\) onto the growing eigenspace of R. Denote the current share component divided by \(a_{j_0}\) by \(W_K\). Then
\[
 \frac{Z_{j_0}}{a_{j_0}}=(0,0,W_K,W_K/r)+o_p(1),\qquad
 W_K\ \Rightarrow\ \mathcal N_E\left(0,
             \frac{H_\mu r^2}{(r-l)^2(r^2-1)} I_E\right).              \tag{7}
\]
To see this, for an innovation of current share in E at date i the projection of the pair (innovation, zero) has current factor \(r/(r-l)\). The projected sum on the \(\sqrt K\) innovation scale weights these terms by \(r^{-i}r/(r-l)\), \(i\ge1\). Use the finite-step Gaussian limit for the first m terms. The remaining squared weights sum to \(O(r^{-2m})\). The centered innovations are martingale differences with uniformly bounded scaled variances until leaving the neighborhood, so the stopped tail has this same second-moment order. The stopping probability before \(j_0\) tends to zero. Sending m to infinity proves (7), with a nondegenerate norm distribution and no atom at zero.

**From a small displacement to fixed distance.** Write \(a=a_{j_0}\|W_K\|\) temporarily for amplitude and \(u=W_K/\|W_K\|\). Ignore the vanishing-probability event of zero norm. With \(s_i=a r^i\), for all dates after \(j_0\) up to \(s_i\) reaching a sufficiently small fixed constant,
\[
      Z_{j_0+i}=s_i(0,0,u,u/r)+o_p(s_i)+O(s_i^2).                    \tag{8}
\]
The relative probabilistic error is uniform. In fact the initial relative error in (7) tends to zero in probability after division by \(\|W_K\|\) because its limiting norm is positive almost surely. Iterating R multiplies it by at most \(C r^i\). The propagated bounded noise and tuning error are \(O(r^i(\log K/\sqrt K+\epsilon^2))=o_p(s_i)\) over this \(O_p(\log K)\) interval. Under a provisional bound \(C_6 s_i\) for the states, the nonlinear terms sum to at most \(C_7 C_6^2 s_i^2\) by a geometric series. Choose \(C_6\) larger than twice the linear bound and the final radius small to close the induction. One may restrict the interval to a deterministic multiple of \(\log K\) on events with probability tending to one using (7).

At the first time the current share distance reaches a fixed small \(\delta\), (8) holds with \(s_i\) between \(\delta/2\) and \(2r\delta\) with high probability. This proves (2). All densities up to that date exceed \(\theta/2\) with high probability for small fixed \(\delta\). Define
\[
          Q(p)=p^\top A p,\qquad G(p,w)=Q(p)-\|p-w\|_1^2/2.
\]
Expansion at the crossing, writing s for \(s_i\), gives
\[
\begin{split}
 e&=\rho+s^2(\mu/r+O(s)+o_p(1)),\\
 G(p,w)&\ge\rho+s^2\{\mu-k(1-1/r)^2/2+O(s)+o_p(1)\}.
\end{split}                                                        \tag{9}
\]
The second coefficient is positive. Since \(1-1/r=C(\mu)/r^2,\ C(\mu)\le\beta<1/2\) and
\(k C(\mu)/\mu=b_*\theta/(a+B_*\theta)<4/7\) by the [coverage inequality](diversity.md), the subtracted term is strictly smaller than \(\mu\). Thus e and G exceed \(\rho+c_7\delta^2\) with probability tending to one. The density errors in (8) at that date are \(O(\delta^2)+o_p(\delta)\).

### A region protected for exponentially many dates

Choose \(h\in(\rho+c_7\delta^2/3,\rho+2c_7\delta^2/3)\) distinct from every stationary value of Q on any support in the following sense. On a support J, an equal-return composition satisfies
\[
 A_{JJ}p_J=h'\boldsymbol{1},\qquad \sum_{i\in J}p_i=1 .
\]
For a fixed J at most one \(h'\) is possible, by taking the bilinear product of any two solutions. There are finitely many J. Choose \(x=\theta-c_8\delta>\theta/2\) with \(c_8>0\) sufficiently small and independent of \(\delta\). Then
\[
                   S(x(a+b_* h x))>x .
\]
Indeed raising exposure above \(\rho\) gives a positive term bounded below by a fixed multiple of \(\delta^2\), while decreasing x from the tangency costs \(O(c_8^2\delta^2)\) by Taylor expansion. With this choice made, reduce \(\delta\) as necessary, choosing h in its stated interval at each reduction. The crossing state has both densities above x and \(G,e\ge h\) with probability tending to one by (8)–(9).

Consider the closed set of pairs satisfying these four weak inequalities. It is compact. The [reciprocal potential estimate](provision.md) gives
\[
 G(p',p)-G(p,w)\ge
      [2(a/(b_* m)+e)-3/2]\,\|p'-p\|_1^2,\qquad
 e'\ge(G(p',p)+G(p,w))/2.
\]
The coefficient is strictly positive because \(a/b_*+\rho>3/4\), already implied by \(S(\theta(a+B_*\theta))=\theta\), \(S(z)\le z\), \(b_*<1\). The estimate holds on faces by restricting the update to nonzero current shares. If \(G(p,w)=h\), equality of G with its next value requires \(p'=p\) and then \(p=w\), by the definition of G. This would make h a forbidden stationary value. Consequently on the **whole** closed set the new G and the new e are strictly above h. The new density is strictly above x. All three margins have positive minima by continuity and compactness. The unchanged density on the older layer is already at least x.

These margins remain positive for tuned \(b_K\) near \(b_*\). One-step concentration and continuity give a conditional probability at most \(C e^{-cK}\) of leaving the set in the next update, uniformly even when some labels have disappeared. A union bound proves the lower bound in (1) with \(0<c_1<c\). An upper bound follows without a graph calculation. At most \(2K\) attempts occur and with probability at least \((1-g)^{2K}\) none is viable. Iteration gives the upper statement for \(c_2>-2\log(1-g)\). In particular the theorem bounds the **order of the logarithm of lifetime** in probability. It neither determines the exponential rate nor guarantees a long lifetime for small K.

## Boundaries

The one-positive-eigenvalue graph characterization predates this calculation, see the [reading record including the indirect attribution to Smith](../../literature/notes/game.md). The use of the quadratic form in a delayed stochastic system needs both parts of the argument. An increasing expected exposure at one update alone gives neither the time to lose symmetry nor the exponential bound. Mean lifetime is especially sensitive to small probabilities, which is why case 1 uses a uniform block estimate. The graph may be disconnected. Fixed k, exact inherited labels, symmetry, independence, positive interior probabilities, a nearly critical uniform preparation and the observation endpoint all matter. No inference from the result to the frequency or longevity of real technical cultures is made.
