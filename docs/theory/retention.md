# When identical improvements allow permanent memory or total forgetting

[Experimental design](../../research/design/D-retention.md) · [numerical checks](../../results/retention/README.md) · [two-time observations](linkage.md)

Consider a changing system facing one stable task. At each update it has access to an independent noisy proposal in the **same coordinates** and an inherited proposal. It combines them linearly. The modeling question is deliberately narrow. Can the distribution of the system's output at every age identify how much of its initial experience it retains? The answer is negative even with a common state space and completely known input distribution.

This construction draws on the averaging mechanism discussed by [Banerjee, Francisco & Kao](../../literature/notes/collective.md). Convex averaging, effective sample size and Gaussian projection are standard. The particular pair of histories and its use as an identifiability test were developed here. No priority claim. The model has no guarantee of cultural transmission, intelligence, self-maintenance, cumulative innovation or indefinitely growing performance.

## A reflection with no change in marginal variance

Let \(X_t\) be independent, identically distributed vectors in a finite-dimensional real inner-product space, with mean \(\mu\) and finite covariance \(\Sigma\), \(\operatorname{tr}\Sigma>0\). Use deterministic weights in \([0,1]\). The dynamics and coordinate system are
\[
 Y_1=X_1,\qquad
 Y_{t+1}=w_t Y_t+(1-w_t)X_{t+1}.
\]
Write \(Y_t=\sum_{i\le t}p_{it}X_i\), so that \(p_{it}\) are nonnegative and sum to one. The weight of the founding input is \(r_t=\prod_{j=1}^{t-1}w_j\). Define \(v_t=\sum_i p_{it}^2\). Then
\[
 \mathbb E Y_t=\mu,\quad
 \operatorname{Cov}Y_t=v_t\Sigma,\quad
 v_{t+1}=(1+v_t)\left(w_t-\frac{1}{1+v_t}\right)^2+\frac{v_t}{1+v_t}.
\]
Thus reflection of \(w_t\) about \(1/(1+v_t)\) leaves \(v_{t+1}\) unchanged whenever both weights are feasible. Giving equal weight to **each source** has \(w_t=t/(t+1)\) and \(v_t=1/t\), the smallest possible value by Cauchy–Schwarz. This minimizes expected squared distance to any fixed reference \(z\) under the input assumptions, since
\[
 \mathbb E\|Y_t-z\|^2=\|\mu-z\|^2+v_t\operatorname{tr}\Sigma.
\]
It implies no monotone improvement of any single history and no such result for general nonlinear scores or changing environments.

**Proposition.** Suppose \(w_t=1/2\) throughout (H). At each update replace this, arbitrarily but deterministically, by either \(1/2\) or
\[
 d_t=\frac{4^t-1}{4^t+2}.
\]
Every schedule so obtained gives the same first and second moments at each time. Under jointly Gaussian iid innovations, including singular covariance, it gives the same **entire marginal law** at every time. If one observes the state at an age drawn independently on each of any number of independent histories, even with all ages observed exactly, there is no statistical test between these schedules exceeding chance under equal prior probabilities.

**Proof.** Under H, \(v_{t+1}=(1+v_t)/4\), giving \(v_t=(1+2\cdot4^{1-t})/3\). Substitution gives \(2/(1+v_t)-1/2=d_t\). Induction and the reflection identity apply, including the coincident first choice \(d_1=1/2\). Gaussian combinations are fully determined by the two moments. Products of equal age-conditional laws give equal independent cross-sections. Any common observation process conditional only on age and that moment's state preserves equality. Selection using unobserved history, repeated observations of the same system or adaptive state-dependent mixing can violate the argument. ∎

## Two meanings of accumulated experience

The reciprocal \(1/v_t\) counts the equal-weight independent inputs giving the same variance, only for this model. It tends to three for every reflected schedule. This says very little about the time span or sources of the experience.

With H, \(r_t=2^{1-t}\) tends to zero. Under the completely reflected rule R,
\[
 R_t=\prod_{j=1}^{t-1}\left(1-\frac{3}{4^j+2}\right),\qquad
 R_t(1-4^{1-t})\le R_\infty\le R_t .
\]
The lower bound follows from the product bound \(1-\sum x_j\) and the geometric tail \(\sum_{j=t}^\infty 3/4^j=4^{1-t}\). Taking \(t=20\) with rational arithmetic gives
\(0.3915705718245 <R_\infty<0.3915705718260\).
More generally the founder persists with positive weight exactly when only finitely many ordinary half updates are chosen. The equivalence class includes every mixture of reflected and half schedules, with uncountably many ways to discard the founder.

Replacing \(X_1\) with an independent draw while holding every subsequent input fixed changes the state by \(r_t(X'_1-X_1)\). The expected squared displacement is \(2r_t^2\operatorname{tr}\Sigma\). This is a model intervention given a specified alignment of every future input. Its empirical analog needs a reason to expect such an alignment.

The rules also differ in whether an individual history stabilizes. Under R,
\(\mathbb E\sum_t\|Y_{t+1}-Y_t\|\le 2\mathbb E\|X\|\sum_t(1-d_t)<\infty\).
Hence the total movement is finite almost surely, and the state converges. Convergence also holds in mean square by the same summable bound on the \(L^2\) norms. Under H convergence would imply \(X_{t+1}=2Y_{t+1}-Y_t\) converges, impossible almost surely for non-degenerate iid inputs (consider visits to two separated sets of positive probability). Under H the time average tends to \(\mu\) almost surely. Summing the recursion gives
\(\sum_{t=1}^n Y_t = \sum_{t=1}^n X_t +Y_1-Y_n\).
Divide by \(n\), apply the strong law to the inputs and use the bounded second moments and Borel–Cantelli for \(Y_n/n\). Under R the time average instead converges to the random limiting state, with covariance \(\Sigma/3\). The same cross-sectional spread can thus describe enduring heterogeneity or continuing turnover.

## What breaks equality?

A linked pair reveals a different statistic. For \(s<t\) write \(A_{st}=\prod_{j=s}^{t-1}w_j\). Independence and linearity give
\[
 \operatorname{Cov}(Y_s,Y_t)=A_{st}v_s\Sigma,\qquad
 \frac{\mathbb E\langle Y_s-\mu,Y_t-\mu\rangle}{\mathbb E\|Y_s-\mu\|^2}=A_{st}.
\]
At consecutive times this identifies the retained weight from the population joint law under the assumptions. Even two **signs** can be informative, with conditions on reliability derived [here](linkage.md). Centering by the sample mean and taking a ratio can be unstable with few chains. If input preferences follow the earlier state, or measurement error contaminates the earlier state, the ratio need no longer have this interpretation.

A non-Gaussian example separates even one-time distributions. For an independent scalar sign at each input (equal probabilities), \(\mathbb E Y_t^4=3v_t^2-2\sum p_{it}^4\) by direct expansion. At time three the vectors of coefficients are \((1/4,1/4,1/2)\) and \((5/12,5/12,1/6)\). Their fourth moments are .28125 and approximately .29977. Equal variance does not imply equal probabilities of extreme states. Heavy-tailed inputs without finite variance, path-dependent weights and nonlinear retention all require separate analyses.

Historical dependence is distinct from occupying the same family in the [spatial model](../space.md). One is about a retained input's influence under intervention. The other records causal reachability. Neither directly measures interpretation by successors.
