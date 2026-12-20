# C3c–d · A transmission maximum in an alternating service system

**Question.** Can increasing every generating rate make a chain of activations *less* likely to continue, even if launches are free and never prevent one another at the sender? Yes under refusal and fixed age windows. The key is which arrival occupies a resource first. The result concerns a constructed two-site process. It is not a claim about optimal behavior, cooperation, migration, biology or actual signal rates.

## 1. One clock can preempt another

Only site A is active at time zero. When activated, either site is busy for L time units and can generate launches to the other at constant Poisson rate \(\beta>0\) in a fixed age window of width \(w<L\). There is no queue. Every arrival at a free site starts a new, independent episode, even after the sender ends. A busy site rejects all arrivals. No further exogenous triggers occur. The possible arrival ages, including deterministic flight, are \([h,h+w)\), \(h>0\). Let G be the eventual number of accepted transfers.

One parent can have at most one accepted child because the child's busy period exceeds the parent's arrival window. Earlier failed or duplicate arrivals cannot be stored. The process is a single alternating chain, and the chance of failure at each step is at least \(\exp(-\beta w)>0\). If the previous transfer took x, the time until a new accepted transfer has the defective law
\[
 y=\max(h,L-x)+E,\quad E\sim{\rm Exp}(\beta),\qquad
 \text{stop if } y\ge h+w.
\]
The first trial starts at h. The equation follows from independent Poisson increments after the receiver becomes free. This derivation uses deterministic identical usable intervals on each activation, with no memory of failures. A fixed refractory time after local activity can be included in L as long as launches finish before the active period ends.

If \(L\le 2h\), the receiver is always available and \(P(G\ge g)=(1-e^{-\beta w})^g\). If \(L\ge2(h+w)\), no return is possible. An intermediate regime is central here,
\[
 2h+w\le L<2(h+w),\quad a=L-2h-w\ge0,\quad b=w-a>0,\quad u=\beta a,\quad z=\beta b.
\]
We do not use the following formulas for \(2h<L<2h+w\).

If the first wait is less than a, a transfer happens but a return before the window closes is impossible. Thus \(G=1\) on an event of probability \(1-e^{-u}\). Conditional on **no such early transfer**, by memorylessness the first candidate time is \(h+a+E\). Represent a successful transfer time x by the coordinate \(v=\beta(x-h-a)\in[0,z]\). The first new coordinate is a unit exponential, or failure if it exceeds z. In subsequent steps,
\[
 v'=z-v+E',\quad E'\sim{\rm Exp}(1),\quad\text{stop if }v'\ge z .
\]
Indeed \(L-x=h+a+(b-v/\beta)\). The first conditional trial is exactly a step from \(v=z\). Equivalently, start at the left wall of \([0,z]\), move right by iid unit-exponential flight lengths and reverse at every internal collision. Exit on hitting a wall. Count internal collisions. Alternating coordinate reflection produces the same recursion. This is a classical [one-dimensional transport model](../../literature/notes/transport.md) **after** separating the early, preempting transfers.

## 2. Exact law and the parity observation

Let \(H_s(v)\) generate the number of *additional* successes from v for \(-1\le s\le1\). Conditioning on the next step gives
\[
 H_s(v)=e^{-v}+s\int_{z-v}^z e^{z-v-y}H_s(y)\,dy,
 \qquad H_s'(v)=s H_s(z-v)-H_s(v).
\]
Consequently \(H_s''=(1-s^2)H_s\), \(H_s(0)=1\), \(H_s'(z)+H_s(z)=s\). Writing \(k=\sqrt{1-s^2}\), the resulting unconditional probability generating function is
\[
 E s^G=(1-e^{-u})s+e^{-u}
 \frac{1+s\sinh(kz)/k}{\cosh(kz)+\sinh(kz)/k}.
\]
The removable singularities use \(\sinh(kz)/k\to z\). The ODE solution is unique, and the integral equation already has a bounded solution as a PGF. Tails are geometrically bounded at every fixed parameter, justifying differentiation at 1. Substitution, differentiation, or the inbound boundary case of Zoia et al. for the two conditional moments gives
\[
 P(G\ {\rm even})=\frac{e^{-u}}{1+z},\qquad
 E G=1+(z-1)e^{-u},\qquad
 E G^2=1+(z+z^2+z^3/3-1)e^{-u}.
\]
Zero is included among even depths. \(P(G=0)=e^{-u-z}\). The parity prediction followed inspection of the original event counts. [Fresh tests](../../results/return/README.md) were designed separately.

A direct integral yields
\[
 P(G\ge2)=e^{-u}\int_0^z e^{-t}(1-e^{-t})dt
    =\tfrac12 e^{-u}(1-e^{-z})^2 .
\]
For \(a>0\), this peaks at \(\beta_2=b^{-1}\log(1+2b/a)\), whereas the mean peaks at \(\beta_E=(a+b)/(ab)\). Both are strict maxima. At high rate, \(EG\to1\) and \(P(G\ge2)\to0\), but the expected **additional** number after the first, given that a return occurs, is \(2(z-1+e^{-z})/(1-e^{-z})^2\sim 2z\). The statistics of continuing chains can therefore be especially misleading. At a=0 the mean is z and \(P(G\ge2)\to 1/2\), an important boundary case.

For a half-line there is no right exit. After each pair of flights the displacement increment is the difference of independent exponentials, iid, continuous and symmetric. By the [Sparre Andersen formula](../../literature/notes/transport.md), surviving m pairs has probability \(c_m=\binom{2m}m/4^m\). The next rightward leg also survives. Conditional on the initial wait exceeding a, probabilities of reaching either \(2m\) or \(2m+1\) in a finite interval are bounded above by \(c_m\) and below by \(c_m-P(\mathrm{Gamma}(m+1,1)\ge z)\). Indeed a right exit by then requires the sum of at most \(m+1\) positive flight lengths to exceed z. Thus at fixed m, **conditional** success probabilities at those depths coincide in the high-z limit. This approximation is not uniform for long chains. The unconditional prefactor \(e^{-u}\) applies for \(m\ge1\).

## 3. Why there is just one best constant rate

Hold \(\alpha=a/b>0\) fixed and consider \(g\ge2\). Write \(X_j\ge0\) for the g independent unit-exponential increments of the reflected walk, \(S_j=\sum_{i=1}^j(-1)^{i+1}X_i\). The unconditional tail \(q_g(z)=P(G\ge g)\) is the integral of
\[
   e^{-\alpha z-\sum X_i}
   \mathbf{1}\{z\ge0,\ X_i\ge0,\ 0\le S_j\le z\ \ (1\le j\le g)\}
\]
over the X coordinates. This is log-concave jointly, since the constraints are linear. The integral over z as well is finite for positive \(\alpha\). [Prékopa's marginal theorem](../../literature/notes/transport.md) therefore makes \(q_g\) log-concave. Scaling \(X_i=z V_i\) leaves a fixed, bounded, positive-volume polytope \(P_g\subset [0,1]^g\), so
\[
 q_g=e^{-\alpha z}z^g\int_{P_g}e^{-z\sum V_i}\,dV .
\]
It is real analytic and positive on the open half-line, vanishing at both ends. A flat interval of maxima is impossible, proving uniqueness. Differentiating the logarithm bounds the optimum by \(g/(g+\alpha)\le z_*\le g/\alpha\). If \(\alpha=0\), raising z can only expand the survival event and the finite optimum conclusion does not apply.

## 4. Resolving very small probabilities

Rescale the useful interval to \([0,1]\). The one-step operator is
\[
 (K f)(x)=\int_{1-x}^1 z e^{-z(x+y-1)} f(y)\,dy .
\]
It is self-adjoint, compact by its square-integrable symmetric kernel, injective by differentiating \(K f\), and has norm at most \(1-e^{-z}<1\) by the row and column integrals. For an eigenfunction of nonzero eigenvalue \(\lambda\),
\[
 \lambda f'=z f(1-x)-z\lambda f,\quad
 f''=-z^2(\lambda^{-2}-1) f,\quad f(0)=0,\quad f'(1)=-z f(1).
\]
The eigenfunctions therefore have the form \(f_j(x)=\sin(\omega_j x)\), where
\[
  \omega_j+\arctan(\omega_j/z)=j\pi,\quad
 (j-\tfrac12)\pi<\omega_j<j\pi,\quad
 \lambda_j=-\cos\omega_j=(-1)^{j-1}\frac{z}{\sqrt{z^2+\omega_j^2}} .
\]
The sign follows from the first derivative equation at zero. Conversely substitution verifies the eigenfunctions. Completeness follows from the compact self-adjoint spectral theorem and injectivity.

Given the initial gate succeeds, reaching generation g has probability \(\langle z e^{-zx},K^{g-1}1\rangle\). For \(g\ge2\) this yields
\[
 q_g=e^{-\alpha z}\sum_{j\ge1}
 \frac{2z(1+\lambda_j)}{z^2+\omega_j^2+z}\lambda_j^{g-1}.
\]
To check, the two projections on \(f_j\) before normalization are \(z\omega_j/(z^2+\omega_j^2)\) and \((1+\lambda_j)/\omega_j\), while \(\|f_j\|^2=(1+z/(z^2+\omega_j^2))/2\). A bound for the absolute truncation error **before** multiplying by the gate probability, after J terms, is the smaller of
\[
 \sqrt{z(1-e^{-2z})/2}\,|\lambda_{J+1}|^{g-1},
 \qquad
 \frac4{g\pi}\left(\frac{z}{\pi(J-\tfrac12)}\right)^g .
\]
The first uses the norm of the remaining operator power. The second integrates a decreasing bound for each term, \(4z^g/[\pi(j-1/2)]^{g+1}\). Both address truncation only. The [code](../../genesis/alternating.py) uses log probabilities, factors out the largest eigenvalue modulus and compares the remainder bound to the magnitude of the retained sum. The PGF series and direct quadrature provide separate checks.

## 5. An optimized tail

Fix \(\alpha>0\). As \(g\to\infty\), put \(y=(\pi^2(g-1)/\alpha)^{1/3}\). The optimal **constant** strength satisfies
\[
 z_*/y\longrightarrow1,\qquad
 \boxed{\max_z q_g(z)\sim\frac{4 e^\alpha}{y}\exp(-3\alpha y/2)} .
\]
This is a statement about a changing family of rates, one chosen for each target depth. At a single fixed rate the tail is geometric to leading order.

**Proof.** On any compact positive range of \(x=(z+1)/y\), z grows on the order of y. From the root equation,
\(\omega_1=\pi z/(z+1)+O(z^{-3})\), and
\[
 \log\lambda_1=-\frac{\pi^2}{2(z+1)^2}+O(z^{-4}),\qquad
 \frac{2z(1+\lambda_1)}{z^2+\omega_1^2+z}=\frac4z[1+O(z^{-1})].
\]
The next modulus has log ratio \(\log(|\lambda_2|/\lambda_1)=-3\pi^2/(2z^2)+O(z^{-3})\). By the first truncation bound the remainder relative to the first term is \(O(z^{3/2}\exp[-c(g-1)/z^2])=o(1)\) uniformly there for some \(c>0\). Thus
\[
 q_g(xy-1)=\frac{4e^\alpha}{xy}
  \exp\left[-\alpha y\left(x+\frac{1}{2x^2}\right)\right][1+O(1/y)] .
\]
The exponent's shape has a unique strict minimum at x=1. At each fixed pair of positive x values bracketing 1 the probability is exponentially smaller than at 1. Log-concavity forces the global maximizer between those two points for all sufficiently large g. Bringing the brackets arbitrarily close gives \(x_*\to1\). The uniform estimate, the fact that the exponential term cannot increase above its value at 1 and the value at 1 itself now squeeze the optimal probability to the stated equivalent. ∎

## 6. Interpretation and failure modes

The initial gate contributes an exponentially small factor at large rate, whereas a history that cleared the gate can persist for many alternating steps. At high z the gap in the leading eigenvalue from one is order \(1/z^2\). Balancing these mechanisms gives a cube root. A different part of this project, [critical local extinction](critical.md), also has a cube root with different variables and an unrelated derivation. There is no evidence of a common cosmic exponent.

Adding an intentional delay until \(2h\ge L\), holding w unchanged, removes preemption and restores monotone improvement. Allowing the receiver to queue arrivals until free would invalidate the killed kernel. Starting the system with a transfer already in the viable window bypasses the penalty \(e^{-u}\). For an arbitrary renewal of the busy duration, the effect of the first busy period can be integrated over its law for \(P(G\ge2)\), provided that every duration covers the whole launch window and exceeds w. Later transfers can be correlated through timing and need their own kernel. In larger networks a new destination may remain available even as return becomes unlikely. A path can reach many places and then stop.

[Experiment designs](../../research/design/C-return.md) · [post-hoc parity design](../../research/design/C-parity.md) · [results](../../results/return/README.md).
