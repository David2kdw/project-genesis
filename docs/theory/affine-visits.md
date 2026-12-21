# I4m · A finite certificate from a quadratic approximation problem

[Finite design question](../../research/design/I-affine.md) · [Equal-visit model and rates](equal-visits.md) · [Related work including Polyanskiy and Wu](../../literature/notes/intervals.md)

## 1. General compact mixture model

Let u lie in a compact set, \(P_u\) a continuous family of probability vectors on a finite alphabet and f a continuous scalar function on this set. From n independent observations having common law \(P_w=\int P_u\,dw(u)\), estimate \(\theta_w=\int f\,dw\), with w an arbitrary probability measure. In I4a the compact set is \(\{0\}\cup[e,1]\), \(e>0\), \(P_u\) is the binomial count law with m visits and success probability u, and \(f(u)={\bf1}_{u=0}\). Its complement is the target in I4a. The support gap is what permits continuity at zero. Symbols impossible throughout the model can be removed.

For an intercept a and a real score vector g define
\[
 r_u=f(u)-a-P_u g,\qquad
 Q_u=r_u^2+P_u(g^2)/n,\qquad
 V=\min_{a,g}\max_u Q_u .
\]
Here \(g^2\) is entrywise. The following comparison supplies an explicit constant and an elementary construction of two probability measures for this particular objective.

**Theorem.** The minimax squared risk R satisfies
\[
                   V/4\le R\le V.                                  \tag{1}
\]
The factor four applies to the **exact** continuous optimization. Approximate calculations below have separate certificates.

The role of an affine estimator and its relation to a testing lower bound is familiar from earlier work. For example, equations (22)–(25) of [PW](https://arxiv.org/abs/1902.05616v2) involve a sum of standard deviation and absolute bias over mixture laws. Here the maximized quadratic uses each individual latent point and includes an intercept that is exempt from the penalty. This choice makes the construction convenient for the finite calculations. I do not claim novelty of affine minimax comparisons or priority for the constant.

### Upper bound

Use \(a+n^{-1}\sum_i g(Y_i)\). Its squared bias under w is at most \(\int r_u^2\,dw(u)\), and its variance at most \(P_w(g^2)/n\). Projection to the range interval of f can only decrease loss. This works for **any** proposed a and g.

### Two-point inequality for any proposed pair

Write \({\cal A}(p,q)=\sum_y\sqrt{p_y q_y}\) for affinity. For mixing laws \(w_+,w_-\) with target difference d, put \(p=P_{w_+},q=P_{w_-}\). Then
\[
             R\ \ge\ \frac{d^2}4\,{\cal A}(p,q)^{2n}.              \tag{2}
\]
Indeed, at the equal prior on the two points the Bayes rule averages their targets with the posterior weights. If A and B are the probabilities of an n-observation transcript under the two laws, the Bayes risk is \(d^2/4\) times \(\sum 2AB/(A+B)\), taking a zero term at simultaneous zero. By Cauchy–Schwarz this sum is at least \((\sum\sqrt{AB})^2\), since \(\sum(A+B)/2=1\). Independence gives (2). This lower bound remains valid if the two laws were found by an unreliable optimizer, provided they are actually feasible and the separation and affinity are bounded from below.

### Constructing a pair from an exact optimum

A minimizer exists. Bounded objective bounds each coordinate of g by considering a latent point with positive probability of its symbol, and then bounds a. Continuity on this compact sublevel suffices. At an optimum there is a finite distribution w on points where \(Q_u=V\) such that the w-average gradient in \((a,g)\) is zero. To see this, if zero were outside the convex hull of the active gradients, strict separation from that compact hull would give a common descent direction, still strict near the active set by continuity. The complementary compact set has a positive objective gap. Bounded quadratic remainders then give descent for the maximum as well. In finite dimensions the convex hull of a compact set is compact and each point in it is a finite combination (one may remove affine dependences until at most alphabet size plus two points remain).

Assume \(V>0\), let \(p=P_w\) and fix the resulting optimal a and g. The gradient conditions are
\[
      E_w r=0,\qquad E_w[r P_u(y)]=p_y g_y/n .
\]
It follows that \(E_w[rf]=E_w r^2+P_w(g^2)/n=V\). Also \(P_w g=0\) and \(a=E_w f\). For any \(0<c\le1\) put
\[
              dw_\pm=(1\pm c r_u/\sqrt V)\,dw .
\]
These are probabilities since \(|r_u|\le\sqrt V\). Their targets differ by \(2c\sqrt V\). Their observable laws are \(p_y(1\pm c g_y/(n\sqrt V))\). On p-positive symbols, \(g_y/n\) is a conditional average of r, so \(z_y=g_y/(n\sqrt V)\) has absolute value at most one and \(\sum p_y z_y^2\le1/n\). The chord bound for the concave function \(\sqrt{1-c^2 x}\) on \([0,1]\) implies
\[
 {\cal A}(P_{w_+},P_{w_-})
       =\sum_{p_y>0}p_y\sqrt{1-c^2 z_y^2}
       \ge1-\big(1-\sqrt{1-c^2}\big)/n.
\]
Its nth power is at least \(\sqrt{1-c^2}\) by Bernoulli's inequality. Use (2) at \(c^2=1/2\) to obtain \(R\ge V/4\). The case V=0 follows from the upper bound. More generally the construction gives \(c^2(1-(1-\sqrt{1-c^2})/n)^{2n}V\), and a computed pair can have still higher certified affinity.

## 2. Searching for proposals

[Code](../../experiments/affine_opt.py) · [Trial generator](../../experiments/visit_affine.py) · [Independent verifier](../../tools/check_affine.py)

The numerical search is a proposal mechanism. It can miss important support points or high counts and it does not give the reported rigorous interval by itself. Here is the algorithm for the finite alphabet and a grid of latent probabilities. Stack the row vectors in a matrix P, targets in f and positive grid weights in w, summing to one. For fixed w, minimize \(w^T Q\). With \(p=P^T w\), the minimizing intercept is \(a=w^T f\) and \(p^T g=0\). Solve for \(v_j=\sqrt{p_j}g_j\) by least squares using the design \(C_{ij}=(P_{ij}-p_j)/\sqrt{p_j}\). Stack \(\operatorname{diag}(\sqrt w) C\) on top of \(I/\sqrt n\), with response \(\sqrt{w_i}(f_i-a)\) and zeros below. A QR factorization avoids using the normal equations to fit the score. No infinite precision is presumed in this step.

The minimized value F is concave in w. Its gradient along the simplex can use Q by the zero-gradient condition in a,g. To see its Hessian, put \(H\) equal to half the Hessian of the weighted objective in the score parameters, and G the matrix with rows equal to the individual half-gradients. Differentiating the optimality condition gives the negative Hessian \(2G H^{-1}G^T\) in the weights. Centering the intercept coordinate by p and scaling by \(\sqrt p\) at the current point gives a block \(1,R^T R\) for H, where R is the triangular QR factor. The code forms a thin factor U for
\(\operatorname{diag}(w)G H^{-1}G^T\operatorname{diag}(w)=U U^T\).
For a logarithmic barrier \(\mu\sum_i\log w_i\), the Newton system on relative changes \(z_i=dw_i/w_i\) uses \(2UU^T+\mu I\) with \(w^Tz=0\). Solve with the low-rank inverse identity and take backtracking steps in the positive simplex. Decrease \(\mu\) by four after a small predicted gain. The ratio of the largest Q to F on the **same grid** is a useful stopping diagnostic. It is not a continuum error estimate.

For the upper proposal the finite matrix combines counts at or above \(\min(m,48)\) into one symbol. The score can be applied directly to all counts by using its last coefficient on the combined category. The lower proposal is fitted independently on a low-visibility subinterval \(u\le\min(1,48/m)\) with counts combined only at or above \(\min(m,128)\). Restricting the supports of two possible mixing laws for a lower bound is legitimate. Restricting what a competitor gets to observe is not. A first attempt that reused the upper score to construct the lower pair lost nearly all its affinity after undoing the coarsening in several large-n examples. For instance, at \(m=512,n=10^{10},e=10^{-4}\), a pilot with density 24 in the grid generator gave n times one minus full affinity about 49,527. This was an exploratory floating-point check. The separate search and integer verification supersede it.

## 3. Lower verification with full counts

Each certificate lists two distributions with integer masses summing to \(10^{18}\) per distribution, placed at integer multiples of \(10^{-12}\). The verifier checks the allowed probabilities, mass totals and zero-proportion difference exactly. To lower-bound affinity, summing just the **individual** terms at counts \(0,\ldots,\min(128,m)\) is valid. All omitted terms are nonnegative. Using the square root of the product of the two sums in an omitted tail could instead overestimate affinity.

At \(m\le128\) use exact binomial numerators with a common denominator. For larger m, round \((1-u)^m\) down on a grid with denominator \(2^{768}\) and iterate
\[
 b_{j+1}=b_j\frac{(m-j)u}{(j+1)(1-u)}
\]
rounding each term down, handling \(u=1\) separately. Aggregate within the **same count** before taking integer square roots rounded down. Raise the lower affinity to \(2n\), also rounding down at each multiplication. Apply (2). A second lower bound used in the table is the Bernoulli bound of [I4a](equal-visits.md) obtained from the zero-versus-one submodel. The larger one is reported. Affinity or other columns displayed with fewer digits must not be exponentiated as if they were the internally verified quantities.

## 4. Upper verification on the whole continuum

Let the score denominator be H, \(a=A/H\), \(g_j=G_j/H\), and \(G_j=G_K\) for \(j\ge K\). The verifier uses the integer scores directly. At zero it calculates the objective exactly. On the entire interval \([e,1]\) the positive-support objective \(Q_u\) is a nonnegative polynomial in u of degree at most \(2m\). To avoid loose arithmetic in the presence of signed coefficients, for a rational point \(u=r/d,\ v=d-r\) use
\[
 H(a+P_u g)= A+G_K+
 (1-u)^{m-K+1}
 \frac{\sum_{j<K}\binom mj(G_j-G_K)r^j v^{K-1-j}}{d^{K-1}}.
\]
Replace \(G_j\) by \(G_j^2\) and A by zero for \(H^2 P_u(g^2)\). Evaluate the sums as integers. For a power p of a number in \([0,1]\), rounding leaves and multiplications down on the dyadic grid loses at most \(2p\) grid units, since the expanded binary multiplication tree has p leaves and \(p-1\) internal nodes and errors add when factors are at most one. Enclose the power between the rounded value and that value plus the bound. Use the larger absolute endpoint before squaring the first expression, and the upper endpoint for the second. Round evaluated Q's up in units of \(10^{-36}\).

### Why the mesh certifies unsampled points

Write \(u=e+(1-e)(1-\cos\theta)/2\), \(0\le\theta\le\pi\). Then \(T(\theta)=Q_u\) is a real trigonometric polynomial of degree at most \(d_0=2m\) on the circle. Let \(S=\max T\). The trigonometric Bernstein inequality gives
\(\|T''\|_\infty\le d_0^2 S/2\) by applying it twice to \(T-S/2\), since \(0\le T\le S\).

For completeness the derivative inequality follows from interpolation. At integer degree L and \(\theta_j=(2j-1)\pi/(2L)\), \(1\le j\le2L\), the derivative at zero is
\[
       T'(0)=\sum_{j=1}^{2L}\frac{(-1)^{j-1}T(\theta_j)}
                                 {4L\sin^2(\theta_j/2)} .
\]
The coefficients are \(\sum_{k=-L+1}^{L} i k \exp(-i k\theta_j)/(2L)\), as is seen by differentiating the finite geometric sum. Discrete orthogonality verifies the identity on these modes. Mode \(-L\) has opposite samples and derivative to L, so is also covered. Substituting \(\sin(L\theta)\) shows that the absolute weights sum to L. Translation proves the inequality at every angle.

Take \(N=8m\). Angles \(2\arctan(i/N)\) for \(i=0,\ldots,N\) cover the first half-circle up to \(\pi/2\) in steps no larger than \(2/N\). Reflect them about \(\pi/2\). The corresponding unit-interval locations are \(i^2/(N^2+i^2)\) and \(N^2/(N^2+i^2)\), so the verifier never computes a transcendental function. The maximum occurs at a stationary angle (including the endpoints by evenness and periodicity), within \(1/N\) of a grid point. By Taylor's inequality
\[
       S-\max_{\rm grid}T\le d_0^2 S/(4N^2),\qquad
       S\le\frac{64}{63}\max_{\rm grid}T .
\]
This is the only continuous interpolation factor. Take the maximum with the isolated zero bound and, if helpful, choose a constant estimate at one half for squared loss at most one quarter. The final verification uses neither the search code nor floating-point transcendental functions. Use the rounded **upper** and **lower** columns to compare possible field designs, and the full archived integer scores to apply a candidate.
