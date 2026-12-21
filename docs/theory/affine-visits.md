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
