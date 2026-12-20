# I3 · What a population of recovery probabilities can hide

[I2](zero-visits.md) identifies four parameters *within a family*. Now allow an arbitrary distribution G of a cell's conditional chance U of at least one recovery on a visit. Conditional on U, m visits are independent Bernoulli trials with the same U. Cells in a sample are independent draws from G. The target
\[
                         \pi=G((0,1])
\]
is the fraction of cells with any chance at all under this protocol. Real absence, exclusion from the observation window and persistent masking can all give \(U=0\). Separately estimating their reasons requires other data. This model assumes exchangeability in visit order. It is inappropriate for arbitrary duration-dependent changes or directed surveys whose dates are outcomes.

In I2, with \(d=e^{-a}\), \(t=1-q\) and \(J\sim\operatorname{Pois}(b)\), the mixing distribution is
\[
        (1-\psi)\delta_0+\psi\sum_{j\ge0} w_j\delta_{u_j},\qquad
        w_j=e^{-b}b^j/j!,\qquad u_j=1-dt^j.                      \tag{1}
\]
Given J the redrawn transients and independent recoveries justify this reduction. Here \(0<a,b,\ 0<q,\psi<1\), so \(\pi=\psi\). In particular a small u can reflect little activity, poor recovery, or both. The observed count is \(Y\mid U\sim\operatorname{Bin}(m,U)\). The exact population count law is equivalent to the moments \(s_i=E[U^i]\), \(0\le i\le m\). On one hand \(s_i=E[\binom Yi]/\binom mi\), on the other every count probability integrates a polynomial of degree m. This equivalence does not justify setting moments equal to the empirical frequencies. The following comparisons condition on a **specified population law**, such as one fitted candidate.

The arguments are applications of the classical finite moment problem and quadrature, given here with proofs for this observation model. See [precedents](../../literature/notes/intervals.md). Assume a representing measure with infinitely many distinct support points in the open interval, as in (1), to guarantee strict positivity of the moment matrices. Finite-support boundary cases can have different answers.

## 1. Sharp range without a visibility floor

Write \(m=2r+s\), \(s\in\{0,1\}\), \(m\ge2\). For comparisons of different mixing laws all expectations of polynomials below have degree at most m, so use any representative. The smallest possible \(\pi\) is
\[
 \pi_- =1-\min_{p(0)=1,\ \deg p\le r} E[(1-U)^s p(U)^2].          \tag{2}
\]
Indeed the expectation bounds the mass at zero from above. The minimizing polynomial is orthogonal to all lower degrees in weight \(u(1-u)^s dG\), by perturbation by u times a lower degree polynomial. It has degree r and r distinct roots inside the unit interval. To see this, if there were fewer than r roots of odd multiplicity in the open interval, multiply by the polynomial with just those simple roots. The product has one sign and is not almost everywhere zero, contradicting orthogonality.

The quadrature nodes given by these r roots, 0, and also 1 for odd m, attain (2). Choose weights integrating every polynomial of degree below the number of nodes by interpolation. For higher degrees through m, divide by the nodal polynomial \(u(1-u)^s p(u)\). The quotient has degree at most \(r-1\), so its contribution integrates to zero. Each interior weight is positive by integrating \(u(1-u)^s\) times the square of the product over the other *interior* roots. The endpoint weights are positive by integrating \((1-u)^s p^2\) and, for the endpoint 1, \(u p^2\). Thus this is a valid probability law. These are the Gauss–Radau and Gauss–Lobatto constructions.

The largest possible \(\pi\) is **one**. More precisely, among representing laws having no mass at zero, the largest achievable minimum support point is
\[
 h_*=\min_{\deg p\le r-1+s,\ p\ne0}
       \frac{E[U(1-U)^{1-s}p^2]}{E[(1-U)^{1-s}p^2]}>0.           \tag{3}
\]
Any measure with support bounded below by h gives a quotient at least h. Form a second quadrature with \(r+s\) interior roots, orthogonal for weight \((1-u)^{1-s}dG\), and include 1 only if m is even. Division as above gives exactness through m. For even m the weight at 1 follows from the square of the root polynomial. For each interior node use the product over the other roots squared times \((1-u)^{1-s}\). The minimum quotient for this law is its smallest interior node, by choosing p to vanish on the other interior nodes. This proves (3). Convex combinations fill every intermediate positive mass from (2) through 1 while preserving the entire visit law.

**Computing witnesses.** For tilted moments \(h_i\), form \(H_{ij}=h_{i+j}\), \(K_{ij}=h_{i+j+1}\), using indices from zero up to one below the required number of roots. A generalized eigenvalue \(\lambda\) of \((K,H)\) gives a polynomial f with \((u-\lambda)f(u)\) orthogonal through that same degree, hence a quadrature node. The converse follows by dividing the orthogonal polynomial by a linear factor. Upper and lower bounds on the first node result from definiteness tests on \(K-hH\). Formula (2) is a Schur complement after putting the constant coefficient last. [The implementation](../../experiments/field_moments.py) uses outward integer elimination for the endpoints, high precision generalized eigenvalues and interpolation for the nodes and weights, and checks the rounded moments again by intervals.

## 2. Sharp range if every positive probability is at least e

Take \(0<e<1\). An external lower bound must concern the entire chance of a positive report at an eligible site. A bound on the receiver conditional on a bright signal generally does not give this e.

The greatest feasible e allowing **some** zeros is
\[
 e_{\max}=\min_{\deg p\le r-1,\ p\ne0}
       \frac{E[U^2(1-U)^s p^2]}{E[U(1-U)^s p^2]}.                 \tag{4}
\]
The quotient is at least e for any such law. The first quadrature in §1 attains this bound at its first positive node. Thus \(\pi_-\) stays fixed up to this point. For \(0<e\le e_{\max}\), the sharp upper endpoint is
\[
 \pi_+(e)=\min\left(1, 1+
 \frac{1}{e}\min_{p(0)=1,\ \deg p\le r-1+s}
 E[(U-e)(1-U)^{1-s}p(U)^2]\right).                              \tag{5}
\]
In particular (3) is exactly the largest floor at which all cells can still be positive.

**Proof.** For a proposed active mass z use the truncated moment sequence \(z,s_1,\ldots,s_m\). It must be represented on \([e,1]\). Denote this linear functional by \(E_z\). Positivity on the following polynomials is necessary and sufficient, with all polynomial factors real.

| m | first test | second test |
|---|---|---|
| \(2r\) | \(E_z[p^2]\ge0,\ \deg p\le r\) | \(E_z[(U-e)(1-U)p^2]\ge0,\ \deg p\le r-1\) |
| \(2r+1\) | \(E_z[(1-U)p^2]\ge0,\ \deg p\le r\) | \(E_z[(U-e)p^2]\ge0,\ \deg p\le r\) |

To see sufficiency, any degree-at-most-m polynomial f nonnegative on \([e,1]\) gives an everywhere nonnegative even polynomial \((1+x^2)^m f((e+x^2)/(1+x^2))\). It is a sum of two squares of degree-at-most-m polynomials, by factoring into paired complex conjugates and even real-root multiplicities. Average the squares at x and \(-x\) to split each into squares of its even and odd parts. Substitute \(x^2=(u-e)/(1-u)\) and remove the multiplier. The resulting expressions are positive multiples of the two indicated polynomial forms with the specified degree bounds. The identity extends to the endpoints by continuity. If the moment vector were not representable, separation from the closed convex cone generated by \((1,u,\ldots,u^m)\), \(e\le u\le1\), would give a nonnegative polynomial with negative \(E_z\), a contradiction. The cone is closed by compactness of its mass-one section.

The first test yields exactly (2), since the change in expectation is \((z-1)p(0)^2\). In the second test it is \(e(1-z)p(0)^2\). Terms with \(p(0)=0\) already pass, because the first quadrature is feasible. Rescale all others to \(p(0)=1\). The second minimum is finite even at \(e_{\max}\), since on the subspace \(p(0)=0\) its quadratic part is positive definite by counting the remaining positive nodes of the first quadrature. This proves (5). The limiting atoms at 1 are allowed in this comparison class.

## 3. Why a fitted lower endpoint can be extremely close

For (1), many of the positive u values crowd close to 1. This has an unusually strong consequence for **exact** moments. Define
\[
 D_j=\prod_{i=0}^{j-1}\frac{1-t^{i+1}}{1-dt^i},\qquad
 A_{j,h}=\psi w_j\,d^{\,2j+h}\,t^{\,j(j-1)+jh}D_j^2.
\]
Let \(l=r-1+s\). Holding the parameters strictly interior and fixed as \(m\to\infty\),
\[
 \begin{aligned}
 \psi-\pi_- &\sim A_{r,s},\\
 h_* &\sim u_l A_{l,1-s}/(1-\psi),\\
 \pi_+(e)-\psi &\sim (u_l-e) A_{l,1-s}/e
            &&\text{for each fixed }0<e<u_0 .
 \end{aligned}                                                   \tag{6}
\]
The relative errors are \(O(1/r)\). Thus for any such **fixed positive** floor the log width divided by \(m^2\) tends to \(\log(t)/4\). With no floor it tends to zero and the width itself tends to \(1-\psi\). No such rate is claimed for replacing the moments by noisy observations.

**Derivation.** Consider the positive-support contribution
\[
 M_{j,h}(g)=\min_{\deg p\le j,\ p(0)=1}
     \sum_{i\ge0}\psi w_i(1-u_i)^h g(u_i)p(u_i)^2
\]
for \(h=0,1\), \(g=1,u,\) or \(u-e\) with \(e<u_0\). These g are bounded above and away from zero on the positive support. Use the trial polynomial vanishing at the first j atoms. Its contribution at i=j is \(g(u_j)A_{j,h}\), by taking the product of the j differences. For \(i>j\) the absolute polynomial value relative to that at j is at most \(1/\prod_{k=1}^j(1-t^k)\), uniformly bounded because \(t<1\). The relative Poisson tail beyond j is \(O(1/j)\). This proves the upper estimate.

For a lower bound interpolate \(p(0)=\sum_{i=0}^j c_i p(u_i)\) on the first \(j+1\) atoms. Cauchy–Schwarz gives a lower bound equal to the reciprocal of \(\sum_{i=0}^j c_i^2/[\psi w_i(1-u_i)^h g(u_i)]\). Its final summand is \(1/[g(u_j)A_{j,h}]\). In the denominators of the Lagrange coefficients, \(\prod_{k\ne i}|u_i-u_k|\) equals
\[
 d^j t^{ij-i(i+1)/2}\prod_{k=1}^{i}(1-t^k)\prod_{k=1}^{j-i}(1-t^k).
\]
The products \(\prod u_k\) and \(\prod(1-t^k)\) beginning at indices 0 and 1 respectively are uniformly bounded away from zero. For \(i=j-v\) the ratio of the summand to the last is at most a constant times \(t^{v(v-1)+hv}b^v (j-v)!/j!\). The sum for \(1\le v\le j\) is \(O(1/j)\) since \(j!/(j-v)!\ge j(v-1)!\). Hence \(M_{j,h}(g)=g(u_j)A_{j,h}(1+O(1/j))\).

Now (2) directly gives the first line of (6). In (3), polynomials vanishing at zero give a quotient at least \(u_0\). For the others normalize at zero and write \(M=M_{l,1-s}(u)\). The quotient infimum is between \(M/(1-\psi+M/u_0)\) and \(M/(1-\psi)\), by bounding the positive contribution to the denominator by the numerator divided by \(u_0\). For large m these are below \(u_0\). In (5), separate the structural atom to get \(\min(1,\psi+M_{l,1-s}(u-e)/e)\). This proves the last two lines.
