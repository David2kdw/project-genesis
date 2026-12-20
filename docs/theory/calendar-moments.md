# Why a fixed round gives different contact averages

[Pre-sample estimands](../../research/design/G-panel.md) · [First-contact theorem](public-use.md) · [Stopped counts](contact-moments.md) · [Transform](origins.md)

In G2 under the matching rule let \(H=\sqrt K,\ t=\lfloor\log_\rho H\rfloor+j\) for fixed integer j and supercritical \(\rho>1\). Put \(l=\rho^t/H\), \(c_*=B_*/(\rho^2-1)\), \(m=ED,\ V=\mathrm{Var}(D)\). Here and below a formula containing l means a sequence of targets, with error tending to zero, equivalently the indicated limit along any subsequence with convergent l. At t let J be the complete count, \(n_i\) its origin counts, \(P=J^2-\sum n_i^2\), and \(P_c\) the number of these ordered different-origin pairs for which writer and reader agree. In measuring \(P_c\) take all currently complete carriers, including mismatched ones. Let \(C,C_c,W,N\) be cumulative public reads, compatible reads, signed work and number of nonzero work differences through t, respectively. Carry the cumulative counts through any earlier extinction.

The means are
\[
\begin{aligned}
 E C&=c_*l^2m^2+o(1),\\
 E C_c&=\|\theta\|_2^2 c_*l^2m^2+o(1),\\
 E W&=R(p-q)\frac{d\|\theta\|_2^2-1}{d-1}\,c_*l^2m^2+o(1),\\
 E(W^2-N)&=2[R(p-q)c_*l^2V]^2/(d-1)+o(1)
     \quad(\theta\text{ uniform}).
\end{aligned}
\]
In the limiting law each ordered pair contributes \(c_*l^2X_iX_k\). Poisson factorial expectations give \(E\sum_{i\ne k}X_iX_k=m^2\) and \(E\sum_{i\ne k}X_i^2X_k^2=V^2\), since the second raw moment integral of the intensity measure equals the total variance. Apply equations (4) and (5) of G2 and the diagonal subtraction in [origin weights](origins.md). A second-moment argument for the finite processes is needed before using such formulas for their means.

For \(a>0\), bounded alternatives have targets \(\Phi(al)\) for \(E e^{-aJ/H}\), \(\Phi(al) M_1(al)^2/a^2\) for \(E e^{-aJ/H} P/K\), and the latter times \(\|\theta\|_2^2\) when replacing P by \(P_c\). These follow directly by the same factorial expectations with the tilt, without moment control. At a fixed date a few histories with large D can dominate C. At a fixed size the first hitting date is itself random and one instead observes the contributions of the normalized shares.

## A uniform moment argument for the fixed-date means

Use the pre-operation filtration and mark classes in the [stopped bound](contact-moments.md). Write h for the same three positive Perron weights including the extended weight at a mismatching input. In particular \(h_1>h_0>h_2\). This follows since the two ordered probabilities \(r_s,t_s\) both increase strictly with the high probability, and expected h-output on the reference law is \(r_s[(1-\lambda)h_0+\lambda h_1]+t_s h_0\). For this proof give *every* J weight \(h_s\) according to its input. Give each W-only weight \(b/H\) and each R-only weight \(b a_s^{(R)}/(H A)\), using the expected viable outputs \(a_s^{(R)}\) of a nonwriter with a reader and \(A=a_0^{(R)}<1\). Bare carriers have weight zero. Let Y be their total, b a sufficiently large fixed number.

Fix \(0<\epsilon<1\), \(F=H^{1+\epsilon}\). Stop at \(\sigma\), the first census with \(J>F\) or either single group above \(B_W F, B_R F\) respectively. As in the stopped calculation, the probability to exit for a single group before or at the J exit by t is exponentially small in F up to a factor \(O(t+1)\). Use the same constants with b there replaced by 1 and \(F\ge H\) in the binomial estimates. We first control the weighted stopped process.

For one step before this stop, compare to a provisional law where all viable tickets are seated, reserved tickets retain the ordinary rules, and pooled children see only blanks. In that provisional law independent parents give independent bounded weight increments (the total weights of their children). The following estimates hold conditional on the current state.

* Each J gives expected weight at most \(\rho h_s+O(b/H)\). A disagreeing pair can only lower the expected weight of its reserved descendants, and weight paid to a single child is \(O(b/H)\).
* W-only has nominal mean factor g as a single, R-only factor A as a single (its reserved mark is a blank). An acquired complete pair can add \(O(1/H)\) in absolute expected weight per parent. A change between single groups can add \(O(b/H^2)\) at most. Choose b large enough that both mean factors including this extra output are below \(\rho\) for large H.
* A bare parent's expected contribution is \(O((1+b)/K)\), including simultaneous acquisition.

Thus the conditional provisional mean is at most \((\rho+c/H)Y+c\). The r-th moment for integer \(r\ge1\) is at most
\[
        (\rho^r+c_r/H)Y^r+c_r(1+Y^{r-1}).
\]
Indeed the distinct-parent products are bounded by the r-th power of the mean. Each repeated parent's higher moments are bounded by a constant times its mean by boundedness. Group the remaining products by their at most \(r-1\) distinct parents.

Transfer this estimate to the actual law. Except on an event of conditional probability \(e^{-\Omega(K)}\) there are at least a constant times K free places after reservation, with all deliveries seated. This follows by concentration of the at-most-one deliveries of nonreaders and \(O(F)=o(K)\) possible deliveries from readers. Conditional on the provisional outcomes, any specified pooled child has probability \(O(F/K)\) to encounter a nonblank. In the expansion of the r-th power, each product involves at most r children. A mark change multiplies any positive weight by at most a constant independent of H, and a zero weight remains zero. Hence the factor on the conditional expectation of each provisional product is at most \(1+O_r(F/K)\), by a union bound. Even in the exceptional case actual weight is at most \(O(K)\). Taking \(Y'_u=Y_{u\wedge\sigma}\), we obtain
\[
 E[(Y'_{u+1})^r]\le(\rho^r+c_r H^{-1+\epsilon}) E[(Y'_u)^r]
             +c_r(1+E[(Y'_u)^{r-1}]).
\]
The inequality also covers a frozen state because \(\rho>1\). Starting bare, induction on r gives \(E[(Y'_u)^r]\le C_r\rho^{ru}\) through t. Indeed the relative multiplicative overhead is bounded by \(\exp(O_r(t H^{-1+\epsilon}))\) and the rescaled lower-moment forcing is summable. Consequently the chance of crossing the J boundary by t before a single group exit is \(O_r(H^{-r\epsilon})\) by the terminal stopped moment, since \(Y_\sigma\) then exceeds a positive constant times F. These estimates hold for every fixed r, so the stopping probability decays faster than any inverse polynomial.

Finally consider one new cumulative contact increment \(X_{u+1}\) before the stop (including reads at the endpoint). Conditional on viable tickets, reservations and their acquired circuits, let B be the number of pooled complete tickets. Among the free positions at most \(J_u\) carry marks of complete origins. On the high-probability placement event, the order-k falling-factorial moment is bounded by \(C_k(B J_u/K)^k\) for fixed k, by the hypergeometric factorial moments. Before conditioning on those tickets, \(E_u B^k\le C_k(1+Y_u^k)\) by the provisional independent-child-weight argument, since every provisional complete ticket has a positive weight bounded below. Using \(J_u\le C Y_u\) and the moment estimate gives
\[
 E[X_{u+1}^r{\bf1}_{u<\sigma}]
 \le C_r\sum_{k=1}^r K^{-k}\rho^{2ku}+ O(K^r e^{-c K}).
\]
Taking r-th roots and summing over \(u<t\) gives a bounded quantity by geometric growth and \(\rho^t=O(H)\). Minkowski's inequality therefore bounds the r-th moment of the stopped cumulative count uniformly. The trivial bound \(K(t+1)\) and superpolynomially small exit probability remove the stop for each fixed moment. This gives the required uniform integrability. The estimate does not control a calendar time taken arbitrarily far beyond this window, growth approaching one with K, or alternative routing.
