# Forecasting individual rounds in the presence of failures

[Question](../../research/design/G-time.md) · [Growth law](assembly.md) · [Window theorem](public-use.md) · [Implementation](../../genesis/passage.py)

For either of G's matched-placement first-hit scales, at round k the approximation to the cumulative probability is
\[
             \Pr(D\ge x),\quad x=m/\rho^k,
\]
where m is the actual integer target. \(D=0\) with probability \(e^{-\Lambda}\). There is no conditioning on eventual success. In log time a one-round offset does not shrink, and an interpolation through the median does not determine this curve. We need many such probabilities while avoiding an arbitrary replacement of D by a fitted positive density.

For fixed supercritical parameters and \(m=\lceil z\sqrt K\rceil\), the **supremum** over integer k of the absolute difference between this prediction and the finite hit CDF tends to zero. Otherwise take a violating subsequence, pass to a converging lattice phase and take \(k-\lfloor\log_\rho\sqrt K\rfloor\) constant or diverging to one side. The first case contradicts the window law and absence of positive atoms. The lower tail contradicts monotonicity and convergence at a sufficiently early fixed offset. The upper tail contradicts the corresponding lower bound and the eventual-hit limit. The same proof applies with centering at \(\log_\rho m\) for the smaller threshold of G1. This gives no rate at the capacities studied.

## An inversion with a finite smoothing interval

Write \(X=D/x\) and \(Y\) for an independent sum of r uniforms on \([-w/r,w/r]\), \(0<w<1/2\). For \(b=1-w,1+w\) and \(a=-w\), take the L-periodic continuation of \(e^v{\bf1}_{a\le v\le b}\), with \(L\ge3\), and call it \(g_b\). Then
\[
 \Pr(X+Y\le b)
 \le E[e^{-(X+Y)} g_b(X+Y)]
 \le\Pr(X+Y\le b)+e^{-L}.
 \tag{1}
\]
The central interval covers the lower support. Periods to the left are impossible. Each other contributing point receives a weight \(e^{-nL}\le e^{-L}\), and the shifted intervals are disjoint. Endpoints have zero probability even if D has atoms. Moreover
\(\Pr(X+Y\le1-w)\le\Pr(X<1)\le\Pr(X+Y\le1+w)\).

Let \(s_k=1-2\pi i k/L\) and \(\Phi(s)=E e^{-sD}\). Fourier expansion of the middle term of (1) gives
\[
 \sum_{k\in\mathbb Z} c_k(b)\Phi(s_k/x),\qquad
 c_k(b)=
 \frac{e^{s_k b}-e^{s_k a}}{Ls_k}
 \left[\frac{\sinh(s_k w/r)}{s_k w/r}\right]^r.
 \tag{2}
\]
One may first use Cesàro sums for the bounded periodic extension, then pass to the absolutely convergent expectation series. The transform of the noise supplies the power in brackets. Use complex conjugacy for negative frequencies. Since \(|\sinh(A+iB)|\le\cosh A\) for real A,B and \(|\Phi|\le1\), truncating at \(|k|\le N\) incurs absolute error at most
\[
     E_F=\frac{e^{1+w}+e^{-w}}{\pi r}
     \left(\frac{rL\cosh(w/r)}{2\pi w N}\right)^r.
 \tag{3}
\]
This uses the integral bound on the tail of \(k^{-1-r}\). Thus if the two computed sums are \(S_-,S_+\) with an additional absolute transform error at most \(E_I\) in either sum, the desired probability lies between
\[
    1-S_+-E_F-E_I,\qquad
    1-S_-+E_F+E_I+e^{-L}.
 \tag{4}
\]
Intersect with \([0,1-e^{-\Lambda}]\) and use monotonicity in calendar round. The interval width includes the effect of the deliberately bounded smoothing. Estimating the unknown density near the threshold is unnecessary.

## Control of the generating function recursion

Using \(h_i=EH_i\) and \(h^{(2)}_i=EH_i^2\), conditioning on one generation yields
\[
 (\rho^2 I-M) h^{(2)} = 2(t_i)_{i=0,1}h_0[(1-\lambda)h_0+\lambda h_1].
\]
Only two-ticket operations produce the cross term. This system has a unique solution since \(\rho^2>\rho\). With \(\nu_{ji}\) denoting arrival intensities before survival thinning, the mean of D is \(\sum\nu_{ji}\rho^{-j}h_i\) and its variance is \(\sum\nu_{ji}\rho^{-2j}h^{(2)}_i\). Both are geometric sums.

For each frequency recur on complex arguments \(t_j=s_k\rho^j/m\). Start at a sufficiently early integer \(j_0\le0\) with \(v_0=\rho^{j_0}/m\). For all \(j\le j_0\) replace each \(1-\psi_i(t_j)\) by \(h_i t_j\), so the three arrival lags have closed initial sums, including the infinite past. Impose \(v_0 |s_N|^2\max h_i\le2\), making the approximated \(\psi_i\) lie in the closed unit disk. For later arguments use the exact branching recursion and update each geometric lag \(L_a(t_{j+1})=a[f(t_j)+L_a(t_j)]\), where f is its input. This reuses all earlier steps at the next calendar round.

In exact arithmetic the initial transform error for type i is at most \(h^{(2)}_i|t_j|^2/2\) by the exponential Taylor remainder on the closed right half-plane. The branching generating functions preserve the closed unit polydisk and componentwise errors are multiplied by at most M there, by telescoping the products. Since \(Mh=\rho h\), for every j the component error is at most
\[
       \tfrac12\max_i(h^{(2)}_i/h_i)\;h_s\; v_0 |s_k|^2 \rho^j/m
\]
for component s. The same bound holds for the earlier linearized arguments by monotonicity of their lengths. The exponent of the final Poisson transform has nonpositive real part in both evaluations. Exponentiation there is 1-Lipschitz. Summing the delayed component errors at round j therefore gives
\[
 E_I=\tfrac12\max_i(h^{(2)}_i/h_i)\ E[D]\, v_0\,(\rho^j/m)
       \max_{b=1\pm w}\sum_{|k|\le N}|c_k(b)|\,|s_k|^2
 \tag{5}
\]
as an upper bound on the absolute propagated error of each sum. These are real-arithmetic bounds. Standard floating-point calculation, including the eigenproblem, complex functions, and sums, adds unbounded-by-this-analysis rounding error. The inversion is checked against simple laws, changed starts and resolutions, and an independent branching draw. There is no assertion of formally certified machine intervals.

## A separate stochastic check

[Check code](../../experiments/passage_check.py) simulates independent Poisson arrivals and an unrestricted two-type branching census \(Z_n\) of **all** matched carriers in the limiting comparison, including doomed ones. Use the projection \(D_n=\rho^{-n} Z_n h\), with no credit for future arrivals. Conditioning at n, the unresolved variance from living families is \(\rho^{-2n}E Z_n(h^{(2)}-h^{\circ 2})\). Future independent contributions have second moment at most
\[
 \rho^{-2(n+1)}\{\nu_* h^{(2)}+(\nu_* h)^2\},\qquad
 \nu_*=\sum_j\nu_{j\cdot}.
\]
For this loose bound count **all** matched arrivals with the earliest possible future discount. The first unresolved component has conditional mean zero, so adding these expressions bounds \(E(D-D_n)^2\) by U. For any \(d_0>0\)
\[
 \Pr(D_n\ge x+d_0)-U/d_0^2
 \le\Pr(D\ge x)\le
 \Pr(D_n\ge x-d_0)+U/d_0^2 .
\]
The Dvoretzky–Kiefer–Wolfowitz bound, with a union bound across the three rules, controls the sampling uncertainty in the two outer empirical curves at all x at once. The shifted bound can be wide near zero. Report the unshifted discrepancy too. This exercise checks two implementations of the comparison process. Only the separately simulated finite K placement histories test the approximation itself.
