# E3b · Sign of the departure from thermodynamic length

Post hoc extension after running the first finite-path code. A short console diagnostic for the three E3 input laws at \(z=0,10^{-12},.5,2,5,20\), \(M=2,4,16,256\) showed that \(M C_M\) for \((.97,.01,.01,.01), z=2\) rises across the first two step counts and then drops (about .783746, .823074, .819187, .811299). Other cases approached their limit from below throughout this diagnostic. The minimum cost itself still decreases. Leading order alone cannot explain the change of sign.

Candidate correction, derived before the following tests, in the notation of [E3](../../docs/theory/finite-work.md). For the constant-speed Fisher arc \(x(t)\) between the tilted start and uniform end,
\[
 C_M=\beta L^2/(2M) - \frac{\beta(2\beta-1)}{12M^2}
             \int_0^1\sum_i\dot x_i^3/x_i^2\,dt + O(M^{-3}).
\]
The edge expansion about its first endpoint suggests this form. It still requires justification that displacing the optimizing path cannot change this order. Try an energy comparison on the square-root sphere.

With one high state and \(d-1\) equal smaller probabilities, the Fisher arc lies in a two-coordinate plane of groups. If \(q\) is the starting probability of the high state after tilting, the cubic integral should be \(L^2\ln[(1/d)(1-1/d)/(q(1-q))]\). It changes sign at \(q=1-1/d\) when \(d>2\), i.e. \(z_*=\ln(P_1/P_2)/(2\ln(d-1))-1\). For E3's four-state case expect a positive critical exponent near 1.08. Test \(z=z_*-.2,z_*,z_*+.2\) and the E3 cases through \(M=512\). Add independent non-symmetric five-state examples and other group sizes. Check the sign of the asymptotic coefficient against computed departures and the decay of residuals before floating-point cancellation takes over. At the sign boundary check whether a higher-order effect remains. Verify sign reversal on a distinct asymmetric law selected before calculation, \(P=(.92,.02,.02,.02,.02)\), at \(z=.1,1\). Use higher precision on selected cases and an independent minimization check to protect the result against solver error. No claim about finite dissipative systems in general.
