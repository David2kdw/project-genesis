# Independent calculations for two stopping times

[The stochastic limit](saddle.md) · [Discounted durations](discount.md) · [Scalar outputs](../../results/saddle/scalar.csv) · [Graph survival](../../results/critical_graphs/survival.csv)

The two clocks are the first crossing of a fixed low activity level and the final loss of activity. They share the same leading diffusion passage on the homogeneous critical scale. A low crossing in a heterogeneous system need not be permanent. Several calculations below concern the limiting scalar process alone. Agreement there does not validate its transfer to a particular finite system.

## Backward equations on the line

For \(dX=(\lambda-X^2)\,dt+dW\), let \(H\) denote duration from x to the exit at \(-\infty\), \(m=E_xH\), \(v=\mathrm{Var}_x H\), \(u_s=E_x e^{-sH}\). The generator \(\mathcal L\) satisfies
\[
 \mathcal L m=-1,\qquad \mathcal L v=-(m')^2,\qquad \mathcal L u_s=s u_s.
\]
These follow from the transform or from the equations for the first two moments. For \(p=m'\), \(b=v'\), \(r_s=-(\log u_s)'\) this gives
\[
 p'=2(x^2-\lambda)p-2,\qquad b'=2(x^2-\lambda)b-2p^2,\qquad
 r_s'=2(x^2-\lambda)r_s+r_s^2-2s .
\]
[The solver](../../genesis/passage_law.py) integrates these first-order equations **backwards**, so the rapidly growing homogeneous solution in the right tail is damped. We need the integrals from \(-\infty\) to the chosen start. Simultaneously accumulate integrals from the right, then subtract from totals. For each derivative use inverse powers \(a_i/x^i\) at both ends with \(a_0=a_1=0\) and \(a_2=1,0,s\) respectively. Matching \(x^{-h}\) gives for \(h\ge1\)
\[
 a_{h+2}=\lambda a_h-\tfrac12(h-1)a_{h-1}
         +\begin{cases}
              0& p,\\
              \sum_{i+j=h}p_i p_j& b,\\
              -\tfrac12\sum_{i+j=h}r_i r_j& r_s.
           \end{cases}
\]
The code uses truncated asymptotic series and DOP853, radius 13, order 18, relative tolerance \(2\,10^{-11}\). A repeat at radius 19, order 23 and \(4\,10^{-12}\) changes the six variance estimates by less than \(8\,10^{-11}\) and the twelve transforms by less than \(3\,10^{-13}\). This is numerical sensitivity, not a rigorous error enclosure. H4 tested \(\lambda=-1,0,0.5\) at the entrance and at zero, \(s=0.1,0.5\). Strong barriers and rare tails need separate methods.

The means are also checked by the squared-Airy expression ([HS21](../../literature/notes/density.md)), symmetry identity in H4, and quadrature. In the two-dimensional integral for the mean set \(w-y=t^2\) and integrate the midpoint variable analytically up to the allowed limit. The result is
\[
 m(x)=2\sqrt{2\pi}\int_0^\infty e^{-t^6/6+2\lambda t^2}
       \tfrac12\operatorname{erfc}[-\sqrt{2}\,t(x+t^2/2)]\,dt .
\]
At the entrance the erfc factor including the half is 1. The code integrates to 6, where the omitted mass at these parameters is negligible by the decreasing exponential and its slope. The primary ODE means differ from the analytical references by at most \(5.2\,10^{-12}\) on this grid.

## An independent chain and a survival probability

[The second solver](../../experiments/passage_chain.py) approximates space on \([-R,R]\) in steps h, with absorbing lower end and reflecting upper end. At x put \(z=2h(\lambda-x^2)\). Down and up rates are
\[
 l=\frac{z}{2h^2(e^z-1)},\qquad r=l e^z ,
\]
with the removable value at zero. At the top suppress the upward jump. This matches drift in the interior with local variance tending to 1 at fixed x. The down-passage transform g from a given site to its lower neighbor satisfies \(g=l/[l+s+r(1-g_{\rm above})]\) by first-jump conditioning. March downwards, preserving the deficit \(1-g\) directly. By the strong Markov property transforms multiply along the route. Differentiating the recurrence, the step mean and variance satisfy
\[
 m=(1+r m_{\rm above})/l,\qquad
 v=m^2+(r/l)(v_{\rm above}+m_{\rm above}^2).
\]
Moments add across the steps in these two coordinates. Add time \(R^{-1}+\lambda/(3R^3)+\lambda^2/(5R^5)\) for each omitted outer segment by expanding deterministic descent, ignoring residual tail variability and reflection error. Refining the mesh from 80 to 320 intervals per unit and R from 24 to 56 reduces the maximum discrepancies in mean, variance and transforms respectively from \(2.56\,10^{-4},8.93\,10^{-4},2.91\,10^{-5}\) to \(1.85\,10^{-5},5.60\,10^{-5},2.37\,10^{-6}\) or smaller. Refinement changes both approximations together.

For survival in H4b, let \(U(z)\) be that chain transform including the deterministic shift. The Laplace transform of its CDF is \(U(z)/z\). Invert by a Fourier series of the discounted, periodized CDF. At \(0<t<P,\ \alpha=.75\) this amounts to summing
\[
       \frac1P\sum_{j=-N}^N e^{z_jt}U(z_j)/z_j,\qquad
       z_j=\alpha+2\pi i j/P .
\]
The infinite series adds images at \(t+iP,\ i\ge1\) weighted by \(e^{-\alpha iP}\), so the extra CDF mass is at most \(1/(e^{\alpha P}-1)\). The columns ending in “check” in the original forecast give the absolute envelope of the upper half of the **included** nonzero frequencies.

A later [truncation check](../../experiments/passage_accuracy.py) also addresses the omitted frequencies. At fixed real part \(\alpha\), each down-passage transform has nonincreasing modulus as a function of absolute frequency. Indeed on the transient segment above the target the resolvent is that of a reversible finite birth-death chain killed through its bottom site. The transform from that bottom site is l times the corresponding diagonal resolvent entry. Symmetrization and the spectral theorem express it as a positive combination of \(1/(a+i\omega)\) with \(a>0\) including the shift. In the squared modulus the real cross terms are proportional to
\((ab+y)/[(a^2+y)(b^2+y)]\), decreasing in \(y=\omega^2\). The same monotonicity holds for products. One first step also gives the bound \(l/|\omega|\), since the diagonal spectral weights sum to one and all other factors have modulus at most one. Hence if \(p=|U(z_N)|,\ C=lP/(2\pi)\) using the down rate at the start, the absolute error from omitting the two frequency tails is at most
\[
       \frac{e^{\alpha t}}{\pi}\int_N^\infty\min(p,C/x)\frac{dx}{x}.
\]
This is an exact-arithmetic inequality on the fixed chain. [Its evaluation](../../results/critical_graphs/inversion.csv) uses floating point for p. At \(t=8,P=36,N=1152\) the estimated bound for the center is below \(1.2\,10^{-15}\), with the image bound below \(1.9\,10^{-12}\). The actual change in survival between the last two mesh and radius choices is much larger, about \(1.3\,10^{-6}\). None of these estimates bounds the error of the diffusion approximation for the discrete users.

## Microscopic noise controls

Keep every sampled count trajectory unaltered. With K sites and overlap sampled without replacement, let V be viable count, F first coverage and E extra coverage. Let \(P=E[V\mid\mathcal F_t]/K\) and \(\eta\) be retry probability. The respective exact conditional centers, exposing the variables in that order, are
\[
 KP,\quad K(1-(1-1/K)^V),\quad
 (K-F)(1-(1-\eta/K)^{V-F}).
\]
The last expression integrates out the number of retries. Denote centered counts by tildes. Use
\[
 Z=S'(P)\widetilde V+
 (1-\eta e^{-P})e^{-\eta(P-1+e^{-P})}\widetilde F+\widetilde E .
\]
Both weights are fixed by the old state. Conditional expectation of Z given that state is zero. The weights linearize the occupancy rule. Accuracy of this linearization affects only variance.

Let \(x=z_t/(L\epsilon)\) in the notation of H4, \(Q=D/\epsilon\). Each step up to and including the first low crossing contributes the following to the mean and transform controls respectively, with the first update indexed \(t=0\):
\[
 \frac{Q\,m'(x) Z}{K(1+\beta)L\epsilon},\qquad
 \frac{e^{-s(t+1)/Q}u_s'(x) Z}{K(1+\beta)L\epsilon}.
\]
The [native sampler](../../experiments/saddle.cpp) tabulates the derivatives times \(1+x^2\) on an equally spaced grid in \(x/(1+|x|)\), with 8192 bins. The mean derivative uses direct quadrature and the transform derivative uses the backward solution. Subtract the sums from the corresponding sample estimates. For a final extinction transform, first multiply the second sum by \(\exp[-s C_{\rm end}\log K/Q]\). All of these adjustments have zero expectation by conditioning on the pre-step history, since the event of taking this step before having crossed is predictable. For fixed K, expectations can be summed because increments are bounded and expected lifetime is finite. A safety timeout rejects an entire run and was not used to censor these samples. Finite precision can affect centering. We also compare with [enumerated small populations](../../experiments/saddle_exact.py), and separately compare raw estimates and the sample controls to their predicted zero means. Do not use the adjusted durations as individual lifetimes.
