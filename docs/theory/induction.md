# Starting the contrast clock at zero

[H2 model](audience.md) · [Retrospective question](../../research/design/H-induction.md) · [Independent check](../../results/induction/)

The limit calculations give simple decision profiles at increasing capacity. Can the initial transient explain some of the poor finite predictions? Keep the **same statistic, cut and candidate model** and change only its forecast. Use the linear contrast process started at its actual balanced initial condition instead of its late growing mode or stationary lag covariance. In order K comparisons the finite-time noise and the finite population boundary can also matter. This is an approximation to the score distribution. No smaller uniform error in the exact likelihood is claimed.

Let q equal \(r^{-2}\) in the growing case, one for the stabilizing case. Define
\[
 w=\frac{b\delta J}{\sqrt{K\sum_{j=0}^{T-1}q^{2j}}},\quad
 Y_{t+1}=Y_t+C Y_{t-1}+\sqrt D\,\epsilon_{t+1},\qquad
 Y_{-1}=Y_0=0 .
\]
Here Y and ε have k−1 coordinates, with all innovations independent standard normal. In (1) of H2 the mean aggregate load shift is \(b\delta y_t\cdot y_{t-1}\). Replacing \(\sqrt K y_t\) by \(Y_t\), linearizing seated occupancy, and keeping aggregate noise Gaussian and independent gives the alternative score
\[
               X=Z+w\sum_{t=0}^{T-1} q^{T-1-t}Y_t\cdot Y_{t-1},
               \qquad Z\sim{\cal N}(0,1)\text{ independently}.       \tag{1}
\]
The comparison against zero preference uses a standard normal score. The mean-only alternative replaces the quadratic sum by its expectation. The first two terms in (1) are exactly zero because at least one layer still has zero contrast.

## Computing a distribution without simulating the surrogate

For a single contrast direction let the conditional transform of all future quadratic terms given the present pair x,y have the form
\(\exp[g+(A x^2+2 B x y+H y^2)/2]\).
The terminal coefficients are zero. For the term at time t put \(v_t=w q^{T-1-t}\). Integrating the next Gaussian \(x+C y+\sqrt D\,\epsilon\) and adding \(z v_t x y\) to the exponent gives the backward recursion
\[
 \begin{aligned}
   d&=1-DA,&
   g'&=g-\tfrac12\log d,\\
   A'&=(A+2B+D B^2)/d+H,&
   B'&= C(A+B)/d+z v_t,&
   H'&= C^2 A/d .
 \end{aligned}                                                   \tag{2}
\]
For the characteristic function take \(z=i\theta\). The conditional transform at any fixed state is bounded by one in absolute value. Its quadratic real part must therefore be nonpositive on the full state space. In particular \(\Re d\ge1\), so each logarithm in (2) uses the continuous branch from 1. At zero initial conditions the transform in (1) is
\(\varphi_X(\theta)=\exp[-\theta^2/2+(k-1)g]\).
Differentiating twice at zero gives the mean and variance. This takes linear work in T per frequency with constant auxiliary storage and does not involve simulating a population. A dense check builds the quadratic form in the independent increments. For its single-direction eigenvalues \(\lambda_j\) the transform before the observation noise is \(\prod_j(1-2i\theta\lambda_j)^{-(k-1)/2}\), taking individual logarithms.

At a fixed cut c the CDF is
\[
             \frac12-\int_0^\infty\frac{\Im(e^{-i\theta c}\varphi_X(\theta))}
                                            {\pi\theta}\,d\theta .
\]
For example this follows by integrating the Fourier transform of the independent Gaussian and averaging over the quadratic shifts. Near zero the integrand is bounded by the first absolute moment plus \(|c|\), divided by π. Above 10 the Gaussian factor bounds the integral by \(e^{-50}/(100\pi)\). Use Gauss–Legendre integration up to 10 and compare to half as many nodes. This comparison is a numerical check, not a certified discretization bound.

At T = 3 one term survives in the sum and its mean is \(wD(k-1)\). The variance of the score is \(1+3w^2D^2(k-1)\). At large times in a growing system the leading part of (1) is the H2 normal plus a scaled chi-square. A mean-only correction can grossly overstate accuracy there. In a stabilizing system the sum averages products with finite correlation length. Its additional variance may be small and can be of the same order as other errors of this calculation. In particular the observation noise is held fixed, even after a change in the aggregate density, and all nonlinear changes of the contrast dynamics are absent. Gaussian labels need not stay positive or respect their physical upper bounds. The [fresh comparison](../../results/induction/) includes cases with serious distributional errors even when the forecast probability of crossing a particular cut is accurate.
