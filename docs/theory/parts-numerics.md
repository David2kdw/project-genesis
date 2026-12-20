# Sampling many access classes and computing a nonstationary clock

[Physical law](growing-parts.md) · [Test design](../../research/design/H-parts-test.md) · [Checks](../../results/parts/)

## Avoiding a dense table of assignments

In [parts_kernel.cpp](../../experiments/parts_kernel.cpp) there are h kinds of user. A previous occupied position supplies a usable record precisely when its part differs from that of the user assigned to the position. Each old site is used at most once. With K positions, current counts \(x_i\), old counts \(v_i\) and \(M=\sum v_i\), mark M of the K destination slots uniformly, **without** a part label. Rows index current parts and a final unused row of size \(K-\sum x_i\). The numbers \(u_i\) of marked slots in the ordinary rows are sequential hypergeometric draws. Conditional on these counts, match the M marked slots by a uniform permutation to the M old objects in columns of sizes \(v_i\). Only matched edges from row i to column i must be removed.

It is unnecessary to store or draw the whole table. Start with \(A=B=L=M\). At stage i, A counts the slots in the remaining rows, including unused, B the objects in the remaining columns, and L the edges between these two sets. In the remaining rectangle the L edges are a uniform partial matching, conditional on the previous counts. With \(u=u_i\) and \(v=v_i\), sample
\[
 a\sim {\rm Hyper}(A,u,L),\qquad b\sim {\rm Hyper}(B,v,L),\qquad
 d\mid a,b\sim {\rm Hyper}(L,a,b),
\]
where the arguments are population, number of successes and draws. The first two are independent. Record \(u-d\) usable marks. Continue with
\[
                    (A-u,\ B-v,\ L-a-b+d).
\]
Zero-size rows and columns need at most one nontrivial draw. For the inductive argument, condition on row mark counts and reveal only the previous a,b,d values. These observations are invariant under **separate** permutations of slots in all remaining rows and objects in all remaining columns. These permutations act transitively on partial matchings of the given size. The conditional remaining matching is therefore uniform. Equivalently its two endpoint subsets are uniform and independent, followed by an independent uniform bijection. This yields the three draws and preserves the assertion after deleting the row and column. Observing identities of unmatched endpoints would break the simple conditioning argument.

The routine uses linear space and a linear number of distribution calls in h per time step, in addition to the total placement operation. Conditional on usable counts the ticket draws are independent by class. The [blind placement kernel](../../experiments/blind.hpp) draws the seated total, followed by an exact-in-law uniform subset of viable tickets. A new user inherits its ticket's part. This reduction changes computational cost without replacing the process by its deterministic or Gaussian limit. Numerical sampling routines still use finite precision.

[parts_audit.py](../../experiments/parts_audit.py) compares the recurrence evaluated by rational enumeration with an independent enumeration of every old permutation at six small pairs of layers. They agree. With 65,536 single-step draws per fixture and retry rule the maximum empirical total variation distance to the contact law is .00985 or less. For the tested joint ticket total and new counts the maximum is .02510 or less. See [tiny.csv](../../results/parts/tiny.csv) for support sizes. These are diagnostic distances, sensitive to support size, with no implied uniform tolerance on untested states.

## Angular formulation

Each [forecast](../../genesis/parts.py) has lag penalty \(U(t)=u_0+u_1(1-e^{-rt})/r\) with the continuous value \(u_0+u_1t\) at \(r=0\), including constant and zero penalties. All are nonnegative here and the scalar gap coordinate is zero. For
\[
                dX=(-X^2-U(t))dt+dW,\quad X_0=0
\]
put \(z=\arctan X\). Itô's formula gives drift
\[
 b(z,t)=-\sin^2 z-U(t)\cos^2 z-\sin z\cos^3 z
\]
and diffusion coefficient \(\cos^2 z\) multiplying dW. At either endpoint the drift is −1 with zero volatility. Use the whole angular interval, absorb at \(-\pi/2\), and allow only inward motion from \(+\pi/2\). This choice avoids the original idea of testing an artificial cut at a large finite X.

In [parts_clock.cpp](../../experiments/parts_clock.cpp), use \(2m\) intervals, \(\ell=\pi/(2m)\), each site except the absorbing endpoint retaining transient mass. At a fixed midpoint in time take \(\mu=b/\ell\) and \(d=\cos^4 z/(2\ell^2)\). Local exponential fitting gives down rate \(\mu/(\exp(\mu/d)-1)\) and up rate equal to the down rate plus \(\mu\), both d for zero drift. At \(d=0\) or \(|\mu|>48d\) the implementation uses the one-direction rate \(|\mu|\), discarding the exponentially small opposing term. The transient generator Q acts on test functions. Start the forward column p at the center.

For the first **two** whole time intervals take two implicit Euler half steps per interval. For each subsequent interval of size h freeze Q at the midpoint, take \(\xi=1-1/\sqrt2\) and solve twice using the same tridiagonal factors:
\[
 y=(I-\xi hQ^\top)^{-1}p,\qquad
 p_{\rm new}=(I-\xi hQ^\top)^{-1}[p+(1-\xi)(y-p)/\xi].
\]
This is second-order singly diagonally implicit Runge–Kutta for a fixed Q. Freezing at midpoint accounts for the time dependence to second order for the regular finite-dimensional problem. Positivity of every step does not follow from that order. Record the most negative mass and any increase in survival. Integrate survival, twice time times survival, and discounted survival by the trapezoid rule to get the mean, second moment and the transform via \(1-s\int e^{-st}\Pr(T>t)\,dt\). Stop at 96 units or fill with zero after mass falls below \(10^{-13}\). For the true diffusion the tail mean beyond a given t is bounded by survival there times the **zero-penalty mean from the upper entrance** by the Markov property and comparison. Small numerical remaining mass alone does not certify the true survival.

The [58 distinct clocks](../../results/parts/numerics.csv) use \((m,1/h)=(160,120),(512,320),(1536,640)\). No negative mass was recorded. The largest survival increase was below \(3\times10^{-14}\) and terminal mass at 96 below \(2.3\times10^{-12}\). From the middle to the final grid the maximum absolute changes over clocks were .000352 for mean, .000652 for variance, .000174 for either transform and .000723 for survival at time 1. For 34 constant-penalty cases with penalty at most 4 the largest difference in mean against the [independent scalar integral](../../genesis/passage_law.py) declined from .000866 to .0000233. These comparisons vary time and space together. They are sensitivity diagnostics, without a certified discretization error.

## Independent path comparison

Write \(dY=V\,dt,\ dV=-U(t)Y\,dt+Y\,dW\) starting at \(Y=1,V=0\). Until Y first vanishes, \(V/Y=X\) since Y has finite variation. Y and V cannot vanish together. The determinant of the two solutions from the two basis vectors has zero differential and starts at 1. Therefore at a first zero the derivative V is strictly negative and the ratio diverges to \(-\infty\). The [second solver](../../experiments/parts_clock.cpp) takes a half linear step of Y, updates V using the midpoint Y, Brownian increment and midpoint penalty, then takes the other half step of Y. Detect first zeros by linear interpolation in each half. Coupled coarse paths use the sum of two fine increments and a single coarser step. This scheme can miss continuous crossings. Compare capped means to the survival integral through the same time 32, and occupancy at times .25 through 8, reporting censoring rather than deleting survivors.

For each of eight clocks, [16,384 independent pairs](../../results/parts/oscillator.csv) use fine spacing 1/256. Among the 56 summaries, the two discrepancies exceeding 1.96 Monte Carlo SE both come from clock 7 (one visit, four parts per cube root of capacity). The capped mean is 2.24 SE above prediction and survival to 1 is 2.55 SE above. Some near-certain events have zero empirical SE. They receive no standardized score.

A [selected check](../../research/design/H-oscillator-repeat.md) used fresh increments, 262,144 pairs, spacing 1/1024 and angular grids up to \(m=6144\) with 2,560 time steps per unit. Relative to that finest grid, the two discrepancies became −1.41 and −1.57 SE ([repeat](../../results/parts/repeat.csv)). The two comparisons on a given set of paths are correlated. This reversal does not prove correctness of either solver. No original forecast was replaced.
