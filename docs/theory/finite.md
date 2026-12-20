# Finite cohorts and the extinction calculation

## Assumptions and units

Time is counted in replacements. Each existing carrier independently chooses one of two responses, with probability p of a match conditional on the common context and record. There are n carriers and K exchangeable slots. A matching action supplies intensity H, a mismatch supplies L. Think of these as expected numbers of claims, not physical energy. The model specifies no material chemistry. A common resource limits occupancy to one carrier per slot. Each claim attempts to fill a uniformly random slot and expires at the end of a visit. Conditional on actions, the total number of attempts is Poisson with mean A equal to their total intensity. Concurrent multiple claims are resolved by one uniformly chosen winner among them.

Poisson splitting gives K independent counts with mean \(A/K\). Equivalently the joint generating function factors as
\(\exp[A(\sum z_i/K-1)]=\prod_i\exp[(A/K)(z_i-1)]\).
A slot is occupied with probability \(1-\exp(-A/K)\). With several types, each occupied slot independently draws a label with probability equal to that type's **fraction of intensity**. This follows by conditioning on the attempts at the slot. Any independent transmission change can be composed with this categorical draw. This argument depends on the mixing and competition assumptions.

## One-type kernel

With one sign and one context, positive states are \((n,j)\) where \(j=G,B\) and \(1\le n\le K\). An empty initial sign uses \(p=u\) for the first renewal. Subsequently \(p_G=u+(1-u)x,\ p_B=u(1-x)\). Sum over correct counts \(c\sim\mathrm{Bin}(n,p_j)\). Define
\[
A_c=Hc+L(n-c),\quad
Q_c(m)=\Pr\{\mathrm{Bin}(K,1-\exp(-A_c/K))=m\}.
\]
After both writing error and environmental reversal, the next record is good with probability
\(a_c=\alpha+(1-2\alpha)Hc/A_c\), \(\alpha=q+e-2qe\).
For uniform action writing replace \(Hc/A_c\) by \(c/n\), and for external refreshed signs by one. The record is drawn **before** the slot competition, independently of winners conditional on c. The substochastic transition matrix has, for \(m\ge1\),
\[
T_{nj,mG}=E_c[Q_c(m)a_c],\quad T_{nj,mB}=E_c[Q_c(m)(1-a_c)] .
\]
The two factors generally covary through c. Multiplying their marginal expectations changes the model. With no further seeds or outside causes of extinction, the time-t survival probability from a fresh count n is
\(\rho_n T^{t-1}\mathbf 1\), where \(\rho_n\) is the empty-record first renewal restricted to positive counts.

Two checks avoid using the matrix. For initial p and n the zero mass and expected occupied fraction are
\[
\Pr(N'=0\mid n,p)=[p e^{-H}+(1-p)e^{-L}]^n,\qquad
E[N'/K\mid n,p]=1-[p e^{-H/K}+(1-p)e^{-L/K}]^n .
\]
These follow by averaging \(\exp(-sA_c)\) for \(s=1,1/K\).

## A caution on limits

With at most K carriers and output bounded above by H, every occupied step has probability at least \(e^{-KH}>0\) of total loss, regardless of the entire past. Therefore
\[
\Pr(\tau>t)\le (1-e^{-KH})^t,\qquad E\tau\le e^{KH}.
\]
This extremely loose bound also holds for changing policies and records under the same conditional zero-attempt mechanism. It concerns the first extinction, without any guaranteed replacement or rescue in the step. Ultimate extinction here is **built into finite noisy renewal**. It is not evidence for a universal civilization lifetime or a prediction about any real system.

For the opposite order of limits, take \(n_0/K\to z_0>0\) and \(0<L\le H<\infty\). Conditional on a sign the action fraction concentrates at p, and conditional on the actions the occupied fraction concentrates at \(1-\exp(-A/K)\). For each fixed t the population fraction stays bounded away from zero with probability tending to one, since \(z\mapsto1-\exp(-Lz)>0\) for \(z>0\). Induction suffices even if common errors persist. As a result
\[
\lim_{K\to\infty}\lim_{t\to\infty}\Pr(N_t>0)=0,\qquad
\lim_{t\to\infty}\lim_{K\to\infty}\Pr(N_t>0)=1.
\]
The second conclusion would be invalid for a single founder or for unbounded common extinction shocks. The [infinite low-density log-growth result](shared.md) asks a third question, conditional on a macroscopic cohort but negligible crowding. To use it as a survival proxy requires independent tests.

The [computations](../../results/finite/README.md) use finite powers and direct sums. "Exact" describes integration over the model's discrete randomness. Arithmetic uses double precision. Tiny reported zeros may include numerical underflow. No infinite lifetime estimates are obtained by subtracting a survival probability close to one from one.
