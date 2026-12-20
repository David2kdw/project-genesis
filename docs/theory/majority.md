# A longer register changes the sign test

This extends [the one-mark result](shared.md) in two ways. Change the number of consecutive records retained, and change the rule by which an action is preserved. We keep a common environment. A single cohort writes a single sign. This restricts which ways of aggregating dispersed evidence are represented.

## Finite-state construction

Use d for depth and reserve \(D=H-L\). Each entry of the register is a sign relative to the current environment, newest first. For full register state i put \(f_i\) equal to the fraction of correct marks for independent uniform reading, or to the correctness of the majority for shared reading, using u on a tie. The action accuracy is \(p_i=u+(f_i-u)x\). Before recording error the chance of preserving the correct action is respectively

- \(Hp_i/(L+Dp_i)\) for output weighting,
- \(p_i\) for uniform weighting,
- 1 for an external reference.

The third control introduces information. It does not measure the effect of removing the record. Let \(c_i\) equal e plus \(1-2e\) times the chosen probability. With probability \(c_i\) prepend a correct sign, otherwise a wrong one, discarding the oldest sign. Independently, complement **all** signs with probability q to reorient to the next environment. Two histories with the same vote count generally have different transitions. The model needs the order.

Let \(P\) be the resulting \(2^d\) transition matrix, \(\pi\) its unique stationary row vector when it exists, and \(y_i=L+Dp_i\). For long-run log growth the gradient of mutant success at resident x and the derivative of changing the entire population are

\[
 S(x)=\sum_i \pi_i D(f_i-u)/y_i,\qquad
 G'(x)=S(x)+\pi'(x)\log y,\quad
 \pi'(I-P)=\pi P',\quad \pi'\mathbf1=0.
\]

Uniqueness of the stationary distribution provides the normalization needed for the last solve. The mutant objective is strictly concave whenever some informative state has positive stationary weight. This justifies searching S for responses at fixed resident x, including one-sided optima. Growth itself need not be concave. In particular, an optimizer that checks only high interior grid points and endpoints is unreliable.

## A certified reversal in a three-entry register

Use majority readout, **uniform** action writing, \(u=16/25,\ q=e=1/100,\ H=21/10,\ L=4/25\). This choice was found in an exploratory grid. Independent verification below proves a small mathematical effect, not its importance in nature.

Denote the three relative signs by \(Y_1,Y_2,Y_3\) and the majority by \(M=(Y_1+Y_2+Y_3-Y_1Y_2Y_3)/2\). The next state is \(J(Z,Y_1,Y_2)\) where the environmental multiplier J has mean \(r=1-2q\) and is independent of the current state and written sign Z. Here
\[
E[Z|Y]=k+\ell M,\qquad k=(1-2e)(1-x)(2u-1),\quad \ell=(1-2e)x.
\]

Define \(a=E Y_1,\ b=E Y_1Y_2=E Y_2Y_3,\ h=E Y_1Y_3,\ t=E Y_1Y_2Y_3\). At stationarity \(E Y_2=ra,\ E Y_3=r^2a\). Multiplying the updated signs, using \(Y_i^2=1\), gives a linear system in these four moments.
\[
\begin{aligned}
m&=E M=((1+r+r^2)a-t)/2,& a&=r(k+\ell m),\\
b&=ka+\ell(1+h)/2,& h&=kra+\ell(1+2b-h)/2,\\
t&=r[kb+\ell((1+r-r^2)a+t)/2]. &&
\end{aligned}
\]

The chain is irreducible because \(0<e<1\) and \(0<q<1\). Thus solving the moment equations gives the actual \(v=(1+m)/2\). Since M has just two values, the expressions for S and G in the one-mark model still apply with this new v. The [rational check](../../experiments/moments.py) substitutes the parameters, solves by rational arithmetic and counts real roots of reduced numerators and denominators. The [certificate](../../results/records/certificate.csv) records all the signs needed below.

- The determinant is nonzero on [0,1] and the gradient and \(v'\) have no poles there.
- \(S/D\) is positive at zero and at 0.17, negative at 0.171 and one, and has one root on [0,1]. The unique invasion-resistant strategy \(x_e\) lies in (0.17,0.171).
- \(v'\) is positive at zero and has no root up to 0.171. Therefore \(G'=S+v'\log(y_G/y_B)>0\) on \([0,x_e]\), including the endpoints. Every global growth maximizer has **greater** reliance than \(x_e\).

This is enough to preclude a general law of excessive reliance. It leaves open stronger results for output-weighted records. For any majority rule at d=3 the same equations apply with \(k,\ell\) equal to the half-sum and half-difference of the two expected written signs conditional on M. This identity enables the wider numerical screen in [B2](../../results/records/README.md).
