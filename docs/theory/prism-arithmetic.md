# Certifying the deterministic input to a probabilistic approximation

[Moving gap](moving-gap.md) · [Prism transfer](prism.md) · [Large powers](../../results/moving/) · [Finite trials](../../results/prism/)

Two separate choices of input are used. For the finite trials we take the transmitted source probability as the stated terminating decimal. For the large powers we instead take the exact expression \(B=B_*-C_*/(2p\log 2)^2\) at \(K=4^p\). The following describes reproducible interval computations. Their conclusions are conditional on the model equations and monotonicity arguments. No error bound on the stochastic transfer is implied.

## Parameters

In [moving_proof.py](../../experiments/moving_proof.py) and [provision_proof.py](../../experiments/provision_proof.py) a pair of integers with scale \(10^{170}\) represents an interval. Every product is enclosed using all four endpoint products, rounded out. Division uses the reciprocal of a strictly positive interval. The square root uses integer square root on the rescaled endpoints. Use 180 and 181 terms of the alternating Taylor series of \(f(z)=1-e^{-z}\), \(0\le z\le2\), rounding the positive term magnitudes out at each multiplication and division. They decrease starting from the first term. Bisection in proposed ticket load \(P\) uses opposite certified signs of
\[
                 1-(2P/S(P)-a)S'(P).
\]
The [traffic result](traffic.md) identifies the tangency. The root bracket after 120 bisections suffices. Evaluate the other constants as interval expressions. The log and arctangent expansions at positive arguments at most \(1/4\) use 120 and 121 terms. Use \(\pi=16\arctan(1/5)-4\arctan(1/239)\) and \(\log 2=\sum_{k=4}^7\log(1+1/k)\).

## A bias bracket from finite fates

In the signed slice of the prism the update for the two current values n and s is
\[
 x=n(a+Bm(1+sw/3)),\quad n'=f(2x-f(x)),\quad
 s'=(s+\chi w)/(1+\chi s w),\qquad \chi=Bm/[3(a+Bm)].
\]
Here m and w are the preceding values. Both updates are increasing in the weak sense in all inputs on the nonnegative domain of the slice. Keep integer state bounds in units of \(10^{-50}\). Evaluate the rational expression for the entire signed update before rounding. For n, round x first. The function \(2x-f(x)\) is increasing, and the subtracted coverage at a given x is bounded with opposite rounding. Enclose each f by the same series as above using 60 and 61 terms. The code rejects arguments outside its domain.

Use **upper** states and B for the smaller trial bias. If two consecutive densities are below a prechecked low level d, even the maximal \(4B_*/3\) sends the pair \((d,d)\) strictly lower. The scalar comparison tends to zero by the two-root classification. The choices are \(d=.06\) at setting .13 and .09 at .15. Use **lower** states and B for the larger trial bias. If two densities strictly exceed \(\theta\) and \(B(1+sw/3)>B_*\), exposure cannot fall back in the deterministic slice. This path converges to the upper root. The signs and positive margins witness that the interior separating value exists between these trials. This works even at a finite gap without first quantifying “sufficiently small” in the limiting theorem. See [prism_certificate.py](../../experiments/prism_certificate.py).

Floating calculations guide trial selection only. The direct trials store their two initial s values. For large powers the two recorded endpoints are instead **values of \(y=2^p s\)**. Margins for the fates in both tables are integers in units of \(10^{-50}\), independent of the bias denominator.

## A long small-bias prefix

In [deep.py](../../experiments/deep.py), avoid representing \(2^{-32768}\) on the state grid. For all initial biases \(s_0=2^{-p}y\) with \(0\le y\le64\), write \(s_i=s_0\,2^e g,\ w_i=s_0\,2^e h\). At zero bias the pair denotes the first variation in the initial current sign. Start with \(e=0,(g,h)=(1,0)\). Before each update check that even the largest possible current and preceding signs are at most \(\eta=10^{-22}\). During this prefix, with lower and upper superscripts denoting bounds, use
\[
 \frac{g^-+\chi^- h^-}{1+\eta^2/3}\le g_{\rm new}
             \le g^++\chi^+h^+,\qquad h_{\rm new}=g.
\]
Indeed \(0\le\chi\le1/3\). In x substitute 0 and \(\eta^2\) for the product of signs. Evaluate both density bounds. Halve both generations of mantissas with outward rounding when the upper current mantissa reaches 2, increasing e by 1. At the first failed smallness test the bounds **at that date** still follow from valid preceding tests. Switch to the ordinary sign bounds above at each trial value. The same prefix recursion independently continues for the zero-bias reference, since there the product stays zero. For its first crossing N of \(0.8\theta\) the code checks nonoverlap with the threshold on the crossing and all preceding dates. The log gain uses the retained binary shift and the midpoint of the reference mantissa bracket.

A local calculation speeds up repeated evaluations of f in the prefix. For a fixed enclosing center c put \(v=c-x\in[0,1/2]\), checked at run time. Enclose \(e^{-c}\) once as above. In units \(D=10^{50}\), evaluate the positive terms of \(D e^v\) by recursively rounding down until the first rounded zero. At each step the old error is multiplied by at most \(1/2\), then less than one unit is lost. Each term error is below two units, and after the first rounded zero the remaining true tail is below two more units. For i computed terms after the constant, add \(2i+2\) grid units to bound the sum from above. Then bound \(1-e^{-c}e^v\) in the required direction.

## Normal formula

[prism_bounds.py](../../experiments/prism_bounds.py) uses the integer bias brackets. Recompute \(\sigma_s\) by the one-step variance and [prism formula (2)](prism.md), then the range of \(z=\sqrt K\,s_c/\sigma_s\). At each endpoint use
\[
 2\Phi(-z)=1-\sqrt{2/\pi}
  \sum_{i\ge0}\frac{(-1)^i z^{2i+1}}{2^i i!(2i+1)} .
\]
Term magnitudes decrease when \(0\le z\le\sqrt 3\), verified here. Outward intervals for 80 and 81 terms and monotonicity enclose the result. The table rounds outward to \(10^{-13}\). This step was added after the trials to separate arithmetic uncertainty from transfer error. It does not change the input predictions or incorporate the small binary conversion in the stochastic kernel.

Independent checks compare short runs to direct bisection, an overlapping prefix to 100-digit decimal iteration, and the normal series to a scalar value. The archive includes the integer evidence required to inspect the endpoints. Re-evaluating the arithmetic requires running the generating scripts. These are checked programs with explicit arguments for their rounding rules, without formal proof verification.
