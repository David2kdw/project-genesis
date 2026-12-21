# I4n–o · The optimum cap on a second detection

[Question](../../research/design/I-return-optimum.md) · [Extension](../../research/design/I-return-mixture.md) · [Earlier risk proof](visit-risk.md) · [Competing family](visit-optimization.md) · [Code](../../genesis/reciprocal.py)

## 1. Statement and classes

This note uses **only** the second-hit statistic of [I4f](visit-risk.md), before projection. A miss at the first visit gives zero credit. A hit gives the waiting time to another hit, including it, capped at M. We average the credits of \(n=\lfloor B/2\rfloor\) independent fields if \(2\le M\le B\), and use \(n=B\) when \(M=1\). The projected quantity can be realized pathwise with at most B visits. The risk computed here is for the hypothetical raw average and can be larger. Neither n nor the formula for the estimate is optimized. We minimize over the integer cap M.

Assume \(h_j\le H_j=1/(j+1)\), \(1\le j\le B\), with h the probability of j consecutive misses conditional on eligibility. Consider three nested eligible classes, always with unknown fraction \(\pi\in[0,1]\).

1. **Uniform.** Draw a hit probability U uniformly in \((0,1)\) once per eligible field. Visits are conditionally independent Bernoulli trials. This gives \(h_j=H_j\).
2. **Mixture.** Allow any unknown distribution of U on \((0,1]\) under the silence bounds, retaining conditional independence.
3. **Stationary.** Allow any stationary binary sequence under those bounds. Uniform random phases of periodic signals are included.

Define \(L_m=\sum_{j=1}^m 1/j\). For \(M\ge2\), put \(k=\lfloor M/2\rfloor,\ u=M-2k\), and
\[
 \begin{split}
 A_M &= 2L_M-4+\frac{5}{M+1}+\frac{n-1}{(M+1)^2},\\
 D_M &= 2L_k-1+\frac{u}{k+1}.
 \end{split}                                                        \tag{1}
\]
The maximum raw risk over the uniform class is \(A_M/n\). Over the stationary class it is \(\max(A_M,D_M)/n\). Over the mixture class it is **exactly** \(A_M/n\) whenever \(n\ge M^2\). Equality for all n would be false. For \(M=1\) all three classes have supremum \((B+1)/(4B)\).

## 2. Why only two endpoint laws matter for stationarity

Write \(c=h_M,\ C=1/(M+1)\). At a given c, maximize the credit second moment Q conditional on eligibility. By [I4f §3](visit-risk.md), the maximizing curve stays at \(H_j\) through i then joins c with a line. Here the breaks are
\(c_i=(2i-M)/(i(i+1))\), and \(i=\lfloor M/2\rfloor,\ldots,M-1\) on successive open segments before C. Thus on each segment
\[
 Q(c)=2L_i-1+\frac{M-i+1}{i+1}-(M+i)c .
\]
The slope becomes more negative as c increases. We have \(Q(0)=D_M+1\) and \(Q(C)=2L_M-3+3C\). The concave function \(Q(c)-2(1-c)^2\) is nonnegative at both endpoints. At zero this follows from \(D_M\ge1\), and at C the value \(2L_M-5+7C-2C^2\) is positive at M=2 and increasing thereafter by subtraction. The risk times n is
\[
                 \pi Q(c)+\pi^2[nc^2-(1-c)^2] .
\]
Its maximum is attained at \(\pi=1\) since the derivative is nonnegative at both extremes. This also proves the uniform-class formula by setting c=C. At M=1 use the first bit alone. Expression (2) of I4f maximized over \(0\le c\le1/2\) takes its largest value at c=1/2, \(\pi=1\).

Put \(G(c)=Q(0)-Q(c)-2c\). Its slopes lie between \(a=M+\lfloor M/2\rfloor-2>0\) and \(2M-3\le2a\), so \(G(c)\ge ac\) and \(G(c)/c^2\) is nonincreasing for \(c>0\). Indeed the derivative has sign \(cG'(c)-2G(c)\) on each linear piece. Hence
\[
 D_M+(n-1)c^2-G(c)
 \ \le\ D_M+\frac{c^2}{C^2}(A_M-D_M)
 \ \le\ \max(D_M,A_M).
\]
Both extrema are realized. The zero endpoint uses the line from the reciprocal prefix to zero at M, then silence probability zero for all longer runs. Its convex silence curve corresponds to a [mixture of periods](stationary-visits.md) of length at most M. The endpoint C is uniform. This establishes (1).

## 3. A bound for every unknown mixture

For iid repeats conditional on U, \(h_j=E(1-U)^j\). By Cauchy–Schwarz \(h_j^2\le h_{j-1}h_{j+1}\). If c=0 then \(U=1\) almost surely among the eligible, giving \(Q=1\). For \(0<c\le C\), use convexity of \(\log h_j\) to bound the maximal second moment above without solving for a representing measure. Take the greatest convex minorant of the points \(\log H_j\) through \(M-1\), followed by \(\log c\). Exponentiating, the upper curve agrees with H through i, then equals
\[
       \bar h_{i+k}=t^k/r,\qquad
       r=i+1,\quad d=M-i,\quad t=(cr)^{1/d},
       \qquad \frac{i}{i+1}\le t\le\frac{i+1}{i+2}.
\]
The two bounds on t are the conditions on the slopes at the join for convexity and to stay below the first omitted point. This time \(0\le i<M\). Put
\[
 \bar Q(c)=2\sum_{j<M}\bar h_j-1-(2M-1)c,\qquad
 S=\sum_{j<M}\frac{d\bar h_j}{dc}
   =\sum_{k=1}^{d-1}\frac{k}{d}t^{k-d}
   =\frac{w(w^d-1-dx)}{d x^2},\quad w=1/t=1+x .
\]
The formulas are for each open segment. The upper curve and second moment are continuous in c including the limiting value at zero.

**Key inequality.**
\[
                  S+\tfrac12\ \ge\ (M-1)[1-(M+1)c].                 \tag{2}
\]
We have \(1/r\le x,\ r\le1+1/x\) and \(x-1/r\le x^2/w\). Consequently
\[
 1-(M+1)c=\frac{w^d-1-d/r}{w^d}
             \le \frac{d x^2(S+1)}{w^{d+1}}.
\]
Since \(S\ge (d-1)/2\), \((S+1/2)/(S+1)\ge d/(d+1)\). Also \(M-1=r+d-2\le 1/x+d-1\). Therefore it suffices that
\[
                  (1+x)^{d+1}\ge(d+1)x(1+(d-1)x).
\]
For d=1,2 this follows by expansion. For \(d\ge3\), the left side minus the right is at least \(1-a x^2+b x^3\) with \(a=(d+1)(d-2)/2,\ b=(d+1)d(d-1)/6\). Its minimum on nonnegative x is \(1-4a^3/(27b^2)>0\), since the subtracted fraction is \((2/3)(d+1)(d-2)^3/[d^2(d-1)^2]<1\). This proves (2).

For \(n\ge M^2\), (2) implies
\[
 \tfrac12\,\frac{d}{dc}[\bar Q(c)-(1-c)^2+nc^2]
      =S-(M-3/2)+(n-1)c\ge0 .
\]
The upper bound at \(\pi=1\) thus reaches its maximum at C and equals \(A_M\). When \(\bar Q(c)\ge2(1-c)^2\), the maximum over \(\pi\) of this upper risk is indeed at one. Otherwise raise \(\bar Q\) to \(2(1-c)^2\). The resulting upper bound at one is \((1-c)^2+nc^2\), a convex function at most \(A_M\) at both ends. At zero use \(A_M\ge1\) for \(n\ge M^2,\ M\ge2\), immediate by substituting \(n=M^2\). At C use §2. The uniform law attains the upper bound at C. No assumption that the log-linear upper curve is itself a mixture was necessary.

## 4. Minimizing over caps

The difference \(A_{M+1}-A_M\) has the sign of
\[
              (2M-1)(M+1)(M+2)-(n-1)(2M+3).
\]
Since \((2M-1)(M+1)(M+2)/(2M+3)=M(M+1)-1+1/(2M+3)\), this is positive for \(n\le M(M+1)\) and negative otherwise. Thus \(A_M\) first decreases then increases. On \(M\ge2\) its minimum is at the nearest integer to \(\sqrt n\) clipped to the allowed range. The sequence \(D_M\) strictly increases. Search the decreasing branch for the first point with \(D_M\ge A_M\), taking the end of that branch if none qualifies. Evaluate the maximum of the curves there and at its immediate predecessor when available. This gives the optimum over the stationary class at \(M\ge2\). Compare both minima with the M=1 choice. All comparisons in [the solver](../../genesis/reciprocal.py) are rational, with binary splitting for the harmonic sums.

For the mixture class the uniform optimum supplies a lower bound. An upper bound uses the stationary optimum or \(A_M/n\) at \(M=\lfloor\sqrt n\rfloor\ge2\), whichever is smaller. The width is \(O(n^{-2})\) by the difference formula, since the two nearest candidates are at distance at most one and \(M(M+1)-n=O(\sqrt n)\) there. This near-equality does not justify substituting a known distribution at arbitrary n.

**Failure of exact equality.** For \(M\ge3,\ n=M(M-1)+1\) the uniform optimum among \(M\ge2\) is uniquely at this M. It beats the single-visit risk, since already the cap 2 gives \(1/9+5/(9n)<1/4\). Among eligible fields perturb the uniform density of \(t=1-U\) to \(1-\delta p_M(t)\) where
\[
             p_M(t)=\frac{1}{M!}\frac{d^M}{dt^M}[t^M(t-1)^M].
\]
A sufficiently small positive \(\delta\) ensures nonnegativity. Integration by parts M times gives \(\int_0^1 t^j p_M(t)\,dt=0\) through \(M-1\), and \((j!)^2/[(j-M)!(j+M+1)!]>0\) thereafter (integrate the remaining polynomial by parts). All silence bounds hold. The first \(M-1\) moments stay fixed and \(c=C-\epsilon\) for some \(\epsilon>0\). At \(\pi=1\) the increase in n times risk is
\[
 [2M-3-2(n-1)C]\epsilon+(n-1)\epsilon^2>0.
\]
The bracket is \((M-3)/(M+1)\). Every other cap was already worse for the uniform law. Hence for these infinitely many n the mixture optimum is strictly worse than the uniform optimum. For \(B=14,\ M=3\) take \(\delta=1\) (the cubic \(20t^3-30t^2+12t-1\) stays within \([-1,1]\) on its interval). The shift is \(1/140\) and the risk rises by \(6/(7\cdot140^2)\) over \(31/168\) at that cap.

## 5. Asymptotic costs and finite comparisons

Let \(\gamma_E=\lim_k(L_k-\log k)\) and \(d_*=3-2\log2\). In the mixture and uniform classes the optimum risk equals
\[
          [\log n+2\gamma_E-3+o(1)]/n .
\]
For the stationary class the optimum is
\[
          [\log n-\log d_*+2\gamma_E-1-2\log2+o(1)]/n .
\]
Indeed for \(M\) proportional to \(\sqrt n\), \(A_M-D_M=n/M^2-d_*+o(1)\), uniformly on compact positive ratio intervals. Since \(d_*>1\), the crossing on the falling branch is at \(M/\sqrt n\to d_*^{-1/2}\), by evaluating either side at fixed ratios approaching that value. Either adjacent choice gives the same displayed expansion. For uniform use \(M/\sqrt n\to1\), and apply the width bound for mixtures. The additional cost of the larger class for this statistic therefore has first coefficient \(d_*-1-\log d_*>0\) on scale \(1/n\), even though the leading equivalents coincide. Other estimators can do better under these assumptions. See [I4i](visit-constants.md).

[Verified comparisons](../../results/visit_grid/mixture.csv) combine these bounds with the [first-hit brackets](visit-optimization.md). In particular, at \(B=2{,}490{,}368\) the optimized second-hit raw risk is below \(9.7920\times10^{-6}\) for arbitrary eligible mixtures. For stationary sequences it exceeds \(9.9005\times10^{-6}\). Under **either** class the optimum first-hit raw risk is between \(9.8482\) and \(9.8487\) in the same units of \(10^{-6}\). The gap between the two uncertainty classes reverses the ranking. This is a worst-case statement under different restrictions on within-field dependence, on these two restricted averages. It makes no claim about the ranking after clipping or performance on any particular catalogue.
