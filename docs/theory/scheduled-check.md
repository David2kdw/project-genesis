# H4k · A uniform check of the time-dependent mean and its derivative

[Question and timing](../../research/design/H-enclose.md) · [Theory](scheduled-mean.md) · [Original solver](scheduled-numerics.md) · [Witnesses](../../results/scheduled/polynomials.json) · [Independent verifier](../../tools/check_scheduled.py)

This calculation bounds numerical error in evaluating **two terms** of a mean passage expansion. It supplies no bound on the omitted bounded term in the discrete mean, on sampler arithmetic, or on differences between imposed costs and an evolving composition. It was designed after inspecting the numerical forecasts and before scoring the H4j trials.

## 1. A residual principle

Let \(m(s,x)\) denote the expected remaining lifetime under the scalar drift \(\lambda(s)-x^2\) with \(\lambda(s)=-b+b e^{-rs}\). Take \(b,r>0\) or the zero-cost case. Suppose a smooth bounded candidate F vanishes at the lower end, with bounded derivatives as used below and continuous entrance limits. Write
\[
 R(s,x)=1+(\partial_s+{\cal L}_s)F(s,x),\qquad
 \|R\|_\infty\le\delta,\quad \|\partial_s R\|_\infty\le \nu.           \tag{1}
\]
Then, for all \(s\ge0\) and all x, including the entrance limit,
\[
 |F-m|\le8\delta,\qquad |F_s-m_s|\le8(\nu+b\sqrt r\,\delta).           \tag{2}
\]
The constants use the elementary bound on the zero-cost mean in [the numerical note](scheduled-numerics.md). Nonpositive schedules have \(E\tau\le8\), \(E\tau^2\le2\cdot8^2\) by comparison and the remaining-time identity.

In fact, stopping first on compact intervals and at bounded horizons, the diffusion equation gives
\[
 m(s,x)-F(s,x)=E_{s,x}\int_0^\tau R(s+t,X_t)\,dt.                     \tag{3}
\]
Take limits by boundedness, finite mean lifetime and the lower endpoint value. To differentiate in s, fix the path law at the given s, and use the Gaussian translation from (3) of [the main proof](scheduled-mean.md) with amplitude \(b(e^{-r(s+h)}-e^{-rs})\). Under the fixed law the stochastic integral \(G=\int_0^\infty e^{-rt}\,dW_t\) has variance \(1/(2r)\). At \(h=0\) the likelihood derivative is \(-rbe^{-rs}G\). The difference quotients converge in \(L^2\) by Gaussian moments. The integrated residual and its explicit time derivative are bounded by \(\delta\tau\) and \(\nu\tau\), respectively. Cauchy–Schwarz therefore bounds the two terms by \(8b\sqrt r\,\delta\) and \(8\nu\). For b=0 only the explicit derivative remains. This avoids assuming a bound on the spatial derivative of the approximation error. Take limits at the entrance using the continuity established in the main proof.

## 2. A rational coordinate with integer equations

Use a new coordinate and polynomial basis
\[
 x=\frac{2y}{1-y^2},\quad -1<y<1,\quad v=e^{-rs},\qquad
 F(s,x)=\sum_{j=0}^J v^j f_j(y),\quad
 f_j(y)=2^{-106}\sum_{k=0}^N a_{jk}T_k(y).                             \tag{4}
\]
Here \(T_k(\cos t)=\cos kt\) and all \(a_{jk}\) are integers. Set \(v=1\) in the zero case with J=0. The checker requires \(\sum_k(-1)^k a_{jk}=0\) at every j. The functions meet the smoothness and endpoint conditions in (1)–(3).

Set \(U=(1-y^2)^2,\ V=1+y^2\). Since \(\partial_x=[U/(2V)]\partial_y\), multiplying the residual by \(D_y=8V^3\) clears the denominators. Write
\[
 \begin{split}
 P&=VU^2,\quad Q=U(U'V-UV')-16y^2 V^2,\quad S=4UV^2,\\
 D_y R&=\sum_{j=0}^{J+1} v^j h_j,\\
 h_j&=P f_j''+Q f_j'+bS(f_{j-1}'-f_j')-jrD_y f_j
                                  +{\bf1}_{j=0}D_y .                  \tag{5}
 \end{split}
\]
Out-of-range f vanish. The extra \(J+1\) term matters even if all solved equations are accurate. If \(|h|_T\) is the sum of absolute Chebyshev coefficients, use
\[
 \delta=\sum_j |h_j|_T/8,\qquad \nu=\sum_j jr |h_j|_T/8 .
\]
This follows from \(|v|\le1,\ |T_k|\le1,\ D_y\ge8\). The inequality holds throughout the domain. It relies on no sampling grid for the bound.

## 3. Construction and exact verification

[Search](../../experiments/scheduled_polynomial.py) uses \(N=256\) and \(J=0\) through 125 depending on schedule. Fit (5) through order J on \(y_i=\cos(i\pi/N)\), \(i=0,\dots,N-1\), using \( (T_k-(-1)^k)/k^2\), \(k=1,\dots,N\). Round each coefficient of positive degree to the integer scale and enforce the boundary exactly by the constant coefficient. Earlier trials at degree 48 reproduced several leading digits yet gave residual bounds of order .01 on some schedules. Pointwise agreement alone was misleading. Different linear algebra libraries can find different witnesses.

The verifier uses only the Python standard library. It loads the [decimal inputs](../../configs/parts.json) as rationals, with \(q=1/d\), and brackets the tangency in load z by 115 bisections in \([1/16,3/4]\), checking signs of \(S(z)-(2z-aS(z))S'(z)\). Existence and uniqueness follow from [the placement proof](traffic.md). All subsequent arithmetic on physical constants uses outward interval operations on an integer scale \(10^{48}\). For \(e^{-u}\) require \(0\le u\le1.5\) and use Taylor through 44 plus an absolute remainder bound \((3/2)^{45}/45!\). Cube roots use an integer search. The expressions for the two sources of noise, local derivatives and share correction are from [the saddle calculation](saddle.md) and [the growing-class law](growing-parts.md). Separate implementations allow comparison with the simulation inputs.

In (5), differentiation uses the exact Chebyshev recursion. Multiplication uses \(2T_iT_k=T_{i+k}+T_{|i-k|}\) with degree at most ten in the known factors, so a power-of-two denominator suffices. Use lower endpoints of b and r for the central sum and add the widths times coefficient norms of the corresponding multipliers. Bound \(\sqrt r\) by integer square root rounded up. At \(s=0\), values at \(y=0,1\) and first derivatives use only integer signs and factors \(-jr\). Enlarge these enclosures by (2) and compute the high-start coefficient by interval multiplication. Reduce each natural logarithm of K to multiples of \(\log 2\) and \(\log z,\ 1\le z<2\). For each log use \(w=(z-1)/(z+1)\) and \(2\sum_{i=1,3,\ldots,79} w^i/i\) with remainder at most \(2w^{81}/[81(1-w^2)]\).

[Verified bounds](../../results/scheduled/bounds.csv) have maximum \(\delta<1.49\,10^{-13}\) and \(\nu<2.20\,10^{-13}\). For all six schedules, differences between the frozen 4,096-interval angular values in their printed precision and the exact means are below \(8\,10^{-11}\), for start derivatives below \(3\,10^{-11}\) and for log coefficients below \(4.5\,10^{-10}\). In all [48 predictions in updates](../../results/scheduled/roundoff.csv) the leading and log corrections differ from the certified quantities by at most \(8.73\,10^{-7}\) and \(7.46\,10^{-9}\), respectively. These bounds include file rounding. The largest leading discrepancy occurs for the retry rule with ratio 1/5, high start and cube root 960.

## 4. Recheck

```sh
python -S tools/check_scheduled.py
python -m unittest tests.test_scheduled_check
```

To fit new witnesses, use `OPENBLAS_NUM_THREADS=1 python -m experiments.scheduled_polynomial`, then `python -S tools/check_scheduled.py --write` in a separate checkout. The unmodified verifier also checks the saved tables for exact agreement. The tests compare the polynomial arithmetic to a differentiated pointwise recurrence, and reject boundary violations. An initial exact-equality test against floating Chebyshev differentiation failed at about \(1.5\,10^{-11}\) absolute error in integer coefficients around \(10^5\). It was replaced with the exact rational test.
