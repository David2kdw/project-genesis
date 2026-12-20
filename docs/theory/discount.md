# Effective duration before a random deadline

[Mean and notation](saddle-mean.md) · [Question and run design](../../research/design/H-discount.md)

Suppose the deadline is independent and exponentially distributed with mean \(D K^{1/3}/s\), where \(s>0\) is fixed. The chance a duration T ends before that deadline is \(E\exp(-q T)\), where \(q=s\epsilon/D\) and \(\epsilon=K^{-1/3}\). Equivalently its complement measures survival to the deadline. Write
\[
          A_s(T)=-q^{-1}\log E\exp(-q T).
\]
This is the constant time giving that same probability. It favors shorter durations compared to the mean, by Jensen's inequality. It applies to repeated samples starting at a defined initial time. Sampling histories in progress involves a different weighting.

Use the hypotheses of [the mean expansion](saddle-mean.md), including the stronger parameter tuning, and its constants and two types of start. Let \(u(x)=E_x\exp(-s \tau)\) be the transform of the scalar passage in [H4](saddle.md), to \(-\infty\). Let \(x=+\infty\) for a high start and use the initial scaled coordinate for a window start. Then
\[
 A_s(T)=
 -\frac{D}{s\epsilon}\log u(x)+
 \left(C_{\rm start}\mathbf1_{\rm window}+C_{\rm end}\mathbf1_{\rm extinction}\right)
 \log K+O(1).                                                       \tag{1}
\]
Here T can be time to a fixed lower threshold or time to extinction. In particular the two logarithmic shifts are the same as for the mean, even though the leading term differs. No uniformity in unbounded s, tail approximation, or constant residual is asserted.

## Transform estimates

By the Markov property stopped on compact intervals, u solves
\(\tfrac12 u''+(\lambda-x^2)u'=su\) there, using the unique bounded-interval solution with endpoint values u. The limiting crossing law gives
\(1\ge u(x)\ge u(+\infty)>0\), with limit 1 on the left. The bounded solution satisfies
\[
 u'(x)=-2s\int_0^\infty
 e^{-2h(x^2+xh+h^2/3-\lambda)}u(x+h)\,dh .                            \tag{2}
\]
The integrating factor gives the formula because any nonzero residual homogeneous derivative at the right grows too quickly for bounded u.

For \(|x|\) large, substitute \(h=v/x^2\) in (2). The kernel and any fixed number of its derivatives are bounded by polynomial times exponential envelopes in v, by the quadratic lower bound in the mean proof. This gives \(u'=O(|x|^{-2})\). Differentiating under the integral inductively gives \(u^{(j)}=O(|x|^{-j-1})\) for \(1\le j\le4\). In detail, restrict first to \(v\le |x|^3/2\), where \(|x+v/x^2|\ge |x|/2\). Every derivative landing on an earlier derivative of u can use the preceding bound there, while j derivatives on the rescaled kernel cost at most \(C_j |x|^{-j}\) times the envelope. On the complementary tail the global boundedness of all lower derivatives suffices. For the leading terms use \(u(x+v/x^2)=u(x)+O(v|x|^{-4})\) on the first range and expand the kernel about \(\exp(-2v)\). The relative kernel correction integrated against bounded u is \(O(|x|^{-2})\) in absolute size. The derivative of the rescaled integral is \(O(|x|^{-2})\) from the bound on \(u'\) and the differentiated kernel. Thus
\[
 u'=-s u/x^2+O(|x|^{-4}),\quad u''=2s u/x^3+O(|x|^{-4}).
\]

## Discounted telescoping

Use the adjusted slow coordinate y and stopped interval of the mean proof. Write \(r=\epsilon+|y|\),
\[
 F(y)=u(y/(L\epsilon)),\quad
 c_J=(\gamma/\kappa-\kappa)/(2\kappa),\quad
 W(y)=\exp(-q c_J J(y)),\quad J(y)=\log(y^2+\epsilon^2).
\]
Then \(|F^{(j)}|\le C\epsilon r^{-1-j}\) for \(1\le j\le4\) and
\(F'\mu_0+F''\sigma^2\epsilon^3/2=qF\).
With the moments (5) of the mean proof, the Taylor expansion there gives
\[
 E\Delta F=q F+F'\gamma y^3+\tfrac12 F''\kappa^2 y^4+
               O(\epsilon(\epsilon+y^2))
           =q F-q(\gamma/\kappa-\kappa)y F+O(\epsilon(\epsilon+y^2)).
\]
All expectations on this step condition on the present state. Indeed the derivative bounds for the Taylor remainder are those for H in the mean proof times \(O(\epsilon)\). For the displayed cubic and quartic terms use the large-coordinate formulas if \(|y|\ge L\epsilon\), enlarging the constants across a compact range. The errors are \(O(\epsilon^2)\) since \(DL\kappa=1\). For smaller y each term and the proposed correction are themselves \(O(\epsilon^2)\).

W is bounded uniformly, including at exceptional jumps. The same log calculation as for the mean yields
\[
 E\Delta W=2\kappa c_J q y W+O(\epsilon(\epsilon+y^2)),\quad
 |E[\Delta F\Delta W]|\le C\epsilon^2 .
\]
For the first, \(E\Delta J=-2\kappa y+O(\epsilon+y^2)\) and the second moment of \(\Delta J\) is \(O((r^4+\epsilon^3)/r^2)\). For the second, the product of local derivative bounds is \(O(\epsilon^2/r^3)\) and the second moment of the step is \(O(r^4+\epsilon^3)\). Rare large jumps contribute less than any power of \(\epsilon\). The y terms cancel. Consequently
\[
 E[e^{-q}(FW)(y')-(FW)(y)]=O(\epsilon(\epsilon+y^2)).
\]
Discounting at each previous date only decreases the absolute errors. The expected sum up to the stopping time is \(O(\epsilon)\) by the occupation bounds of the mean proof. At successful lower exit \(F W=1+O(\epsilon)\). At a fixed positive entry it is \(u(+\infty)+O(\epsilon)\). For the window preparation it equals
\(u(x)\exp(-q C_{\rm start}\log K)+O(\epsilon)\), since
\(J=2\log\epsilon+O(1)\). The fixed initial steps and the steps remaining to the lower threshold cost \(O(\epsilon)\) in transform, including exceptional events by the same estimates as in the mean proof. This proves the formula for a lower threshold after taking the logarithm, which has bounded derivative here. Squeeze mixed high starts by the same ordered constant starts. Finally, replacing the terminal part of the duration by \(C_{\rm end}\log K\) has \(O(\epsilon)\) cost by the mean absolute deviation bound and the Lipschitz constant q of the discount. This proves (1).
