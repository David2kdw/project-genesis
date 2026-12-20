# Work from a trace and the lifetime of an active process

[E1 design](../../research/design/E-reserve.md) · [Literature](../../literature/notes/engines.md) · [Computations](../../results/reserve/README.md)

Do efficient responses to a patterned environment also keep a finite system going for a long time? A small model exposes three different quantities. These are work per encounter, duration in completed encounters with a finite store, and elapsed physical time. This note answers the first two. The last requires additional dynamics.

## Physical boundary

Consider a bath at \(T>0\) and degenerate, metastable \(d\)-state elements with \(d\ge2\). Work outputs and reserves are measured in \(k_BT\), entropies in nats. The incoming sequence \(X_t\) on the cyclic group of order \(d\) has a uniform first state and iid additive increments. Before the next encounter the surviving trace undergoes independent additive disturbances, so \(M_t=X_{t-1}+L_t\). A fresh transducer can perform the permutation
\[
 (M_t,X_t)\mapsto(X_t,Y_t=X_t-M_t).
\]
It reinstates a physical marker of the incoming state and releases the second element for consumption. No copy of the old trace is kept in the ideal work account. All operations use the same physical correspondence, possibly with a joint relabelling. The availability of this permutation is a strong compatibility assumption. It requires neither a symbolic vocabulary nor individual continuity. For example, the binary difference is the test of disagreement across two successive exposures.

Now \(Y_t\) is iid with law \(P\), the convolution of the increment law with that of \(-L_t\). It is independent of the new trace at the same instant. Assume that the transducer chooses its response before knowing that cycle's \(Y_t\), and that allowed information about the past leaves this law unchanged. The initial trace belongs to an already running sequence. A blank start or interruption matters for finite survival. A device that remembers the uncorrupted previous input and sees the disturbed marker before committing to its response might have more information. Such a device has a different input law.

The external environment prepares and transports the correlated elements in order. It also supplies a clock, apparatus and a heat bath. The sequence has a finite free-energy resource in its temporal correlations. A uniform marginal alone is insufficient for the conclusion that there is no available work. Conversely, a static mark, or making a second copy of it, cannot power cycles indefinitely. The cost of preparing the sequence lies outside this **open** system.

### An ideal cycle and a larger comparison class

Let \(u_i=1/d\). Choose a strictly positive probability vector \(q\). With initially degenerate levels, instantaneously set the energy of \(i\) to \(-\log(q_i/u_i)\). The output at the quench is
\[
 W_i=\log(q_i/u_i).
\]
Thermalize at the new levels and return isothermally and quasistatically to degeneracy. The partition function has the same value \(d\) at both endpoints. In a limiting sequence of fully equilibrated return steps the additional work tends to zero in mean square. Indeed for a smooth path of interior distributions each of \(J\) steps has mean loss \(D(q_j\|q_{j+1})=O(J^{-2})\) and variance \(O(J^{-2})\), independently after each relaxation. This statement presumes control of the energy levels, external timing, and an ideal work store. The return is arbitrarily slow in the reversible limit. There is no inference of finite power, and logical invertibility alone does not guarantee a cheap physical permutation.

For a fixed response,
\[
 \mathbb E_P W=I-D(P\|q),\qquad I=D(P\|u)=\log d-H(P).
\]
Here \(H(P)\) is Shannon entropy. With no disturbance, \(I\) is exactly the difference between marginal entropy and the entropy rate of the input. With independent disturbance \(I\) can only decrease by concavity of entropy applied to a mixture of translations. The noise can destroy correlations without changing the marginal energy of the degenerate memory. We make no claim that retention, repair or timing is generally free.

To allow competition from state-dependent responses and internal noise, suppose that conditional on every available history the output law given a new innovation \(i\) satisfies
\[
 T=e^W\ge0,\qquad \mathbb E_u T=\sum_i u_i\mathbb E[T\mid i]\le1 . \tag{1}
\]
The hypothetical uniform input in (1) uses the **same** conditional work kernel as the actual input. The ideal quench attains equality. Each finite thermalized return step multiplies \(T\) by a ratio \(q_{j+1,i}/q_{j,i}\) of expectation one under its independent pre-step state \(q_j\), also preserving equality. Explicit work losses can only lower it. We use (1) as a class restriction, not a universal statement about living systems. Unaccounted side information, a second thermal reservoir, hidden stored energy or an auxiliary memory whose state changes between cycles can invalidate it. Jensen's inequality applied to \(T u_i/P_i\) under \(P\) shows \(\mathbb E_P W\le I\). This is the familiar log-score bound. No pathwise cap on losses or gains is required for the mathematical upper bounds below.

## A duration criterion

Pay \(h>0\) per completed cycle. Starting with a usable reserve \(H\), work minus load adds to the reserve, with all excess over \(H\) spilled. Stop when the reserve drops strictly below zero. An engineering realization of a bounded protocol can set aside a fixed additional cushion, enough to finish the worst single cycle including its intermediate deficits, and stop when it must dip into this cushion at a cycle boundary. Unbounded hypothetical competitors are granted the mathematical stopping rule even if a finite cushion would be impossible. They receive no new usable supply during the episode.

Let \(\tau_H\) count cycles up to and including that boundary and \(\mathcal T(H)\) be the supremum of its expectation over all causal choices in (1) with conditional innovation law \(P\). Assume \(0<P_i<1\) and \(P\ne u\). Write
\[
 w_i=\ln(P_i/u_i),\quad \sigma^2=\operatorname{Var}_P w_i>0,\qquad
 D_\alpha(P\|u)=\frac{\log\sum_i P_i^\alpha u_i^{1-\alpha}}{\alpha-1}.
\]

**Theorem.** For fixed \(P,h\) as \(H\to\infty\),
\[
 \begin{array}{ll}
 h>I: & \mathcal T(H)\sim H/(h-I),\\[2pt]
 h=I: & \mathcal T(H)\sim H^2/\sigma^2,\\[2pt]
 0<h<I: & \mathcal T(H)=\Theta(e^{\theta H}),\quad
 D_{1/(1+\theta)}(P\|u)=h,\quad \theta>0 .
 \end{array} \tag{2}
\]
The first two equivalents are attained by the fixed setting \(q=P\). In the third case the order including the bounded-factor guarantee is attained by the fixed setting
\[
 q_i^*=\frac{P_i^\alpha u_i^{1-\alpha}}{\sum_j P_j^\alpha u_j^{1-\alpha}},\qquad
 \alpha=1/(1+\theta).
\]
It has strictly smaller mean work than \(q=P\) and a strictly larger lifetime exponent. There is no universal finite-capacity optimality claim for this fixed setting. Every policy in (1) stops almost surely at each finite \(H\).

### Classical moment calculation

For any \(z>0\), minimizing \(\mathbb E_P e^{z(h-W)}\) over (1) gives
\[
 \exp\{z[h-D_{1/(1+z)}(P\|u)]\}.
 \tag{3}
\]
Strict convexity of \(t^{-z}\) removes internal randomization, and the Lagrange multiplier for \(\sum_i u_i t_i=1\) gives \(t_i=q_i^*/u_i\) with \(z\) in place of \(\theta\). This is the equal-odds, negative-exponent case of Bleuler, Lapidoth & Pfister, Theorem 1. Strict convexity of \(\log\sum_i u_i e^{\alpha w_i}\) gives strict increase of \(D_\alpha\) on \(0<\alpha<1\) from 0 to \(I\) by the secant slope to 1. Hence the stated root exists and is unique in the third case.

At the root, \(W^*=\log(q_i^*/u_i)\) is nonconstant with \(\mathbb E_P e^{\theta(h-W^*)}=1\), so \(\mathbb E_P W^*>h\). For \(q=P\), \(W=w_i\) and the exponential moment is strictly larger than one at \(\theta\). Its unique positive root is smaller. Any fixed ideal response with positive net mean and a negative net outcome has the usual exponential lifetime order at its own root. The lower argument below applies as written, and the upper argument needs only the equality of its exponential moment and strict positivity of its net mean.

### Proof of the positive exponent

Work in deficit \(l=H-r\), starting at 0. Its next value is \((l+h-W)_+\), and stopping occurs when it exceeds \(H\).

**Lower bound.** For the fixed optimizer, the exponential of \(\theta\) times the unreflected sum of \(h-W^*\) is a mean-one martingale. The probability that a sum starting at a given time ever exceeds \(H\) is at most \(e^{-\theta H}\), by stopping up to any finite horizon. The reflected deficit is the largest suffix sum including the empty suffix. A union bound over starting times gives \(P(\tau_H\le n)\le n e^{-\theta H}\). Summing survival probabilities to \(n\) of order \(e^{\theta H}/2\) gives the lower order.

**Upper bound against all causal competitors.** The details below prevent a policy from exploiting a rare unbounded terminal loss in a naive stopped-moment argument. Define \(Z=\min(h-\ln T,B)\) for a fixed large \(B>0\), including \(Z=B\) at \(T=0\). Updating with \(Z\) instead can only postpone failure. For adaptive policies copy the actual choices on their original histories until failure, then continue with an admissible fixed policy. The smaller deficit path is dominated up to the original stopping time, and (1) holds at each of its steps.

Let \(t_i=q_i^*/u_i\), \(f(t)=e^{\theta h}t^{-\theta}\). At \(t_i\) the tangent line is \(a_i(t)=f(t_i)(1+\theta-\theta t/t_i)\). Choose \(B\) such that \(e^{\theta B}>\max_i a_i(0)\). For \(t\ge0\)
\[
 \min(f(t),e^{\theta B})\ge a_i(t)
\]
with equality only at \(t_i\). Since \(P_i f(t_i)/t_i\) is proportional to \(u_i\), (1) implies \(\mathbb E_P e^{\theta Z}\ge1\) at every history. Moreover, along any sequence of admissible kernels approaching equality, the expected nonnegative tangent gaps tend to zero. Each gap is continuous, strictly positive off \(t_i\), and tends to infinity at infinity. Thus \(T\mid i\to t_i\) in probability.

Fix \(K\) large enough that \(-K<h-\ln t_i\) for every \(i\). The bounded continuous function \(\max(-K,Z)\) (of \(T\)) has strictly negative expectation at equality. Therefore there are constants \(\delta,\eta>0\) such that
\[
 \mathbb E e^{\theta Z}<1+\eta\quad\Longrightarrow\quad
 \mathbb E\max(-K,Z)<-\delta.
\]
Choose \(0<c<\min(\theta e^{-\theta K},\eta/(2B))\). For \(F(l)=e^{\theta l}-cl\), monotonicity on \([-K,\infty)\) and the lower derivative bound \(-c\) elsewhere give
\[
 F((l+Z)_+)\ \ge\ e^{\theta(l+Z)}-cl-c\max(-K,Z).
\]
When \(l+Z<0\) and \(Z<-K\), the right side is \(e^{\theta(l+Z)}-c(l-K)\). For \(l\ge K\) this is at most 1. For \(l<K\) it is at most \(F(l-K)\le1\). When \(l+Z\ge0\) simply compare the linear terms.

Thus the conditional drift of \(F\) before stopping is at least \(\min(c\delta,\eta/2)>0\). Sum this drift to the earlier of stopping and deterministic time \(n\). The potential there is bounded by \(e^{\theta(H+B)}\). Let \(n\to\infty\) to obtain the upper order, uniformly over policies. ∎

### Proof at and above the mean threshold

Use the clipped deficit construction again, now with \(t_i=P_i/u_i,\ B>\max_i(h-\log t_i+1)\) positive. The pointwise tangent bound
\[
 Z=\min(h-\log T,B)\ \ge\ h-\log t_i+1-T/t_i
\]
is also valid at zero. Thus \(\mathbb E_P Z\ge h-I\), and sequences approaching equality again have \(T\mid i\to t_i\) in probability. The negative tail is uniformly light since
\[
 P_P(Z<-x)\le\max_i(P_i/u_i)\,e^{-h-x},\qquad x\ge0 ,
\]
by (1). This gives uniform integrability up to any fixed power of \(Z\).

If \(h>I\), reflection only adds to the deficit, so the conditional drift is at least \(h-I\) until stopping. The clipped terminal deficit is at most \(H+B\), hence every policy has mean duration at most \((H+B)/(h-I)\). For the fixed response \(q=P\), write its unreflected sum as \(S_n\). The amount added by reflection up to time \(n\) is \(\max_{k\le n}(-S_k)_+\). Since the steps are bounded with positive mean, there is a small \(a>0\) with \(\mathbb E e^{-aS_1}<1\). Stopping this supermartingale bounds the expected all-time reflection by \(1/a\). At failure the deficit exceeds \(H\), so Wald's identity gives \((h-I)\mathbb E\tau_H\ge H-1/a\), as required.

If \(h=I\), fix \(\epsilon>0\). For all sufficiently large \(K\),
\[
 \inf_{\rm kernels}\ (\mathbb E Z^2+2K\mathbb E Z)\ge\sigma^2-\epsilon.
\]
Otherwise a sequence of violations at \(K\to\infty\) would force \(\mathbb E Z\to0\) and hence \(Z\to h-w_i\) conditionally, contradicting convergence of its second moment. Use \(G(l)=l^2+2Kl\). For a negative unreflected value \(y=l+Z\), replacing \(G(y)\) by zero can lower it by at most \((-K-Z)_+^2\), whose expectation tends uniformly to zero as \(K\) grows by the exponential tail. Thus for large fixed \(K\) the conditional drift of \(G\) is at least \(\sigma^2-2\epsilon\), since \(2l\mathbb E Z\ge0\). The same stopped-drift bound gives
\(\mathbb E\tau_H\le G(H+B)/(\sigma^2-2\epsilon)\).
Send \(H\) to infinity then \(\epsilon\downarrow0\). For fixed \(q=P\), the drift of \(l^2\) is at most \(\sigma^2\) since reflection removes negative values before squaring. Finite mean follows from the upper bound and this policy has bounded one-step deficits. The stopped square thus gives \(\mathbb E\tau_H\ge H^2/\sigma^2\). ∎

### Limits of the comparison

At \(P=u\) the positive load gives the linear case with \(I=0\), and the constant zero-work setting suffices. Without a positive load one may avoid working altogether, so a duration-only goal becomes degenerate. If support is missing, a setting can in some cases deliver a strictly positive minimum net output on every possible input. There is then no general guarantee of interruption. Full support, finite storage and the absence of uncharged independent support are consequential hypotheses. All three asymptotic statements are pointwise in the law and costs. Horizon, response parameters or alphabet size cannot be taken to vary silently with capacity.
