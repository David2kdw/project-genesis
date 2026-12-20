# Equal availability with opposite effects on inherited labels

[Original question](../../research/design/H-hidden.md) · [Candidate statistics](../../research/design/H-statistics.md) · [Uniform service](traffic.md)

Consider k fixed labels (\(k\ge2\)) carried by exactly copied, fully equipped controllers with the same compatible interpretation. A label remains unchanged on all successful copies. In this experiment labels can be assigned by an investigator. The controller never reads its own or anyone else's label. A filter acting before the operation transmits a stored symbol from the same label with probability u and one from another label with probability h. It supplies an independent uniform blank in all other cases. Decisions are independent given placements. Nothing else is changed, including a mark's location and its opportunity to be read.

Use the unreserved blind service of [H1](traffic.md), with one visit and a possible second blind visit per unsuccessful viable ticket. We compare filters with the **same mean visibility at label balance**
\[
       \kappa=[u+(k-1)h]/k,\quad
       \delta=u-h,\qquad h=\kappa-\delta/k,\quad u=h+\delta.
\]
Both probabilities must be in \([0,1]\). Assume \(0<\kappa<1\) and keep all physical and visibility parameters fixed as capacity K grows. Positive δ favors continuity within a label. Negative δ favors access from outside. The neutral filter (\(\delta=0\)) still gives preference-independent access to a fraction κ of stored marks.

## Exact transition and two observation schemes

At time t the observer has the current count and the previous count (initially specified). The old writers are precisely the previous active users. Assign the current users uniformly without replacement to the K sites. This can be deferred from the previous placement, by exchangeability of the final injection conditional on the winners. Each assigned user makes its attempts according to the thermal rule, writes a mark and contributes 0, 1 or 2 viable tickets. After placement, count winners by label but defer their exact locations until the next step. By symmetry the winners are a uniform subset of the viable tickets conditional on how many were seated. All counts are pre-operation counts at integer times. Nothing here requires an independent redraw of the old environmental signal, since the additive increments are fresh and blank masks independent. The count reduction would require rechecking for nonuniform destinations or persistent private memory.

Let \(Z_t\) be the total viable tickets **before** placement, \(N_t\) the active count. Consider observing
\[
 {\cal A}_T=(Z_t,N_{t+1})_{0\le t<T},
 \qquad {\cal B}_T=(N_{t+1})_{0\le t<T}.
\]
Neither experiment sees locations, labels, transmission flags or compatibility judgments. Under A one could also reveal the totals of first and retry draws and winners, since their conditional laws given \(Z_t,N_{t+1}\) do not depend on δ or the hidden labels and winners by label are still a uniform subset. The distinctions below are between **specific pairs** of known mechanisms with equal prior probabilities and the same initial data. There is no fitting of unknown nuisance parameters.

Write the current label fractions relative to K as
\(x=n\mathbf1/k+E y\), previous fractions \(x^-=m\mathbf1/k+E w\), with \(n=N_t/K,\ m=N_{t-1}/K\).
Columns of E are any orthonormal basis of the plane perpendicular to the all-ones vector. Thus \(y,w\) are contrasts in **absolute** fractions, not shares conditional on presence. Write a and b for blank output and the improvement from an unmasked compatible mark as in H1. With \(V_{ij}=h+\delta\,{\bf1}_{i=j}\), \(e_i=\sum_j V_{ij}x^-_j\),
\[
 A(m)=a+b\kappa m,\quad z_i=x_i(a+b e_i),\quad
 P=\sum_i z_i=n A(m)+b\delta\,y\cdot w.                   \tag{1}
\]
The conditional means of the viable ticket counts are exactly \(K z_i\), **including at finite K**. Only the second term in the formula for P distinguishes the filters in the aggregate mean at the same state.

Write \(c(P)=S(P)/P\) with \(c(0)=1\). The deterministic limit advances n and y to
\[
      n'=S(P),\qquad y'=c(P) E^T z.                       \tag{2}
\]
The proof is by sampling without replacement, independent operation and the H1 occupancy law. In exact balance \(y=w=0\) this gives the same aggregate trajectory for every δ, started at any two balances. At the **upper** fixed point \(N>0\) of (2) on this balanced subspace assume the strict two-root regime of H1. Write \(A=A(N), L=NA,\ c=S(L)/L=1/A,\ s=S'(L)\). Here L denotes viable load. In H1 the energy of an activation was also denoted L, and will not occur in these calculations. The coefficient of the linearized contrast is
\[
 y'=y+C w,\qquad C=\frac{b\delta N}{kA}.                 \tag{3}
\]
The aggregate linearization is stable and has no terms from y,w. The contrast block has roots of \(r^2=r+C\). For positive δ one real root is strictly above one. Zero δ gives exact conservation of fluid proportions wherever defined. Negative δ puts both roots strictly inside the unit disk, since \(-1<C<0\). Thus the same rule-independent high-density trajectory can be unstable, neutral or attracting against small disturbances of composition. No mind, preference of a recipient or group objective is required.

## Innovations and observations near balance

Let \(T_{\rm site}\) be the number of viable tickets from one active controller with a stored compatible symbol available to the operation with probability \(\kappa N\), otherwise a blank. Its law is the corresponding mixture of rows of the [work and delivery kernel](conventions.md). Define
\[
\begin{aligned}
 V &= N\,{\rm Var}(T_{\rm site})-b^2 N^3\kappa^2(1-N),\\
 V_c&=(N/k)\,{\rm Var}(T_{\rm site})-b^2(N/k)^3\delta^2,\\
 D&=c^2 V_c+(N/k)(1-c),\\
 U&=s^2 V+W .
\end{aligned}                                                   \tag{4}
\]
Here \(W\) is the conditional placement variance at load L in (6) below. V without indices denotes a scalar. The one-step innovations in viable fraction, final density and each contrast direction, multiplied by \(\sqrt K\), have limiting joint centered Gaussian law
\[
             (\xi,\ s\xi+\zeta,\ e),\qquad
 \xi\sim{\cal N}(0,V),\quad \zeta\sim{\cal N}(0,W),\quad
 e\sim{\cal N}(0,D I_{k-1}),                                      \tag{5}
\]
where the three primitive errors are mutually independent. In particular **V and U are invariant across δ** despite different noise in individual labels and different label dynamics.

To obtain (4), each individual of type i has variance from the mixture with probability \(e_i\). Two distinct individuals of labels i and j have conditional covariance
\[
 -\frac{b^2}{K-1}\left(\sum_l x_l^- V_{il}V_{jl}-e_i e_j\right).
\]
This follows by excluding repeated use of the same old site. Summing and dividing by K gives V at balance since every column of V averages to κ there. On the contrast subspace the negative matrix correction has eigenvalue \(-b^2(N/k)^3\delta^2\). The covariance of the total with each contrast vanishes by permutation symmetry. Conditional on the total seated count and viable label totals, the hypergeometric covariance of the winners divided by K tends to \(S(P)(1-c(P))[\operatorname{diag}(\ell)-\ell\ell^T]\) for \(\ell=z/P\). Projection gives the second term of D. Changes in total placement do not affect the linearized contrasts when the viable mix is balanced.

For any positive viable load z define \(f=1-e^{-z},\ W_f=e^{-z}-(1+z)e^{-2z},\ u_2=e^{-\eta(z-f)}\). Then
\[
 \begin{aligned}
 D_f&=u_2[1-\eta(1-f)],\qquad D_{ff}=\eta u_2[2-\eta(1-f)],\\
 W(z)&=D_f^2 W_f+(1-f)u_2(1-u_2)
           -(1-f)^2\eta^2(z-f)u_2^2,\\
 B_S(z)&=D_f z e^{-z}/2+D_{ff}W_f/2
                 +(1-f)u_2\eta^2(z-f)/2.                       \tag{6}
 \end{aligned}
\]
Use \(W=W(L)\). The first and second derivatives here are with respect to the **first** fraction covered, holding total viable load fixed. The first fraction F has conditional mean \(f+ze^{-z}/(2K)+O(K^{-2})\) from the exact empty-box probability, and variance \(W_f/K+O(K^{-2})\) by the two-box probability. Given F, each unfilled site is missed by all retries with probability \((1-\eta/K)^{K(z-F)}\); for two unfilled sites replace η by \(2\eta\). Expanding these probabilities gives the last two terms of W. Propagating the first-pass fluctuation through \(1-(1-F)e^{-\eta(z-F)}\) gives the first term. The analogous expectation expansion gives the conditional mean final density \(S(z)+B_S(z)/K+O(K^{-3/2})\). Moment bounds justifying the Taylor remainders are given below.

Under neutrality let \(P_0=n A(m)\) and \(V(n,m)=n\,{\rm Var}(T_m)-b^2 n^2\kappa^2 m(1-m)\) with the mixture probability \(\kappa m\). The exact conditional mean count given just the two latest totals is, uniformly near N,
\[
 E_0[N_{t+1}\mid n,m]=K S(P_0)+B_S(P_0)+S''(P_0)V(n,m)/2
                   +O(K^{-1/2}).                                \tag{7}
\]
The constant correction matters if collecting order K measurements. Without reservations the two-count process is exactly Markov under the neutral filter. The formulas use each current individual's ticket variance **including** the random incoming category. Treating all old marks as independent would overestimate both V and U.

## The two detection scales

Suppose both initial dates have exactly \(\operatorname{round}(KN/k)\) individuals of each label, hence \(n,m=N+O(1/K)\), and the current assignment is uniform as above. The next results concern total variation TV between the exact observation laws at δ and zero. Accuracy below always means the best possible probability of a correct binary choice under equal prior probabilities, \((1+{\rm TV})/2\). Use
\[
        J_{\cal A}=1/\sqrt V,\qquad J_{\cal B}=s/\sqrt U .
\]
Define the standardized innovations
\[
 X^{\cal A}_t=\frac{Z_t-KP_0}{\sqrt{K V}},\qquad
 X^{\cal B}_t=\frac{N_{t+1}-E_0[N_{t+1}\mid n,m]}{\sqrt{K U}}.
\]
Equation (7) may replace the centering in the latter. These statistics use only the designated data and known model parameters.

### Preference within labels

For \(\delta>0\) let \(r>1,\ l<0\) be the two roots in (3), and write
\[
 F_*=\frac{D r^2}{(r-l)^2(r^2-1)},\quad
 J=J_{\cal A}\ \text{or}\ J_{\cal B},\qquad
 \Lambda_{K,T}=\frac{b\delta J F_*}{r}
       \sqrt{\frac{r^{4T}-1}{K(r^4-1)}}.                         \tag{8}
\]
If \(\Lambda_{K,T}\to\lambda<\infty\), the limiting accuracy is that for distinguishing a standard normal Z from \(Z+\lambda Q\), Q an independent chi-square with k−1 degrees of freedom. It is attained in the limit by thresholding
\[
                  \frac{\sum_{t<T} r^{2t} X_t}
                       {\sqrt{\sum_{t<T}r^{4t}}}.               \tag{9}
\]
For \(\lambda>0\) the density ratio of the second distribution to the first is \(E\exp(\lambda Q x-\lambda^2 Q^2/2)\), strictly increasing from zero to infinity. At its crossing d of one the limiting accuracy is \([\Phi(d)+1-E\Phi(d-\lambda Q)]/2\). For \(\lambda=0\) it is one half. If \(\Lambda_{K,T}\to\infty\) optimal accuracy tends to one, using just an initial segment if necessary. Thus the transition lies within bounded shifts of \(\log K/(4\log r)\). The fractional part of this time can matter in (8).

### Preference across labels

For \(\delta<0\), put
\[
       \alpha=b\delta(k-1)\frac{D}{-C(1+C)(2-C)}<0.
\]
If \(T/K\to\tau\) with \(0<\tau<\infty\), the limiting accuracy is
\[
             \Phi\left(\frac{|\alpha|J\sqrt\tau}{2}\right).
                                                                    \tag{10}
\]
An asymptotically optimal rule selects δ when \(T^{-1/2}\sum_{t<T} X_t\) falls below \(\alpha J\sqrt{\tau}/2\). For \(T=o(K)\) the accuracy tends to one half, and for \(T/K\to\infty\) it tends to one. These claims require δ fixed. The limit \(\delta\uparrow0\) of the drift coefficient need not agree with setting δ to zero first, since the relaxation time then diverges.

[Proof of the observation limits](audience-proof.md). In both cases, keeping the viable ticket total improves the information constant strictly because W is positive. These are bounds on hypotheses within a specified family. They do not show that a passive observer of light from a planet can measure any of the fractions, and do not transfer to arbitrary selection of observation times.
