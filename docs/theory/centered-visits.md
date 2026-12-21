# I4j · A finite reduction for stationary fields and the missing constant

[Question and rejected route](../../research/design/I-stationary-constant.md) · [Notation and other constants](visit-constants.md) · [Stationarity identity](stationary-visits.md)

The dates below are successive visits to the same field. They need not correspond to any particular number of years. A temporal assumption on a field concerns its law, rather than the route by which we learned it was eligible.

## 1. The finite result

Consider the same experiment as I4d. Take **any** fixed depths, possibly jointly randomized before taking any observations. Within each observed binary word of length m perform the following operation.

1. Put the first \(a=\lfloor m/2\rfloor\) dates on the left and the other \(b=m-a\) on the right.
2. Keep the nearest hit on each side of this cut if present.
3. If either side is empty, output a word containing only the kept hits. Otherwise repeat the two hits at their observed distance k in both directions to fill the entire word, clipping to its original boundaries.

**Theorem.** The resulting observations have the joint law for a population of independent, randomly phased, one-pulse-per-period fields, with the *same* eligibility probability and the *same* eligible silence curve, including any permanent silence. The population law of periods is independent of the planned depths. On any word already from a one-pulse periodic process the operation is the identity. Consequently for the fixed-depth problem the minimax value for the full stationary class equals that for this periodic subclass, exactly at every finite budget. This holds for any loss depending on the decision, eligibility probability and silence curve, and any constraints expressed only through these parameters. Randomized decision rules are allowed. With eventual detection required, no infinite periods are needed.

### Proof

Write \(h_j\) for eligible silence through j visits. Fix any origin between successive visits. Call the adjacent left and right distances i and j with the nearest possible date numbered one on each side. For finite distances their joint mass at \(i,j\ge1\) is
\[
 g_{i+j-1},\qquad g_k=h_{k-1}-2h_k+h_{k+1}\ge0.                      \tag{1}
\]
Indeed there must be misses on the \(k-1\) intermediate dates and positive bits on both endpoints. Subtract the two shifted events of k misses and restore the event of \(k+1\) misses. For one-sided processes this calculation can be made directly in any larger word, using stationarity to place the cut far enough from the initial date. Equivalently, on a finite observed word the probability of a right hit at j with no left hit is \(h_{a+j-1}-h_{a+j}\), as obtained by summing (1) over \(i>a\). The reflected formula and the empty probability \(h_m\) complete the finite law.

Put mass \(k g_k\) at each finite period k and mass \(h_\infty=\lim h_j\) at perpetual silence. This is a probability law since the nonnegative first differences \(h_{k-1}-h_k\) decrease and sum to \(1-h_\infty\), and \(\sum_{k\ge j}g_k=h_{j-1}-h_j\). At period k choose a uniform phase from k possible positions. Its adjacent distances have joint mass \(1/k\) on \(i+j-1=k\), so the mixture gives (1) and the same censored distances. In particular all \(h_j\) are preserved.

For this periodic population the distances determine the whole observed word. If both hits are present their distance is the period. If only the right reports then \(k\ge a+j\ge b\), precluding a further hit on that side. If only the left reports then \(k\ge b+i>a\). This proves the conversion at each length. Conditioning on all planned lengths and using independence proves the joint statement. Every method for the periodic subproblem can now be used on the full class with identical risk after the conversion. The reverse inequality for minimax values follows by inclusion. This is a reduction for this decision problem, **not** equality of the original experiments for estimating all properties of the sources. For example, the replacement destroys evidence of irregular gaps.

For an envelope imposed only through B, perpetual silence may be kept in the periodic subclass if allowed in the original. For bounded squared loss, one can also approximate a permanently silent component by arbitrarily large finite periods, keeping the given upper bounds because its replacement decreases silence. If the class already requires eventual detection, (1) directly assigns zero mass at infinity.

### Limits to the conversion

One may choose the next fresh field's entire record length using previous fields and still do the conversion on each new word. This need not work for a rule that first sees a prefix and then extends **the same** field. The center moves and an earlier reconstructed bit can change. For instance, a prefix 110 has adjacent hits at the split, forcing the output 111. Extending the original word to 1100 gives a single kept hit at the second position and output 0100. This lack of prefix consistency is material to adaptive designs such as the ones in [I4i](visit-constants.md).

## 2. The reciprocal envelope

For \(H_j=1/(j+1)\), write
\[
                     C=1+\tfrac12\log 2,\qquad l=\log B .
\]
With every bit available and lengths fixed before observing any bits, the minimax mean squared error in the stationary class is equivalent to
\[
                             \frac{l^2}{4 C B}.                    \tag{2}
\]
We give the two bounds, including how continuous randomization is used with **integer** visits. The constant lies strictly between the corresponding mixture and unrestricted-time results of I4i.

## 3. A window around a random center

Apply §1, so it suffices to analyze mixtures of periodic sources. Regard the visits as consecutive integers. Place the origin uniformly within one unit interval relative to the integer grid, independently of everything else. Choose a positive radius r and visit all lattice dates in the centered interval of radius r. Only the consecutive length and the relative positions matter. Endpoint ties have probability zero. At period k, the distances from this origin to the adjacent hits now have the law of \((u,k-u)\) for u continuous uniform on \([0,k]\). To see this, combine the uniform discrete phase with the independent shift of less than one date. Choosing which lattice date is the first observed as a function of shift and radius does not change the uniform phase.

Let \(t=\min(u,k-u)\). Use the following score, with zero score for an empty window.
\[
 S(r,t,k)=
 \begin{cases}
 0 & r<t,\\
 r+t & t\le r<k-t,\\
 k/2 & k-t\le r.
 \end{cases}
\]
When only the closer hit is seen, its distance t suffices. When both are seen, k is measured between the two closest hits straddling the origin. This score can be computed from the converted word. In fact the balanced split determined by the real origin also has sides differing by at most one, and needs only the two nearest observed hits.

Let \(E_k\) average over t with density \(2/k\) on \((0,k/2)\). The two identities are
\[
 E_k\int_0^\infty S\,\frac{dr}{2r^2}=C,\qquad
 E_k\int_0^\infty S^2\,\frac{dr}{2r^2}=\frac{C k}{2}.                \tag{3}
\]
For \(x=t/k\), integration in r gives respectively
\[
 \frac12\left(\log\frac{1-x}{x}+2-\frac1{2(1-x)}\right),\qquad
 \frac{k}{2}\left(2-\frac{3}{4(1-x)}+2x\log\frac{1-x}{x}\right).
\]
Integrate in x with density two to \(1/2\), using the integrals of the logarithm and of x times the logarithm there, \(\log2\) and \((\log2)/2-1/4\).

### A finite rule

Put \(M=\lfloor\sqrt B\,l^2\rfloor\), \(A=1-1/(2M)\), and \(L=\log(2M)\). Independently choose each radius with density \(1/(2A r^2)\) on \([1/2,M]\). Every field receives at least one visit. If Y is its first bit, use credit
\[
                            W=\frac{A S+3Y/4}{C}.                   \tag{4}
\]
Here Y can be the first bit of the **converted** record, so (4) requires no facts about the original process beyond §1. This term covers the small radii missing in the density. For \(r<1/2\) the conditional expectation of S is \(3r^2/k\), giving missing integral \(3/(4k)\), and \(E_k Y=1/k\).

At period \(k\le M\), the remaining missing integral for \(r>M\) is \(k/(4M)\). At \(k>M\) or permanent silence it is enough to bound the residual bias in W by one. The two envelope consequences needed are
\[
 \sum_{k\le M} k\,P(K=k\mid\text{eligible})\le
 2\sum_{j=0}^{M-1}h_j\le 2L+O(1),\qquad
 P(K>M\mid\text{eligible})\le2 h_{\lfloor M/2\rfloor}=O(1/M).
\]
The first follows by summing the triangular silence curve over j for each k and the second by its height at half the cutoff. Thus the squared bias is \(O(L^2/M^2)\).

The main term of \(E W^2\) is bounded using (3). For \(k\le M\) its conditional contribution before dividing by \(C^2\) is at most \(Ck/2\). For \(k>M\) use \(S\le2r\), giving a conditional bound \(2M\), and the small probability of these periods. Cross and bounded terms from the first bit are \(O(1)\) by the first identity in (3). Hence \(E W^2\le L/C+O(1)\).

Each length has expectation \(L/A\), since the shifted lattice has \(2r\) expected points. Allow \(n=\lfloor B A/(L+1)\rfloor\) fields. If the lengths would exceed B report one half. Otherwise average the W and project to the unit interval. Lengths are drawn in advance. Each is bounded by \(2M+1\), so overflow contributes \(o(1/B)\) by [I4i §2](visit-constants.md). Therefore the risk is at most \((1+o(1))L^2/(C B)\), proving the upper bound in (2).

## 4. A lower bound with periodic sources alone

Use the one-dimensional prior argument [I4i §6](visit-constants.md). Fix \(0<\pi_0,e<1\), put \(d=\pi_0(1-e)\), and begin with unconditional masses
\[
 b_k=\frac{2d}{(k+1)(k+2)}+\pi_0 e{\bf1}_{k=1}
\]
at periods k. The remaining mass is ineligible. Put \(D=\lceil l\rceil\), \(N=\lfloor\sqrt B/l\rfloor\), \(w=B^{-1/2}l^{1/4}\), and multiply the period masses by
\(1+s f_k\), where \(f_k=(k/2){\bf1}_{D\le k\le N}\) and \(|s|\le w\). Take the excess out of ineligible mass. The changes are uniformly small in relative terms since \(wN=o(1)\), and
\[
                  \pi'_s=d(\log(N/D)+O(1))\sim d l/2 .
\]
The eligible silence constraints hold uniformly for large B because of the slack e at baseline as in I4i §8.

Consider a record of length m. The information in its exact word is the sum of squared probability derivatives divided by their probabilities. There are three cases.

* **Exactly one positive, at x.** Put \(z=\max(x,m-x+1)\). Any period \(k\ge z\) works with phase probability \(1/k\), and no smaller period does. Thus the word probability is at least \((1-o(1))d/[z(z+1)]\) by telescoping. Its derivative is at most
\[
                 \sum_{k\ge\max(z,D)}\frac{d}{(k+1)(k+2)}
                     =\frac{d}{1+\max(z,D)} .
\]
Each singleton contributes at most \((1+o(1))d\).
* **Two or more positives.** The word reveals k and phase. There are \(\min(k,m-k)\) such phases for \(1\le k<m\), out of k. Their joint contribution to information is at most
\[
             (1+o(1))\frac d2\sum_{k=1}^{m-1}\frac{\min(k,m-k)}{k}
             \le (1+o(1))\frac d2\,m\log 2 .
\]
The inequality compares a decreasing right sum to the integral of \(\min(1,(1-t)/t)\) on the unit interval.
* **No positives.** This word has probability bounded away from zero. Its derivative in magnitude is at most \(\sum_k b_k f_k\min(1,m/k)=O(\min(m/D,1+\log m))\). Its information is \(o(m)\) uniformly, by splitting at \(m=\sqrt D\).

Consequently any collection of preassigned records of total length at most B yields at most \((d C+o(1))B\) information, including after conditioning on the independent design randomness. In (3) of I4i, prior information is \(o(B)\). The lower constant at scale \(l^2/B\) is at least \(d/(4 C)\). Taking \(\pi_0\) to one and e to zero proves (2).

## 5. Interpretation

The periodic class can be difficult because many hits can reveal only a phase and period. The reciprocal envelope adds enough uncertainty in very long gaps for a logarithmic cost of preassigning the durations. No regularity of actual transmitters or environments follows. The reduction removes a potential need to assume periodicity when designing *against* the stationary class for this specific estimand. Its use to synthesize a periodic record must be disclosed whenever such a record is shown. For diagnosis of stationarity, interval correlations or mechanisms, keep the original observations. An invasion, irreversible loss or changing population can invalidate stationarity, even with an unchanged first-hit distribution.
