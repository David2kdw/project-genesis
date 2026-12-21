# I4k · Sharp leading costs without a pilot or overflow fallback

[Proposed rule](../../research/design/I-renewal.md) · [Limits](visit-constants.md) · [Centered history](centered-visits.md)

## A stopped-average bound

Let fields including their design randomization be iid. In a hypothetical experiment without a budget let one field require X integer visits in \([1,K]\) and give a real credit Y with finite second moment, \(E X=c,\ E Y=\mu,\ \operatorname{Var}(Y)=v\). No independence of X and Y within fields is required. Laws, K and moments may depend on the budget B. Average the **completed** credits, then project to the unit interval, returning one half if no credit was completed. The target p lies in \([0,1]\).

For any \(0<\delta<1\) with \(n=\lfloor(1-\delta)B/c\rfloor\ge1\),
\[
 E(\widehat p-p)^2\le
 \left\{|\mu-p|+\frac{\sqrt v}{n}
       \left(\sqrt{\frac{B+K}{c}}+\sqrt K\right)\right\}^{\!2}
       +\exp\left[-\frac{\delta^2 B}{2K(1+\delta/3)}\right].           \tag{1}
\]
In particular the root term added to the absolute bias is \((1+o(1))\sqrt{cv/B}\), with negligible exponential error, for \(K=O(\sqrt B\log^a B), c=O(\log^a B)\) with fixed a and e.g. \(\delta=B^{-1/8}\). This is an upper bound, not an assertion of unbiasedness or of a normal distribution. The rule itself has no \(\delta\) or c parameter.

**Proof.** Put \(D_j=\sum_{i=1}^j X_i\), \(\tau=\min\{i:D_i>B\}\), \(N=\tau-1\) and \(Z_i=Y_i-\mu\). The events \(i\le\tau\) depend only on fields before i, and \(\tau\le B+1\). Thus \(c E\tau=E D_\tau\le B+K\), and
\[
 E\left(\sum_{i\le\tau} Z_i\right)^2=v E\tau
\]
by conditioning on those earlier fields in each cross term. The discarded square satisfies
\[
 E Z_\tau^2 =
 \sum_{j=0}^{B}\left[\sum_{i=1}^{B+1}P(D_{i-1}=j)\right]
                 E[Z^2 {\bf1}_{X>B-j}]\le E[XZ^2]\le K v.
\]
Indeed strictly increasing cumulative costs visit each j at most once. This accounts for **preferential exclusion of expensive fields**. The triangle inequality in mean square bounds the norm of the sum of completed centered credits by the sum of the two square roots. On \(N\ge n\), use \(1/N\le1/n\), another triangle inequality and projection. On \(N<n\), use loss at most one. This event is \(D_n>B\) with \(E D_n\le(1-\delta)B,\ \mathrm{Var}(D_n)\le KB\). Bernstein's inequality gives the exponential term.

For a fixed-length design draw X's in advance, keeping the longest prefix that fits before taking observations. For an adaptive procedure, spend visits to the very last one, dropping a partial record if necessary. Whether a credit has completed is decided online from the observations obtained. Both conventions have the same N as in (1) under coupling to independent hypothetical fields. In particular an exactly exhausted budget retains the last completed credit. Do not discard it simply because no budget remains. A partially observed final field contributes nothing to the estimate.

## The seven rules used in the trials

The first six rules attain the corresponding constants in [I4i](visit-constants.md) and [I4j](centered-visits.md) by (1). Use \(l=\log B\), \(M=\lfloor\sqrt B\rfloor\), \(Q=\lfloor\sqrt{B l}\rfloor\), \(k=\lfloor\sqrt l\rfloor\), \(D=\lfloor l^{1/4}\rfloor\), \(R=\lfloor M/k\rfloor\). Sizes are at least one. Let \(L_m=\sum_{j=1}^m1/j\). The budget is large enough for these choices in all the trials.

1. **Fixed first.** Draw an independent maximum J with \(P(J\ge j)=1/j,\ 1\le j\le M\). Use all J visits, crediting the date of first hit if any and zero otherwise. Mean cost \(L_M\), mean credit \(\pi(1-h_M)\), second moment \(\pi\sum_{j\le M} j(h_{j-1}-h_j)\le\pi L_M\). These identities follow by conditioning on the first-hit date. Thus \(cv\le \pi L_M^2\). The design charges all fixed visits, even those unnecessary for this statistic.
2. **Recycle first.** Same rule but stop at the first hit and transfer the savings to later fields. The credit distribution is unchanged for one complete field and \(c\le(1-\pi)L_M+\pi Z_2\). Thus \(cv\le(\pi(1-\pi)+o(1))L_M^2\). The before-and-after comparison of these two procedures uses all scheduled visits as its unit.
3. **Centered.** Use (4) of I4j with radius cutoff \(\lfloor Q/2\rfloor\). Here \(cv\le(1+o(1))l^2/(4 C)\). The absolute bias bound \(O(\log Q/Q)\) remains \(o(l/\sqrt B)\). Both the expected number of visits and the radius distribution are as specified in I4j.
4. **Count.** Use the preassigned binomial-count rule of I4i §5 with length cutoff Q. Then \(cv\le(1+o(1))l^2/(4 Z_2)\) and the same bias order holds. This rule requires conditional independence with a common probability within a field.
5. **Block.** Follow k starts through their capped returns as in I4i §4. Use \(Y=S/k\). Here \(c\le k+L_k\), \(v\le2 L_M/k+2\), giving \(cv\le(1+o(1))l\). It suffices that the eligible series is stationary.
6. **Several waits.** Wait at most k initial visits, followed on success by D fresh waits capped at kR as in I4i §5. Divide each wait by k rounding up, then average. With no initial success give zero credit. Then \(c\le k(1-\pi)+\pi(D+1)L_k\), \(v\le\pi(1+2/D)(1+L_R/k)\), giving \(cv\le(1+o(1))l/8\). This rule requires the same conditional independence as the count rule.
7. **Single start.** Set k=1 in the block rule only. This uses (1) with \(c\le1+\pi,\ v\le2\pi L_M\), giving \(cv\le (2+o(1))l\). It serves as a comparison for reusing visits across starts. This is a different way of using a finite budget than [I4f](visit-risk.md), which realizes a specified projected estimator exactly.

All first-hit or waiting rules have squared bias for one complete field of order at most \(1/B\) under their assumptions, since \(kR\sim M\). The formulas neglect no pilot cost because none of these procedures uses a pilot. The fixed count and centered rules can choose long records with non-negligible probability in practical samples. This is one reason to evaluate the stopped averages directly with a finite budget.
