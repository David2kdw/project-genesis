# I4b · Allow correlated visits and non-geometric silence

2026-12-20 23:08 UTC. The random cutoff idea in [I4](I-budget.md) suggested a simpler deterministic design. Preassign different numbers of visits and estimate each first-hit probability among all cells followed that long. The corresponding indicators within one field have nonpositive covariance, so it suffices for an upper bound to control a sum of one-term variances.

A geometric upper bound on silence may be indefensible. Replace it by any known nonincreasing function H of the number of visits with \(H_0=1\). Only require that a still-undetected *eligible* cell has ex ante probability of first detection after j at most \(H_j\). Assume iid latent histories with no false positives. Do not prescribe hits after the first. A local visit means the next look on a fixed schedule for that cell. No physical-time deadline, free elapsed information or targeted population covariates.

**Proposed general decision result before computation.** Append zero after a hard cost B on the sequence \(H_0,\ldots,H_B\). Take the greatest convex minorant on that finite grid. Its successive drops \(d_j\) decrease to the right. Candidate minimax root mean square error up to universal constants
\[
 \sum_{j=1}^{B+1} \min(d_j,\sqrt{d_j/B}).
\]
Visit counts reaching j should be proportional to \(\sqrt{d_j}\) until \(B d_j<1\). Inverse weights jump only at contacts of the convex minorant, where an upper tail bound is available. Try for a lower bound in the strong class of adaptive methods with the same hard budget, by making only the first hit informative and using two nearby laws. A common early mass leaves slack for moving some probability from infinity to later first reports.

This would give a change in the best attainable rate at exponent one under power-law silence, and preserve the logarithmic improvement for geometric silence, compared with every fixed equal visit count. Test the bound on synthetic geometric, power, step and nonvanishing tails, and derive plausible alternative post-hit behavior. Verify small allocations independently by optimizing over exact worst-case first-hit distributions. Also test failure under violated H. Do not claim to have measured any such H in nature.
