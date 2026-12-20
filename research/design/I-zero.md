# I2 · Follow a possible failure of global identification

2026-12-20 22:36 UTC. While reading targeted precedents for [I1](I-intervals.md) I found Huynh & Hwang, [arXiv:2304.02851v1](https://arxiv.org/abs/2304.02851v1), especially §§2.1, 3.1 and 6. §2.1 explicitly states identification with at least three visits when some individuals persist and others are redrawn. That is an important special case of I1. §3.1 also asserts identifiability with at least **four** visits in a model with an added probability that the entire site is unoccupied. The distinction between an empty field, a missed visit and a whole field incapable of supporting the activity is directly pertinent to this project.

Test the latter assertion as a question about *global* uniqueness. For comparable cells with common q and only full-span plus single-visit activity, write the uninflated probability of no detection on k specified visits as
\[
 V_k=\exp[-a k - b(1-t^k)],\qquad
 a=\mu(1-c)q,\quad b=\mu c,\quad t=1-q.
\]
With structural emptiness, replace this by \(1-\psi+\psi V_k\). Does knowledge of k = 1,2,3,4 determine the four interior parameters? Being locally full rank would not settle that.

For a candidate uninflated law \(U_k=1-x+xV_k\), use second differences \(D_i=\Delta^2\log U_i\). These must form a geometric sequence. Seek a **second** root of \(D_0D_2-D_1^2=0\) on \(0<x<1\), check all inequalities including positive singleton component, and either certify existence by strict signs and continuity or explain why an apparent numerical root fails. Small q is promising because the leading difference is related to a fourth cumulant contrast. Explore larger visit counts if a collision occurs. Verify whether any argument or amendment elsewhere resolves it. Avoid assigning errors to versions or proofs we have not consulted. This is an exploratory algebraic question, no numerical root tested yet.
