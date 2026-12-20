# B3c · Independent check of an apparently anomalous exponent

2026-12-20 07:05 UTC, before implementing a solver for the comparison model.

The [B3b argument](../../docs/theory/scaling.md) in the synchronous renewal law suggested 1/3 before we read through the critical case of Yahalom, Steinmetz & Shnerb ([arXiv:1902.09538v2](https://arxiv.org/abs/1902.09538v2), hereafter YSS). In their *different*, asynchronous chain they sketch 1/2, report about 0.37 from fits and discuss rare fluctuations. This is a good opportunity to test transfer. No claim that the specific idea or result is absent from later literature.

- Reconstruct YSS's chain from §III and Eq. A1. At each elementary step the state switches with probability 1/(τN) before an encounter as specified under A1. The v2 printed A2, if read literally, puts a separate 1 into **each** of two no-change terms, giving row sum 2. Use the probabilities of remaining and of switching as the totals of those two branches so the row sums to one. Inspect the journal version if legally available. Do not assume the authors implemented a literal transcription.
- Match τ=1, raw amplitude 0.4, one-way loss probability ν=0.1, 0.2 in Fig. 9. Tune the bad state's *linear* drift to exactly zero via the specified probabilities. Use equal initial probability of the signs, starting counts N and floor(N/2) as the caption does not fix this. The caption assigns the higher green curve to ν=0.2. Increased crowding loss may point in the other direction. Check values. The plotted range appears to be ln N about 9.9–13.6. Use a simple grid 20,000 to 1,000,000 for a comparison of fitted slopes, rather than inferring their raw sample.
- Develop a stable first-descent recursion with positive operations and dynamic scaling. Check the calculation against a separate small-N direct linear system and high precision. Study powers of two 64 through at least 2^23, extending to 2^27 if timing permits. Report finite-window and local slopes of ln ln mean lifetime against ln N. Fit slopes only where the double log is defined. Any agreement concerns the specified model and plotting range.
- Attempt to transfer both inequalities for the 1/3 order. A very long adverse spell is one path, but may be much less probable than a shorter spell with rare losses within it. A derivation would be stronger than a fitted line. Give the limitations of either result. Keep this question bounded to calibrating inferences about the effects of a *shared* environment. No inference about alien sociology from the source model.

## Extension before the first-descent computation

Consider the scale \(b=N^{1/3}\), \(n=b^2z\). In the strip with z bounded above and away from zero, the critical sign reduces occupancy by crowding. The leading ratio for a test function \(\exp[-b\Phi(z)]\) suggests the positive solution
\[
 c z(\Phi')^2+\nu z^2\Phi'=\lambda,\quad
 c=2(1-\nu)/(2-\nu),\quad\lambda=1/\tau .
\]
The integral I of this derivative from zero to infinity is finite. For τ=1 and the two ν in the comparison it predicts \(\log E\tau_{\rm loss}\sim I b\), with I around 5.813 at 0.1 and 4.713 at 0.2 (preliminary quadrature). That predicts a higher curve for the smaller loss parameter at sufficiently large N. Test these constants against the recursion. Try to justify the constants using upper and lower tilted barriers, matching to coarse estimates outside the scaling strip.

A similar leading constant may be possible in our original law, replacing the quadratic crowding coefficient by 1/2, c by half the conditional variance per carrier before regulation, and the right side by \(-\log P_{BB}\). This needs control of jump overshoots and of the common record conditional on recruitment. Neither calculation assumes a novel phase diagram.
