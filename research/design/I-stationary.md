# I4d · Stationarity of binary reports instead of binomial mixtures

2026-12-20 around 23:25 UTC. The idea occurred during the proof of I4c. No numerical I4 experiments yet. Let \(X_i\) be the bits on successive scheduled dates. Under stationarity,
\[
 P(X_1=1,X_2=\cdots=X_i=0)=h_{i-1}-h_i,
 \quad h_i=P(X_1=\cdots=X_i=0).
\]
This is the tail of the conditional credit experiment in [I4c](I-return.md), multiplied by the first-detection probability. It both gives discrete convexity of h and identifies the distribution of credit with increments of first-hit probabilities. No independence across dates is needed for that identity. Check hitting-time, return-time and Kac precedents.

Try to prove analogues of all the rates in I4c, including both lower bounds, by mixing randomly phased, strictly periodic signals. A signal with one positive report per k visits has \(h_j=(1-j/k)_+\). These triangles can generate any convex survival through a finite budget, allowing arbitrarily long periods for a uniform approximation of a positive flat tail. Replace the double probability perturbation by a half-period perturbation cancelling the short records exactly. Check the distinction between the lower hull of H alone and the hull with an artificial zero after the budget in I4b.

A separate concern is how robust any advantage is to changing the assumption of stationarity. How many allowed departures force the first-hit rate? Try small known levels of contamination where the contaminating population also satisfies H but has arbitrary post-hit bits. Separate bias from extra expenditure. Check whether the hit-then-revisit strategy breaks down even if **every first-hit probability stays the same**.
