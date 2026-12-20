# B4f · Vary context count without changing the other inputs

**Rationale after B4c.** Every positive extreme had ≥4 contexts. All negative extremes had one. Cue accuracy, H/L, turnover and other inputs also varied. Test whether the number of contexts itself changes the result in each of these six specially chosen settings. The results will be conditional on the choice of extremes. Separate a difference in the distribution of future actions from a claim about infinite-size limits.

Use Sobol indices 118,138,244,86,146,175 from B4c. For each run eight fresh 256-world batches with seeds 1450000 + 100 times index + batch. Hold the initial number, horizon, parameters and repertoire at their B4c values. Compare the following ten arms.

- Reading enabled, contexts C = 1, 4, 16 and 128 with the original visit clock.
- At C = 4, 16 and 128 also update all orientations at each step (one fixed clock per location) at the same nominal q.
- At C = 1 and 16 also reduce record depth to one with the visit clock.
- One blind-from-birth group per index. This comparison can be shared at all C because without absolute-sign policies and without reading, no conditional action probability can depend on C, archive or q. Test the equality against changed C with identical named randomness.

Use independent arm labels for demographic draws and paired external random streams. Summarize survival, occupied fraction and record influence, including early behavior and inactive zeros. Primary contrast at 360 steps is survival at C=16 minus C=1 with the visit clock and original depth, in each of six settings. Use a family of six adjusted paired comparisons with conservative and normal intervals. Endogenous archives require visits before they are useful. A control with very many contexts could approach the blind case at a fixed time even if a smaller set permits sustained use.

**Analytic extension suggested by this experiment, before B4f outcomes.** In the one-mark fixed-policy model with independent visits, replace one sign by C separate registers. On a single visit only one sign evolves. A tensor product of the one-context eigenvector appears to leave the spectral root **unchanged** for fixed C. Check whether the lifetime orders, even the critical coefficient, persist. Contrast a growing or initially empty collection of contexts. This limit cannot interpret the B4f evolving results by itself.
