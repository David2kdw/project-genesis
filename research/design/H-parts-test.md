# H4g · Dynamic cost of imperfect balance across a growing number of parts

20 Dec 2026 around 21:45 UTC. Motivated by [previous failures](H-contrast-drift.md), then [mathematical analysis](../../docs/theory/growing-parts.md). No new many-part simulations. The earlier triples and bipartite at fixed 12 and two parts have already been inspected. Parameters in this series already used in H4b except for new numbers of parts and the initial rounding convention. Use new streams even for the overlaps.

## Physical experiment

Use \(K=m^3\) for \(m=20,40,80,160,320\). The same eight-symbol setting .15, reset .97, survival .99, either one visit or all losers retry once. In the one-visit case use h = 12, m, 4m. For retry use h = 2, 12, m/5, m, 4m. These are separately named series. Each active label can read all marks other than its own. Set \(b=B_* h/(h-1)\) for each h and use the corresponding source. Round \(K\theta\) **once** to the nearest integer and distribute evenly (extra units to the first parts), same two layers. This avoids increasing the rounding error with the number of parts. Follow each history through first reaching or going below half tangency density, and through extinction. Keep censored runs out of the estimates by making the program fail and revisiting any safety limit.

Use 512 independent histories for each of the 40 cells, 20,480 total. Record dates and snapshots after scaled times .1, .25, .5, 1, 2, 4 and 8 at least, in units \(D m\). Record the squared departure \(M_t=\sum (p_{it}-1/h)^2\), the two-date analog \(z_t^\top z_{t-1}\), total and number of nonempty parts. For the share measures report eligibility explicitly, requiring a positive total and **no prior low crossing including this date**. Also report at risk counts and probabilities relative to all starts. Initial rounding, the time of low crossing and selection after that crossing can all matter.

The sampler can avoid an h by h table by sampling how many users of each part are matched to any occupied mark and then just the diagonal counts within those matches. Before substantive runs, verify this kernel against an independent enumeration and test complete updates. Retain enough output to rescore each path without assuming that all steps are archived.

## Forecasts and competing explanations

Compute and freeze the leading predictions before looking at new full histories. The central comparisons are **unadjusted mean scaled time to low** and survival before that crossing at 1 and 2 units, in the groups growing as m and 4m at the two largest sizes. Report deviations at **all** sizes, offsets in the measured means, absolute deviations in observed probabilities and simulation SE. Include additional scaled passage summaries and full times to zero. Secondary mechanism test is the scaled departure \(M_t m^2\) at .25 units compared with (1) in H4g. At later dates attrition induces selection. Include sampling noise and the unconditioned fraction of the original cohort contributing.

* Primary prediction uses \(\gamma=h/m\) for growing series. Use \(\gamma=0\) for fixed h. This is the law (2), with the time-dependent drift computed from the rule.
* All fixed at zero tests applying the fixed-graph limit to every graph.
* Substituting \(\gamma=h/m\) also at fixed h is a finite-size proxy for those series. An immediate stationary cost applies the long-time value of (1) with \(\gamma=h/m\) from the first date. For fixed h also compute the separate lag-one covariance calculation of H-contrast-drift as a constant-cost diagnostic.
* Infinite \(\gamma\) ignores relaxation, letting the penalty increase linearly. No models fitted to the new histories.

Numerical checks should address the time-dependent clock independently of the microscopic count chain. Approximate first passage by a space grid with a time-dependent generator. Check stability by varying the mesh, boundary, time step and horizon. For constant coefficients compare the [scalar solver](../../genesis/passage_law.py) when in range. For varying coefficients use the first zero of the stochastic linear system \(dY=Vds,\ dV=(\lambda-Cm_\gamma(s))Yds+YdW\), starting at \(Y=1,V=0\), as a separate cross-check via \(X=V/Y\). Distinguish errors of time discretization, terminations, Monte Carlo variation and physical approximation.
