# E3 · Finite operation of a mark-powered device

[Design](../../research/design/E-finite.md) · [Second order](../../research/design/E-curvature.md) · [Missed resets](../../research/design/E-reset.md) · [Paid time](../../research/design/E-clock.md) · [Source notes](../../literature/notes/engines.md)

Question under deliberately favorable conditions. Suppose an old mark can be combined reversibly with a new input to yield one independent draw from a *known*, nonuniform difference law P. How quickly can its temporal structure finance continued operation? The costs of the source, the interface and the precision of a prescribed control remain external. All work and fees below are in units of thermal energy. There is no map from clock units to years.

## Complete contacts

![Optimal counts, sign of finite-step corrections, and limited time](../../figures/png/thermal.png)

**A.** An example with P = (.9,.1), ideal mean work I = .368064, load .5I plus .001I per complete contact. Each encounter takes one transit unit plus one per contact. Each curve is divided by its own maximum. Net work, net work per time and the growth exponent of expected lifetime with increasing storage prefer **33, 3 and 25** contacts, respectively. The first yields .159304 net per input, the second .019970 net per time, the last an exponent of 1.24143 rather than the mean-optimal protocol's .56062. The costless slow limit at the same base expense has exponent 1.50809. These compare asymptotic targets. A particular finite reserve can give yet another ordering.

**B.** With M = 1 + number of contacts, let C be the minimum loss relative to the risk-specific ideal work. The residual plotted is M(MC − a). Here P = (.97,.01,.01,.01). Its limiting zero at risk 1.08204 follows from the [signed second order term](../../docs/theory/finite-work.md). The zero for small M moves. At the limit's zero the finite residual is still −.000988 at M = 512. Multiplying once more by M gives −.5058, a numerical indication of higher-order effects. The four-state anomaly prompted the derivation. On a separate five-state law (.92,.02,.02,.02,.02) chosen before the follow-up check, the predicted coefficients at risks .1 and 1 are −.128750 and +.154371, compared with −.128908 and +.153951 at 512. The limit changes sign at .38089. A coefficient changing sign does **not** imply optimized loss increases with extra free contacts.

**C.** Same binary source as A, now allow only a finite total exposure to a rate-one Poisson bath. The schedules use the adjusted geometric construction below. At time 1 even 512 dwells produce just .11420 mean work per input before charges. Plain equal spacing yields .09079. Unlimited switches at fixed exposure still leave a loss, even when switches cost nothing.

Files are deterministic numerical evaluations or diagnostic checks. Repeated parameters, starts and control grids are not independent samples of worlds.

- [paths.csv](paths.csv) has 162 schedules. Six laws, three risk values, M from 2 to 512 in powers of two. The loss columns are **optimal**, **linear** and **fisher**. **fraction** is savings divided by equal-arc loss, at most 2.284% here (four states, risk .5, M = 2). **scaled**, **corrected** and **third** give MC, M(MC − a) and M[M(MC − a) − b]. The largest direct work discrepancy was below 1.6e−15. An independent scalar optimizer for M = 2 in binary cases differed in the first setting by at most 3.3e−9.
- [starts.csv](starts.csv) checks 216 random initial paths at shorter lengths against the default solution. Largest discrepancy in any coordinate below 3e−12. [shoot.csv](shoot.csv) checks 72 two-group symmetric cases via a separate scalar recurrence at 64 decimal digits. Largest double precision discrepancies in node and loss below 2e−9 and 5e−16. The [theory](../../docs/theory/finite-work.md) supplies uniqueness independently.
- [operating.csv](operating.csv) summarizes [scans.csv](scans.csv), 1,326 tested contact counts across 45 combinations of three input laws, three base loads and five per-contact fees. **base** and **fee** are divided by ideal mean work. Twelve cases have negative maximum net mean, even though every base expense alone is below I. Of 33 positive cases, 27 select three distinct counts. **rate** denotes the lifetime exponent, assigned zero if positive growth is unavailable. The three margins at the end of each scan compare with analytic upper bounds on unexamined counts, evaluated in floating point. All positive. These margins do not measure gaps between neighboring candidates. Predictions at small fees are retained raw, including negative asymptotic approximations outside their useful range. **m_prediction** estimates M, one more than J.
- [reset_check.csv](reset_check.csv) checks 144 partial-contact protocols against direct enumeration of reset subsets and a graph solve. Largest absolute errors below 4.5e−15 and 3.4e−16, respectively. [reset.csv](reset.csv) includes 720 rows with both total-time and per-contact-time sweeps. **effective** is 1 plus the sum of tanh(wait/2). **geometric** and **short** give analytic work ceilings, **one** the best constant setting for that total time. **adjusted** uses spacings from the graph along a Fisher arc. This minimizes the [quadratic surrogate](../../docs/theory/partial.md). In six rows it *lost* to equal spacing, by up to .00001701. The construction is asymptotically sharp as the effective count diverges. Neither spacing rule is assumed globally optimal at finite exposure.

## Continuous variation and paid time

![A descending sequence of controls and the regions separated by time and fixed fees](../../figures/png/clock.png)

**A.** Optimal schedules for the binary source, rate cost 10% of maximum initial mean power. A jump at each boundary, with a smooth descent between. The risk variable changes both the selected duration and the setting. **B.** Positive net mean requires the fixed expense to be strictly below the blue curve. A single fixed setting held for a freely chosen time suffices below the dashed line. At fixed expense .5I, moving from 1% to 10% of maximum initial mean power takes the optimum from +.111768 to −.016154. At 1% the best single setting already loses .0234. The corresponding optimized exponent with freely changing settings is .79570 at 1% and zero at 10%. A bound on the **per-input** mean has been optimized here. The time-normalized column is measured at that solution.

- [clock.csv](clock.csv) has 27 cases. Three group pairs (p,q) = (.9,1/2), (.75,1/3), (.97,1/4) with equal masses inside each group. The three base charges are fractions of each law's ideal mean and the three time costs are fractions of its mean initial power ceiling. Twelve positive net cases with freely changing settings, six with one setting. For positive cases, the lifetime exponent of 512 finite dwells approximating the optimal risk curve differs by less than 4.4e−5. A missing value means no positive exponent.
- [clock_check.csv](clock_check.csv) checks 36 profiles at six resolutions. Here fees are relative to the **risk-specific** slope. Independent flux quadrature agrees with analytic durations and work within 7.2e−15 and 3.4e−16. At 1,024 dwells the maximum absolute gap in net objective is below 1.4e−6. Reversals, time perturbations and 32 random protocols plus their reversals per profile failed to exceed the optimum. The [upper bound](../../docs/theory/clock.md) covers arbitrary finite schedules and does not depend on these spot checks.

The distinction between varying levels and holding a single setting presumes a known bath, unconstrained input delivery, instantaneous changes, no microstate observations during an encounter and group-constant controls. The clock counts relaxation time. With fixed rates for control signals, different energy-dependent transitions, or a changing input law during the dwell, the curves need not hold.

## Rebuild from repository root

~~~sh
export OPENBLAS_NUM_THREADS=1
python -m experiments.thermal --workers 4
python -m experiments.thermal_check --workers 4
python -m experiments.contacts --workers 4
python -m experiments.clock --workers 4
python -m figures.thermal
~~~
See [implementation](../../genesis/thermal.py), [partial resets](../../genesis/contacts.py), [paid durations](../../genesis/clock.py). Use the analysis dependencies in the project manifest. Last digits of optimizer and residual checks may vary.
