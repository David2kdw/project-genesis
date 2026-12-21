# H4j–k · Passage time under a changing access cost

[Question](../../research/design/H-scheduled.md) · [Test design](../../research/design/H-scheduled-test.md) · [Proof](../../docs/theory/scheduled-mean.md) · [Series](../../docs/theory/scheduled-numerics.md) · [Numerical certificate](../../docs/theory/scheduled-check.md) · [Earlier comparison](../residual/)

**Scope.** A finite count process can lose activity when users can no longer exploit marks reliably. In an earlier model groups had different read permissions. Here all marks have the same interpretation. We impose a small systematic decrease in their usefulness at a specified rate from the initial date. There are no evolving group shares in these trials. This comparison isolates the effect of the changing cost on time to first fall to half the critical density. We also save the later time to extinction.

## Prediction

Take \(K=m^3\) positions and scaled time \(s=t/(Dm)\) at update t. In units of the limiting diffusion the cost is \(b(1-e^{-rs})\). Its effect in the original reinforcement coefficient is of order \(1/m^2\). In the tables `four`, `fifth` and `zero` refer to parameters \(\gamma=4,1/5,0\) used to obtain b,r from [H4g](../../docs/theory/growing-parts.md). In `once` an offer has one chance for placement, in `again` some misses get a retry. Both occupied fractions start at the nearest site to .8 (high) or to the critical density (center). At infinite K the high start gives an entrance from the upper end in the rescaled coordinate.

Let \(M(s,x)\) denote the mean remaining time of the diffusion from scaled date s and coordinate x. With \(\ell\) the low threshold, the proposed expansion is
\[
 E T_\ell= Dm\,M(0,x)+c\log K+O(1),\quad
 c=\begin{cases} C_0 & x=0,\\ -C_0 M_s(0,+\infty) & x=+\infty.\end{cases}
\]
At a constant cost the high-start correction vanishes. With increasing cost, arriving late at the slow region means spending **less** time in it. This breaks a cancellation in the two ends of the passage. The theorem concerns a specified rule near a tangency in the deterministic map. It supplies no limit for the finite slopes below with a fixed ratio of largest to smallest K.

The hypothesis followed the unexpected [H4i slopes](../residual/slopes.csv). Retry at \(\gamma=4\) was selected for the largest standardized center discrepancy. Before the new high-start sample we computed the two terms for all specified cases (local commit `df12bf2`). H4k was designed after these numbers were available. Its [polynomial test](../../research/design/H-enclose.md) leaves them unchanged. No external registration.

## New observations in the model

![Passage time gaps, slopes and finite remainders](../../figures/png/scheduled.png)

A and B show the estimated mean time in updates after subtraction of the leading term. C compares the slope over all seven sizes to the predicted coefficient. D subtracts the logarithmic term as well. To show changes of order one, D uses four separate constant references chosen for display, −95 and −102 for retry at 4, −107 and −119 for one attempt at 4, in high and center order. Bars are ±1.96 Monte Carlo standard errors. D separates coincident sizes slightly on the horizontal axis.

Each entry after c is a slope (Monte Carlo SE) of the mean minus the leading term on natural log K, with free intercept and equal weight on each size. Small uses m of 40, 80, 160 and 320. Large uses 320, 480, 640 and 960. There are 8,192 new histories per size and start in each changing schedule. The zero-cost control used 2,048 at m of 80, 320 and 960.

|Placement, \(\gamma\)|Start|c|Small|Large|All|
|---|---|---:|---:|---:|---:|
|Retry, 4|High|5.1835|5.188 (.029)|5.082 (.061)|5.144 (.017)|
|Retry, 4|Center|9.9058|10.127 (.030)|10.039 (.072)|10.088 (.018)|
|One, 4|High|5.0554|4.910 (.019)|4.907 (.036)|4.938 (.011)|
|One, 4|Center|10.2190|10.293 (.019)|10.299 (.037)|10.315 (.011)|
|Retry, 1/5|High|.1285|.246 (.149)|.208 (.464)|.309 (.104)|
|Retry, 1/5|Center|9.9058|10.141 (.129)|10.081 (.412)|10.029 (.092)|
|Retry, 0|High|0|—|—|.715 (.729)|
|Retry, 0|Center|9.9058|—|—|9.602 (.686)|

* **High start.** The two changing schedules at 4 show slopes near five, far from zero and also far from the center slopes near ten. In the retry case the gap moves from −37.47 to +11.71 updates. Removing the predicted log term changes these two levels to −94.84 and −95.07. At zero cost the same start shows no clear trend. The smaller predicted coefficient for \(1/5\) is hard to resolve. Its estimate over all sizes is 2.98 SE above zero, but the large-size slope is only .45 SE above zero.
* **Finite discrepancy.** The seven-size high slope for one attempt at 4 lies **11.05 SE below** the coefficient, and still 4.09 SE below on the large sizes. For retry at 4 the all-size slope is 2.41 SE below. The two center slopes are 9.15 and 9.95 SE above c respectively. Retaining a level remainder matters. For instance one attempt from high at m=960 has mean 16,737.42 (SE .09), leading prediction 16,741.11 and log addition 104.15. The two-term estimate alone is worse in absolute error than the leading estimate there. The expansion allows bounded errors in updates, which can affect the slopes by more than their Monte Carlo SE. The finite data cannot prove boundedness or determine a third term.
* **Independent center check.** Restricted to m=40 through 320, the three c discrepancies from the new histories are +7.39, +3.98 and +1.83 SE for retry at 4, one at 4 and retry at 1/5. The corresponding new slopes differ from the earlier [H4i estimates](../residual/) by −.99, +.39 and −1.27 combined SE. These comparisons retain the earlier numerical predictions for H4i. The earlier results influenced selection. Neighboring slopes share data. No simultaneous significance level is claimed.
* **Numerics.** An independent polynomial residual calculation bounded error in the *computed terms* across 48 rows by \(8.73\,10^{-7}\) updates for the leading mean and \(7.46\,10^{-9}\) for the log addition, including file rounding. These errors are too small to explain the slope discrepancies. They exclude the stochastic chain's finite-size error, its random generator and the structural approximation of a graph by an imposed schedule. The control in the simulation has mean zero under the ideal transition law regardless of the quality of its numerical gradient approximation. Its largest absolute sample mean in units of its own SE was 1.874. Empirical variance ratios before and after the control ranged from 59 to 55,831.

## Archive and checks

In [histories.npz](histories.npz) the prefixes are [forecast](forecast.csv) ids. Suffix `_hits` gives the dates of first low crossing and extinction, `_control` the sum of centered contributions for the first passage, `_first` the initial numbers shown a mark, viable tickets, first placements, retries and second placements. The 356,352 trials used 3,530,409,819 updates to the lower level and 3,689,869,753 through extinction. [effects.csv](effects.csv) reports the raw mean, mean control, adjusted mean, precision and gap. Tail is the additional time after first low crossing. [slopes.csv](slopes.csv) includes every adjacent change, as well as the regressions above. Column `z_constant` compares to zero.

[Series](series.npz), [refinement](resolvents.csv) and [time stepping](timecheck.csv) cover two additional schedules at \(\gamma=1\), which have no new discrete trials here. [Polynomial witnesses](polynomials.json), [continuous bounds](bounds.csv) and [rounding checks](roundoff.csv) are independently verifiable with Python without site packages.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m experiments.scheduled_plan --workers 4
python -m experiments.scheduled_sample --workers 4
python -m experiments.scheduled_score
python -S tools/check_scheduled.py
python -m unittest tests.test_scheduled tests.test_scheduled_check
python -m figures.scheduled
~~~

The second command took about 49 minutes with four workers in the original run. Use `--resume` only with intact matching local batches. The third command onward can use committed files directly. For regenerating the independent witnesses see [H4k §4](../../docs/theory/scheduled-check.md). The simulation uses seed 785017214 with 32 histories per stream keyed by case and batch offset.
