# F5d · Predicting finite lifetimes when two settings can both persist

[Design](../../research/design/F-predict.md) · [Theory](../../docs/theory/joint-limit.md) · [Numerical diagnostics](../exchange/README.md) · [Finite projection](../../genesis/crossover.py) · [Study configuration](../../configs/crossover.json)

At fixed single-setting copy error \(\mu\), a scalar critical limit loses the initial sign. The [earlier finite study](../offer_time/README.md) exposed large misses. New combinations of \(\mu,K\) were selected to test a proposed mechanism, with the product \(h=\mu K^{1/4}\) held fixed across each size series. The condition \(\mu\le.02\) excludes only the lowest capacity at the highest h. The model, starts, scoring and numerical forecasts (Git 6287c0d) were fixed before these trials. Investigators could see earlier trials and saw partial results as the new job progressed. No lifetime coefficients are fitted to this panel.

In each cell retune the priority of a local claim to the critical value at the actual error in independent-offer placement. Launch all K sites with one common setting or independently fair reading and writing settings, both with blank first marks. In a third start launch only \(H=\sqrt K\) sites, with a 3 to 1 mixture of the two self-matching pairs in their limiting mark proportions rounded to whole sites. The [construction](../../experiments/crossover.py) uses the two signs as arbitrary labels. All observations include extinctions. Errors are forecast minus the mean in the corresponding sample of the finite process. Divide lifetimes and active counts by H.

![Predictions and observed mean durations of the finite machines](../../figures/png/crossover.png)

The panels show all 33 cases. Points and vertical bars are means and ±1.96 Monte Carlo standard errors of the finite simulation. Lines connect forecasts and narrow shading shows simulation uncertainty on the two diffusion means. The horizontal two-variable prediction reuses the same predicted value across capacities. The third row uses a different initial population and a different vertical scale.

## Mean lifetime

| Forecast | Mean absolute error | Largest error | Mean absolute relative error | Outside ±1.96 combined SE |
|---|---:|---:|---:|---:|
| Fixed-error scalar | 3.137 | 13.377 | 15.67% | 27/33 |
| Joint two-variable limit | .805 | 3.408 | 4.81% | 18/33 |
| Joint with finite-error substitution | .324 | 1.407 | 1.85% | 8/33 |

Means weight cells equally despite unequal numbers of independent trajectories. Relative errors use each observed mean as denominator. All 57,600 durations are uncensored. The substitution projects the finite-error deterministic quadratic drift and uses a consistent gap, with an approximate noise assignment. No proof of that substitution at finite error is assumed. It has the smallest absolute error in 21 cells. The raw joint prediction wins 8 and the scalar 4. The eight adjusted misses are all at the two smaller sizes. Five are at the lowest h. Combining SEs accounts for sampling both the forecast and the finite histories, with independence across those two sources. It does not cover the continuum approximation, time-stepping bias or multiplicity. Cells sharing a prediction and checkpoints within a cell are correlated.

| Cells | Scalar MAE | Joint MAE | Adjusted MAE |
|---|---:|---:|---:|
| Common, 11 | 6.012 | 1.058 | .514 |
| Fair, 11 | 2.193 | .966 | .274 |
| Prepared mixture, 11 | 1.205 | .392 | .184 |
| h = 1/16, 12 | 6.435 | .434 | .442 |
| h = 3/16, 12 | 1.890 | .705 | .299 |
| h = 7/16, 9 | .401 | 1.434 | .200 |
| K = 2¹⁴, 6 | 3.694 | 1.207 | .637 |
| K = 2¹⁸, 9 | 2.770 | 1.210 | .324 |
| K = 2²², 9 | 3.063 | .563 | .212 |
| K = 2²⁶, 9 | 3.206 | .375 | .228 |

A useful counterexample to a blanket preference for the joint law occurs at h = 7/16, K = 2¹⁸, fair. The observed mean is 18.391 ± .198 SE. Scalar gives 18.326, joint 14.983 and adjusted 18.600. The unmodified joint law loses the change in local coefficients with error. At h = 1/16, K = 2²⁶, common, the measured 28.180 ± .475 contrasts with a scalar 14.803, joint 27.980 and adjusted 27.917. At the lowest h the raw joint method has slightly lower mean absolute error than the adjusted method.

## Beyond the mean

At time 10H the unweighted mean absolute errors over 33 finite conditions are

| Observable | Joint | Adjusted |
|---|---:|---:|
| Alive | .02504 | .01189 |
| Active / H | .13074 | .05228 |
| Signed writer imbalance | .01420 | .00973 |
| Absolute writer imbalance | .01722 | .00922 |

The last two measure the difference in current writer counts, divided by current activity and set to zero at extinction. Live-only means in the files are additional descriptive estimates. The early trajectory is harder. At H renewals activity MAE is 2.467 for joint and 2.493 for adjusted. In particular at K = 2¹⁴, h = 1/16, common, the adjusted prediction is **39.525** against **21.000** observed. Replacing a finite start by a singular dense entrance loses the approach from occupied capacity. Agreement of average lifetimes cannot certify the whole path.

## Replay

    export OPENBLAS_NUM_THREADS=1
    python -m unittest tests.test_crossover tests.test_exchange
    python -m experiments.crossover_forecast --workers 4
    python -m experiments.crossover_sample --workers 4
    python -m experiments.crossover_score
    python -m figures.crossover

The finite sample took about 175 CPU minutes in this environment. Use just the score and figure commands with the archive to check the tables quickly. The simulation writes the same canonical filenames. Use a separate checkout for a clean comparison.

* [Forecast keys](forecast.csv) map each case to one analytic scalar mean and two entries among the 42 distinct [diffusion forecasts](sde.csv), each with 16,384 trajectories. One absolute paired deviation of the direct duration from the occupation estimate exceeded 1.96 SE (largest 2.29). [Profiles](profiles.csv) report predicted checkpoints.
* The npz files store duration in rounds and the census at zero and each listed multiple of H. Census dimensions are trajectory, checkpoint, writer, reader, old mark. Index 2 on the last axis means blank. Use NumPy with allow_pickle=False. The [score script](../../experiments/crossover_score.py) checks the prepared launches, nonnegativity, capacity and the exact extinction indicator at every observation.
* [Durations](durations.csv), [finite profiles](histories.csv), [individual errors](scores.csv), [group summaries](summary.csv) include all cases and the scheduled rounds 1, 2, 5, 10, 15, 20, 30, 40 and 60 in H units.
