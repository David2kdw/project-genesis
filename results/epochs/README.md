# D2e–h · Can traces collectively identify which state is current?

[Chinese research log](../../research/journal/14-order.md) · [Balanced theorem](../../docs/theory/epochs.md) · [Finite reader and numerical bounds](../../docs/theory/finite_epochs.md) · [Demographic asymmetry](../../docs/theory/asymmetry.md)

Two underlying contrasts, an unknown translation, one shared change of variance 2, independent Gaussian observation errors of variance \(s\). The objective is minimum worst-location MSE averaged over the change and observations. Physical costs and formation of the records are omitted. A reader in the first study gets N (an independently fallible binary date per record) or E (an exact date on a random subset, otherwise blank), with equal total mutual information about dates. The second study gives no date reports.

![Date budget reversals and unmarked order errors](../../figures/png/orientation.png)

A shows **limiting** E over N risks at \(s=.125\), after the number of traces goes to infinity, with the three enclosed comparisons marked. B instead simulates finite unmarked archives with 70% old traces in expectation at the same measurement variance. The third moment uses the specified direction. The unsigned and reversed cases illustrate two different interpretation failures. The oracle is given the population mean and unsigned gap. Bars are two Monte Carlo standard errors, sometimes smaller than the markers.

## Balanced times, both states equally frequent in expectation

[Design](../../research/design/D-nonlinear.md) · [Limiting risks](limits.csv) · [Noise crossings](thresholds.csv) · [Large budgets](tail.csv)

| Total bits | Unrestricted N | Unrestricted E | Better | Linear N | Linear E |
|---:|---:|---:|:---:|---:|---:|
| 1 | .184101 | .197210 | N | .237075 | .233840 |
| 4 | .020093 | .016106 | E | .091977 | .045441 |
| 16 | .000489 | .000668 | N | .026674 | .008228 |

All three comparisons at \(s=.125\) have [nonoverlapping integer enclosures](certified.csv). By continuity this implies at least two changes with budget. In 39 of 121 selected noise and information combinations the limiting ranking changed when readers could use the measurements themselves to help identify the epochs. The computation does not estimate the probability of such a reversal. The binary sign integrals and [separate normal and Poisson integration](quadrature.csv) agree within \(1.47\,10^{-14}\) relative on this grid.

Below or at about 1.62525 bits N wins at every positive variance. Above that budget there is one noise threshold per budget. E wins below it. It approaches zero at large budgets, where the limiting N/E ratio tends to \((2\ln2)^{-3/2}\approx .61266\) for fixed noise. The reverse order of the two limits is a different question.

## A poor reader is not an impossibility bound

- [Paths](paths.csv). 27 physical settings, 16,384 paired histories per setting, 32, 256 and 2,048 traces. The maximum absolute discrepancy of simulated linear loss from theory is 2.43 empirical standard errors. The moment approximation to the limiting reader lost to the linear baseline on six of the 54 protocol means, five at 32 traces. It can misplace the unordered levels when the counts are unbalanced by chance.
- [Finite plan](../../research/design/D-small.md) and [mask comparisons](mask_check.csv). 3,584 comparison archives with at most 14 records. The maximum absolute mean and conditional variance differences between direct enumeration and the two-level grid were \(2.34\,10^{-10}\) and \(3.81\,10^{-10}\). [Finite runs](finite.csv) use 147,456 new paired archives at size 32. On the first 256 pairs per setting a finer shifted grid and larger domain changed both quantities by less than \(7\,10^{-12}\). These checks supplement the real-arithmetic error analysis. They do not bound general roundoff.
- The table's minimax column estimates expected posterior variance. The excess columns estimate additional risk by squared displacements from the minimax reader. At \(s=.01\) and 16 bits the two best finite risks are about .00069, while moment excess alone is about .0157. Neither protocol can deploy the oracle. The true ordering was unresolved at this precision.
- [Paired replication plan](../../research/design/D-joint.md), [summaries](joint.csv) and [512 block means per setting](joint_blocks.csv). At each of two selected settings, 131,072 independent pairs. The prespecified pooled estimate of E minus N was \(3.75\,10^{-5}\) at \(s=.125\), approximate 97.5% interval \([1.45,6.04]\,10^{-5}\). At \(s=.01\) it was \(-1.70\,10^{-7}\), interval \([-1.21,.87]\,10^{-6}\). This remains unresolved. These normal approximations ignore discretization and exclude model uncertainty. The largest .1% of centered observations account for about 33% and 45% respectively of the sums of squares. Conditioning on both reports removed variation from the realized difference, yet here the simple difference of posterior variances was more precise. No additional data were drawn to force a ranking.

## Unequal frequencies and unknown direction

[Design](../../research/design/D-asymmetry.md) · [Small mask sums](skew_small.csv) · [Larger realizations](skew_paths.csv) · [Near-coincidence checks](gap.csv) · [Projection](scores.csv) · [Asymptotic curves](asymmetry.csv)

At fixed signed imbalance \(a\) the MSE of a third-moment reader is asymptotically minimax and proportional to \(m^{-1/2}\). With just the magnitude of the imbalance known the worst-direction limiting risk is .5, and trusting the wrong order gives 2. The small-archive mixed-direction posterior variance is a prior **average** benchmark. It is not asserted to equal the finite worst-direction risk.

At \(a=.4,\ m=32{,}768,\ s=.125\) in 16,384 histories the respective specified-reader losses (one SE) were .000802 (.000034), .49084 (.00549) and 1.9612 (.0220). The 1,814 histories with \(m\eta t^6\le1\), defined in the proof, supplied 70% of the first reader's loss. In the near-balanced regime \(a=4/\sqrt m\), the location-adjusted score at this size and variance produced .009535 (.000282), still about three SE from its limiting value .008698. The latter is not an exact finite prediction. Shared random innovations across several conditions mean cell estimates are not independent.

Direct subtraction in the information formula loses relative precision as the gap vanishes. At squared standardized half-gap .0001 the naive relative discrepancy is .000233. A local expansion agrees with direct score projection to about \(1.2\,10^{-13}\) there and is checked against 52-digit quadrature. See [rare fresh material](../rare/README.md) for the opposite extreme of imbalance.

## Reproduce

Requires a C++17 compiler for the finite lattice. Temporary libraries are built locally in the ignored build directory.

~~~bash
export OPENBLAS_NUM_THREADS=1
python -m experiments.orientation
python -m experiments.epoch_bound
python -m experiments.skew_limit
python -m experiments.skew_small
for name in epoch_paths epoch_check epoch_grid epoch_joint skew_paths
do
    python -m experiments."$name" --workers 4 || exit 1
done
python -m unittest tests.test_epochs tests.test_skew
python -m figures.dates
~~~
