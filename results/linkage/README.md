# D1f–g · A use for an uninformative pair

[Linked design](../../research/design/D-linkage.md) · [Allocation follow-up](../../research/design/D-allocation.md) · [Derivations](../../docs/theory/linkage.md) · [Prior test](../retention/README.md)

Consider the synthetic histories H and R. The Gaussian model gives equal cross-sections. Now record the signs of the same centered projection at **two ages of one history**. A trial has a correct linkage with probability \(r\), a fresh independent history in the second slot otherwise. Each sign flips independently with probability \(e\). The reliability \(\lambda=r(1-2e)^2\) multiplies the expected sign product. All histories used in different trials are independent. Each trial costs the same whatever the separation or age.

## Known reliability

The table gives **minimum** independent trials for at most 10% average error with equal prior probabilities, using only one pair type. For the pairs listed, the last two columns give single-trial mismatch probabilities with no errors. For 1–2 the laws coincide, so no number suffices.

| Inputs | λ = 1 | .5 | .1 | H mismatch | R mismatch |
|---|---:|---:|---:|---:|---:|
| 1–2 | ∞ | ∞ | ∞ | .2500 | .2500 |
| 1–5 | 37 | 156 | 3,987 | .4656 | .2627 |
| 2–5 | 9 | 48 | 1,265 | .4513 | .0913 |
| 3–5 | 5 | 40 | 1,079 | .4149 | .0255 |
| 4–5 | 5 | 55 | 1,549 | .3312 | .0064 |

[Calibrated cases](calibrated.csv) include rounded errors at the two counts bracketing the target. The calculation uses binomial tails. The blank counts are impossible. A long gap from the founder is a relatively weak contrast in this particular model.

## Unknown reliability

![Sign products with common versus variable reliability and a sufficient number of histories at several observation horizons](../../figures/png/linkage.png)

*Figure D3. Left, possible expected sign products with λ between .1 and 1. Common reliability gives separated line segments. Separate reliabilities fill rectangles that overlap in a thin horizontal strip. Right, rounded sufficient counts from optimizing a Hoeffding bound, with a logarithmic scale on both axes. Adjacent plotted points use different designs. The line connecting them is a visual guide.*

Here the target is a **uniform guarantee** on both conditional errors. With a common unknown reliability in [.1,1], the best equal-count two-type Hoeffding design through age five uses 1–2 and 3–5, with 3,389 trials of **each** type. The first identifies the scale. [Equal allocation](robust.csv) compares the 45 possible pairs of types.

Allow arbitrary fixed fractions of the budget across the ten types. A linear decision rule attaining the largest gap in the continuous Hoeffding bound needs at most two types, even if the menu grows. Round counts up for each. Through five use 828 calibrations at 1–2 and 4,247 tests at 2–5, a total of 5,075. For sample means \(M\) of the sign products, choose R when \((1-w)M_{25}-wM_{12}>.0301261\), \(w\simeq .1631293\). Use the unrounded program values to reproduce the table. The bound is conservative. Summing over both independent binomials at \(\lambda=.1\) gives errors .01640 for H and .01523 for R.

Misspecification can erase the advantage. With calibration reliability 1 and test reliability .1 this fixed rule misclassifies R with probability .99917. Reverse the two reliabilities and it misclassifies H with probability .99905. [Grid](sensitivity.csv) lists effective reliabilities under r_cal and r_test, and marks cases meeting the common lower-bound assumption. Probabilities below the reporting floor near \(10^{-290}\) have a blank and a base-10 logarithm.

If each type may have a different reliability in [.1,1], through five even infinite observations allow identical laws under the two hypotheses. Through six, 2–6 alone allows a finite guarantee (16,906 trials). Very late observations with sufficiently long gaps are attractive in the model. Actual observers may be unable to follow a single population, may preferentially lose rapidly changing histories and may incur much larger costs with time.

[144 allocation checks](allocations.csv) compare the analytical result to linear programming on the full menu. Default solver tolerances missed absolute agreement to \(10^{-8}\) in eight cases (maximum about \(8.89\times10^{-8}\)). Tightening primal and dual tolerances to \(10^{-10}\) reduced the largest discrepancy to \(8.68\times10^{-11}\) or less. At horizon 100 and lower bound .1, the shortfall of the common-scale gap from .1 is just \(3.75\times10^{-21}\). Compute that difference separately with complementary angles, then check the selected types, counts and deficits at 160 decimal digits. Solver residuals alone would not resolve such differences.

## When cross-sections also contain information

Use the nine-shape bank, uniformly sampled with replacement as in [D1e](../retention/README.md). At round five bin the efficiency on [0,1]. The [total variation distances](resolution.csv) between H and R are .0548/.0316 for ten bins (length/time), .1416/.1632 for 100 and .2127/.2219 for 10,000. Now keep only the signs of projections on the bank's first principal axis at rounds 3 and 5 in one noiseless history. The [four possible pairs](bits.csv) give .3795/.3519. The largest absolute coordinate of the direction is chosen positive and sign 1 includes zero. Both diagnostics depend on the bank and the observation. The two observation schemes have different costs. We have no reason to assume either model describes the birds or an extraterrestrial system.

## Reproduce

    python -m experiments.linkage --gaussian-only
    python -m experiments.allocation
    python -m experiments.allocation_check
    python -m unittest tests.test_linkage
    python -m figures.memory

Omit --gaussian-only to reproduce both finite-bank tables too. This step uses the [optional first flight archive and measurements](../flights/README.md#reproduction). The independent arithmetic check uses mpmath.
