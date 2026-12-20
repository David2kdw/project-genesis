# A correction that improves early accuracy and still misses the spread

H2e · [Derivation](../../docs/theory/induction.md) · [Main H2 results](../audience/) · [Why investigate the discrepancy](../../research/design/H-induction.md) · [Plan for new cases](../../research/design/H-induction-check.md)

Keep the original decision statistic and thresholds. The original forecast here is called late. The finite approximation restores the transient of the hidden label process by integrating a Gaussian quadratic form. The mean-only version retains the new alternative mean but suppresses the randomness of that quadratic form. All three approximations predict a probability of correctly classifying the mechanism under the **same decision**. No classifier was retrained.

## Development data

[retrospective.csv](retrospective.csv) evaluates the finite approximation using the 270 passive aggregate forecasts already examined in H2a–b. In the conspicuous four-label case K = 256, T = 22 (within vs neutral, viable total observed), the large-window prediction of .6664 was too high against a measured .5560. The new prediction .5591 gives a possible explanation. Replacing the initial phase by the eventual growing mode had given the first few updates too much weight in the effective signal. At K = 256 and date 154 in the opposite direction the new prediction was .7964 vs the old .8268 and measured .8312. The correction can fail, including when the initial transient is no longer dominant. These comparisons motivated a separate experiment.

## Fresh histories

The [forecasts](predictions.csv) and [settings](../../configs/induction.json) were fixed at 726a58a. This uses 393,216 independent histories, 23,248,896 updates and 192 observed accuracies across the two measurements. The short time scales are integral to the design. Results are in [scores.csv](scores.csv) and [summary.csv](summary.csv). MAE is absolute error averaged across forecasts. Squared-error excess uses late or mean-only squared error **minus** finite squared error. It and its Monte Carlo standard error account for repeated measurements of the same history.

|Contrast|Variant|Accuracy MAE|Maximum error|Excess squared error ± MCSE|
|---|---|---:|---:|---:|
|All|Finite|.00497|.06053|0|
|All|Late|.02406|.12662|.001035 ± .000027|
|All|Mean only|.01728|.20458|.001537 ± .000019|
|Growing|Finite|.00638|.06053|0|
|Growing|Late|.02615|.12662|.001162 ± .000034|
|Growing|Mean only|.03118|.20458|.003077 ± .000039|
|Stabilizing|Finite|.00355|.01131|0|
|Stabilizing|Late|.02198|.11126|.000908 ± .000043|
|Stabilizing|Mean only|.00339|.01060|−.00000214 ± .00000076|

The finite forecast was closer to the measured accuracy in 174/192 comparisons against late and 122/192 against mean-only. For stabilizing contrasts the mean-only variant had a smaller average squared error than the finite distributional calculation. In that subset the absolute difference between the two corrected methods was small. The mean absolute error of the **alternative score mean** changed from 1.008 to .900 for growing contrasts and from .111 to .011 for stabilizing contrasts. Even the new mean can be badly off.

* The worst error in the original accuracy was .1266 for eight labels, K = 384, T = 22, growing with viable totals observed. The three relevant numbers were .7970 original, .6689 corrected and .6704 observed.
* The worst corrected accuracy error was .0605 for three labels, K = 384, T = 114, growing with seated totals only. The corrected prediction was .8955 against .8350. Only 2,999 of 8,192 histories on the alternative retained all labels. The estimated score variance was 3.75 against 78.30 predicted.
* In the opposite direction, at eight labels, K = 1,536 and date 74, the alternative score using viable totals had measured mean 36.19 and variance 827.86 vs predictions 17.27 and 84.50. Yet measured accuracy .99329 was close to .99410 predicted. Most outcomes are already on the favored side of the cut. Accuracy alone can conceal serious failures in the model of the distribution. Loss of labels cannot be the sole explanation: for the same setting at K = 6,144, 8,190 of 8,192 still had all labels but the estimated variance was 316.21 vs 21.87.

The comparison is restricted to this grid. A small risk gain is not a validation of the proposed asymptotic proof or of the physical realism of the controller model. The numerical column in the predictions checks quadrature refinement. Unit tests also compare both characteristic-function implementations to a dense independent eigenvalue calculation.

## Reproduction

From the repository root with analysis dependencies, the compiler and NumPy as in H2. The first command reads the original scored H2 data. Remaining commands do not use the original outcomes. The streams for the new simulation use a different seed from H2a–c. The per-history draws under runs/induction can be regenerated. [correct.npz](correct.npz) stores little-endian packed bits by row in the order of scores.csv, neutral arm then alternative, one for a correct decision. The earlier archive in H2a–c instead stores decisions for the alternative.

~~~sh
export OPENBLAS_NUM_THREADS=1
python -m experiments.induction --workers 4
python -m experiments.induction_plan --workers 4
python -m experiments.induction_sample --workers 4
python -m experiments.induction_score
python -m unittest tests.test_induction
~~~
