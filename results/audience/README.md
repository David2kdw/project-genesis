# Equal signal access hides opposite rules for very different times

H2a–c · [Questions](../../research/design/H-hidden.md) · [Definitions and hypotheses](../../docs/theory/audience.md) · [Proposed proof](../../docs/theory/audience-proof.md) · [Decision protocol](../../research/design/H-forecasts.md) · [Short replicated records](../panels/) · [Residual analysis on new histories](../induction/)

![Passive observation of a growing imbalance, passive observation of a stable one, and a short-time forecast failure](../../figures/png/audience.png)

All initial controllers are fully equipped. Their interpretation is identical. An external filter can vary visibility by inherited label, with the same mean visibility at label balance. In each individual comparison **only** δ differs from the neutral mechanism. For the first two panels the operation, allocation and capacity agree across panels too. The hypotheses and the recorded variables matter. These are simulated data under assumed rules. A decision accuracy in the table measures a prechosen statistic. At finite K it is a lower bound on the achievable expected accuracy up to sampling error. The separate asymptotic calculation concerns optimal discrimination in this model.

## Results

* At K = 65,536 and four labels, selecting between within-label preference and uniform access with all aggregate data was 80.71% accurate after 131 updates (MCSE .30 percentage points). Against preference across labels the first measured accuracy over 80% was 82.37% at 39,322 updates (MCSE .84 points). The seated-only measurements then gave 75.11% and 72.61%, respectively. The different filters and their magnitudes were specified in advance. These dates are selected observation times. They cannot be interpreted as estimated minimum durations.
* Across 153 matched comparisons of the two aggregate scores, the observed accuracy was higher with the additional viable count 152 times, by more than 1.96 paired MCSE 143 times. The exception at K = 1,024, k = 4, T = 9 had difference −.00220 ± .00404. At fixed times with *visible* labels, k = 4 and K = 65,536, single-date label deviations at T = 16 already gave accuracies .5587 (within) and .6563 (across). Without label observations, deliberately changing the initial proportions at both dates yielded one-update ticket accuracies .7302 to .7391 across all 18 preparations. The predicted initial signal was held near 1.25 standard deviations by design.
* The 306 aggregate accuracy forecasts had mean absolute error .00849. Of these **82** differed from the measured accuracy by more than 1.96 MCSE. The table below includes both aggregate measurements, with equal weights across sizes and dates. Shared paths make many comparisons highly dependent.
* The worst miss was k = 4, K = 256, preference within, T = 22. Predicted .6664, measured .5560 ± .0036. The alternative decision score had expected mean 1.003 under the approximation and .319 in the sample. Almost all four labels were still present (mean 3.961). In the same mechanism at date 99 the ticket accuracy was closer (.946 vs .960), but the score variance was 37.4 vs 171.7. The seated score CDF discrepancy reached .380. The [finite-time analysis](../induction/) tests a partial explanation.
* At K = 256 with four labels and preference across, 27/8,192 histories were empty by the last scheduled time (154 updates), versus 2/8,192 in the neutral arm. Only 4,480 of those 8,192 preference histories retained all four labels. At K = 65,536 all 1,024 alternative histories for **each** stabilizing rule retained all labels to the last observation. The measured mean lag products, in the units of the proof, were 1.08782 ± .00062 against 1.08778 for k = 4, .71213 ± .00028 against .71241 for k = 3 and .31801 ± .00007 against .31795 for k = 2.
* The finite correction to the neutral count expectation matters for long observation. At two labels and date 3K, correcting the seated score at the original cut raised measured accuracy by .0107 to .0223 across sizes. Across all 60 dates and settings this comparison was positive in 41, above 1.96 paired MCSE in 10 and below −1.96 MCSE in none. This is a comparison at a fixed cut. The uncorrected score and an appropriately shifted cut can encode essentially the same information.

|Preparation|Capacity|Predictions|Beyond 1.96 MCSE|Mean absolute error|Largest error|
|--|--:|--:|--:|--:|--:|
|Within|256|30|30|.03062|.11043|
|Within|1,024|30|22|.01685|.06421|
|Within|65,536|30|8|.00400|.01083|
|Within|4,194,304|30|1|.00314|.00711|
|Within|134,217,728|30|2|.00273|.00982|
|Across|256|24|10|.01377|.06248|
|Across|1,024|24|4|.00568|.02934|
|Across|4,096|24|1|.00405|.01079|
|Across|16,384|24|1|.00496|.01884|
|Across|65,536|24|0|.00513|.01536|
|Imbalanced|65,536|12|0|.00160|.00384|
|Imbalanced|4,194,304|12|1|.00202|.00509|
|Imbalanced|134,217,728|12|2|.00243|.00719|

The last three columns do not estimate a bias corrected for Monte Carlo error. In particular the across design used fewer independent histories in the larger capacities.

## Reproduction

From the repository root with the analysis environment and a C++17 compiler linking against NumPy. Four workers took about 31 minutes for the main draw on the original machine. A deterministic name and offset specify the stream of each 64-history block. Changing the number of workers does not change a block. Exact floats and bit patterns may depend on the numerical libraries and architecture.

~~~sh
export OPENBLAS_NUM_THREADS=1
python -m experiments.audience_plan
python -m experiments.audience_sample --workers 4
python -m experiments.audience_score
python -m experiments.audience_trace
python -m experiments.audience_check
python -m unittest tests.test_audience tests.test_audience_score
python -m experiments.induction --workers 4
python -m figures.audience
~~~

The [configuration](../../configs/audience.json), [prediction code](../../experiments/audience_plan.py) and forecast tables were committed at cac6034 before the draws. [Draws](../../experiments/audience_sample.py), [count engine](../../experiments/audience.cpp), [scoring](../../experiments/audience_score.py), [replay](../../experiments/audience_trace.py). The figure's last panel also uses the retrospective analysis. The 976,896 histories comprise 1,135,898,624 scheduled updates. The native count engine assigns marks without replacement, splits exposures and ticket counts by binomials, samples first occupancy and then retries that hit previously empty positions, and samples labels of the seated subset without replacement. To avoid large powers when accumulating the growing score the prior sum is discounted by \(r^{-2}\) and its squared-weight sum by \(r^{-4}\) before adding the next terms. This is (9) divided through by the last weight. The two arms of each comparison use the **same** discount. Depleted histories are followed to the scheduled date, including after extinction.

### Contents

* [parameters.csv](parameters.csv) gives input and derived constants by cell. A positive offset counts the users transferred from label 1 to label 2 in **each** starting layer. [forecasts.csv](forecasts.csv), [visible.csv](visible.csv), [uncorrected.csv](uncorrected.csv) cover the main aggregate comparison, the separate label-aware comparison and removal of the seated correction, respectively. Each row uses the specified number of replicates **per arm**.
* [scores.csv](scores.csv) contains all 426 forecast comparisons with actual accuracy (value), forecast, difference and standard error, including specificity, sensitivity and the cut. The alternative is selected on a strictly positive product of direction and score minus cut. Labels of observations are ticket for viable and seated, people for seated, raw for seated without the finite correction and label for the separate label-aware control. The word people denotes an aggregate count of abstract active units. Sensitivity is the correct rate on the alternative, specificity the correct rate on the neutral. [paired.csv](paired.csv) gives differences in correct decision indicators **on each history**, as well as separately the rates of improvement and loss by the first measurement. MCSEs use the sample variance within each of the two independent arms with weights one half.
* [decisions.npz](decisions.npz) stores all decisions. For zero-based row i in scores.csv extract the bytes bits[offsets[i]:offsets[i+1]], unpack with NumPy unpackbits using little bit order and reshape to two rows. Row 0 is the neutral sample, row 1 the alternative. A one is a decision for the alternative. Tests reconstruct the archived accuracies and errors from these bits. Per-history floating scores and diagnostics can be regenerated under runs/audience (untracked, about 95 MiB compressed).
* [distributions.csv](distributions.csv) gives score means, sampling errors of means, variances, quantiles and the largest CDF discrepancy D at 19 forecast quantiles, zero and the cut. It reports the location and two CDFs at the maximum. The reference scale is \(\sqrt{\log(40)/(2n)}\). This scale controls the full empirical CDF under the exact forecast for one set of n draws. The reported maximum is on a grid. Exceedances flag misses, while nonexceedance does not certify the full distribution. There is no adjustment over many settings. The arm codes are the literal strings null and alt. When reading with pandas use keep_default_na=False to preserve the first code.
* [census.csv](census.csv) covers each arm and time, including minimum density to that date, counts of empty histories, intact or single-label histories, mean number of labels, scaled squared deviation and the time average of scaled lag products. The stationary target only applies to stabilizing alternative paths at large K and after relaxation. [traces.csv](traces.csv) gives the complete first history of block zero in both arms of all six passive K = 1,024 comparisons. Every stored checkpoint is compared to the regenerated draw. Time t indexes the update ending on t. Previous and current are the two counts preceding that update. Within and across count visible exposures, then viable, first, retries, second and winners give placement counts. The final columns are active counts by label. The intermediate sums, last mean correction and scores preserve the decision history.

### Independent diagnostics

[Explicit sites and small enumeration](../../experiments/audience_reference.py) and [validation samples](../../experiments/audience_check.py) use other random streams. [tiny.csv](tiny.csv) tabulates empirical TV from an exhaustive joint count law at K = 5. [centre.csv](centre.csv) compares exact neutral means with and without the finite correction. [covariance.csv](covariance.csv) checks the leading noise terms. [direct.csv](direct.csv) compares complete site assignments and the count implementation after 1 and 6 updates at asymmetric starts. Details of the discrepancies and the choices for rechecking are in the [interim record](../../research/design/H-implementation.md) at 9ff9250. Both sets of results are retained.

* The [larger independent sample](direct_again.csv) in the most discrepant case changed an original −.2117 ± .0692 difference of mean occupied count at date 6 (count engine minus explicit sites) to +.0267 ± .0173. The viable count difference changed from −.253 ± .111 to +.013 ± .028. This does not reproduce the originally large difference.
* [Three settings checked again](covariance_again.csv) reduced the original absolute z values of 2.06, 2.57 and 2.77 on cross products of noise terms to .18, 1.19 and 1.06. The largest new absolute z was 2.13 on the marginal ticket variance for the two-label rule favoring identical labels. These checks use a predicted leading moment rather than an equality at every K. They cannot exclude implementation errors elsewhere.
