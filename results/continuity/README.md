# C5b · Most old signals can come from continuing families

[Design](../../research/design/C-continuity.md) · [identity of the clocks](../../docs/theory/continuity.md) · [first experiment](../disk/README.md)

Six treatments per fresh seed, 16 seeds, one million candidate positions each. A run goes to 260 kyr to resolve the fate of pending missions at 100, 150 and 200 kyr. All 3,665,600 activations and 5,149,011 flights passed chronological and distance checks. For each seed an equality check aligned the full sequence of spontaneous proposals across speeds and reuse policies. Forward and backward observation calculations agreed at each reported time. The rules, observer and clocks are those of C5. Reuse is available after a 2 kyr wait or is excluded through the entire run. Childhood, self-awareness, intention and technological capability are not represented by the activation label.

## A reversal in the definition of continuity

At year 200,000 take every **accepted** initiating event as one family. A means at least one active member. V includes those currently empty with a successful future arrival. This is a retrospective calculation, not a forecast by an observer. Viability here is only the possibility realized in this history of continuing beyond the observation time, with no guarantee for much later times.

| Reuse | Speed / c | Active sites | Active families | Dormant, will return | A among all | V among all | A among visible families | A weighted by visible sites |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Yes | .005 | 1,866 | 886 | 394 | 44.16% | 63.81% | 67.43% | 79.59% |
| Yes | .020 | 6,659 | 1,063 | 19 | 53.06% | 54.01% | 85.02% | 96.00% |
| Yes | .080 | 7,637 | 832 | 0 | 41.59% | 41.59% | 76.50% | 93.59% |
| No | .005 | 1,050 | 712 | 390 | 35.53% | 55.00% | 54.69% | 62.03% |
| No | .020 | 1,775 | 701 | 19 | 35.08% | 36.02% | 65.89% | 78.43% |
| No | .080 | 1,970 | 528 | 0 | 26.46% | 26.46% | 55.00% | 71.88% |

Rows are averages of per-history values. The 0 returns at .08 c follow from the guaranteed parent–child overlap under the stipulated launch window and range. At .005 c the 60 kyr observation extension resolves whether any currently pending trip succeeds. Counting every pending trip as saving a family would be incorrect. With reuse disabled the slow arm has on average another 42.4 empty families whose in-flight attempts **all fail**. With reuse allowed that number is 0.44.

The contrasts below are paired differences with approximate 95% Student intervals Bonferroni-adjusted across 42 tests, not uncertainties about the input parameters. Percentage changes are in points.

- With reuse, slow minus baseline among established families is −8.90 [−9.75,−8.05] for A and **+9.80** [+8.79,+10.82] for V. The ranking reverses when successful continuation in transit counts. Even for V, weighting by visible sites gives −2.09 [−2.84,−1.35]. Both the definition and the population sampled matter.
- Fast minus baseline gives +978 [+672,+1,283] active sites yet −231 [−249,−212] active families. A among all established families changes by −11.47 [−12.31,−10.63]. The reduction narrows to −8.51 [−10.04,−6.99] among represented families and −2.41 [−3.13,−1.69] with one vote per visible site. This corroborates the original weighted contrast on independent seeds.
- Without reuse, the fast contrast still has opposite signs, +195 [+96,+294] sites and −173 [−189,−158] families. The active-site change is 782.5 smaller, with the interaction interval [−1,065,−500]. For slow minus baseline the active family count change is +11 [−14,+36], insufficient to resolve its direction in this arm. Disabling reuse changes both within-family and between-family opportunities. No decomposition into unique causal contributions follows.

Most refusals in this regime are within a family. At .02 c with reuse there are on average 9,003 busy refusals at a target belonging to the sender's own family versus 105 at other families, plus 840 vs 13 refractory refusals. Thus very low global occupation is compatible with frequent local competition. [Removing all competition](../fresh/README.md) also permits timing-induced discrepancies. The no-reuse model is distinct from unlimited new sites.

![Observed gaps in the disk and a timing-only control](../../figures/png/clocks.png)

*A shows history means at year 200,000 for the 16 paired runs per setting. The full height adds currently empty families with later activity. B is the [continuous-age control](../fresh/README.md) with uniformly sampled ages over the first 200 kyr, unlimited fresh sites and a fixed length per transfer. Plotted values are midpoints of deterministic enclosures at resolution 512. In both panels speeds increase by a factor of four per step. Segments connect settings to guide the eye.*

## Changing the denominator

For the baseline on average 53.06% of **all** families are active. Restricting to those that leave detectable evidence adds 31.95 points. Counting one per visible site adds 10.99 more. Together they give 96.00%. These are exact within-history arithmetic contrasts averaged across runs. There is no correction from site weighting alone for unseen families.

Exploratory age split, using elapsed time since each founder's acceptance. For baseline families aged 180–200 kyr only 40.8% are active. Yet among visible sites assigned to that age band, 99.4% have a family still active somewhere. For young families aged under 20 kyr the direction goes the other way (92.0% vs 75.4%). Very few such young sites are visible yet (mean 8.38). These comparisons were inspected after the primary results. The model produces strong survivor and size selection. No reason to extrapolate that magnitude to real surveys.

## Reproduction and outputs

    OPENBLAS_NUM_THREADS=1 python -m experiments.continuity --workers 4
    python -m experiments.continuity --summarize
    python -m unittest tests.test_continuity
    python -m figures.disk

- [audit.csv](audit.csv) contains check totals and the digest of the ordered (target, arrival) spontaneous proposal list. [runs.csv](runs.csv) has 288 history-by-time records. For inactive families return, failed and ended form disjoint cases. Pending counts flights for active families too. Starts count all accepted activations, accepted counts successful **relays** only. Renewed counts relays into previously activated sites. Refractory and busy are split by whether the blocking predecessor shares the sender's founding event.
- [ages.csv](ages.csv) splits the year 200,000 values by the 20 kyr age bin starting at age_from. [summary.csv](summary.csv) summarizes histories, [contrasts.csv](contrasts.csv) uses fast or slow minus normal, with interaction equal to once minus reuse for these differences. No primary or age denominator was zero. Mean ratios are calculated within runs, using full counts before rounding. The summary averages use a CSV round trip.
