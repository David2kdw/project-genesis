# E2 · How much is a measurement of stored energy worth?

[Design E2](../../research/design/E-control.md) · [E2b](../../research/design/E-total.md) · [E2c](../../research/design/E-random.md) · [E2d](../../research/design/E-fixed.md) · [E1](../reserve/README.md) · [Literature](../../literature/notes/engines.md)

The same innovation can require different responses at different stocks. The mechanism is strongest at full storage, where further gains are spilled. We let an ideal controller observe the store at no cost and compare it with controllers whose work response does not depend on stock. A shared safety decision always prevents unpaid cycles in the main comparison. All cases are hypothetical. No natural system's cost of control, temperature scale or lifetime has been estimated.

## Main comparison

![Comparing four responses with all energy funded](../../figures/png/feedback.png)

Panel A uses \(R=3/2,\ k=3,\ U=4\ln R\), with \(p=R^{k+1}/(1+R^{k+1})=81/97\) and \(h=\ln(108/97)\). Each operation receives one fresh innovation independent of past results. The store starts full and every operation must leave a nonnegative balance in all outcomes. Stop once even a zero-work cycle cannot be guaranteed. The first three rules can use up the remaining energy by switching to zero work.

| Work response | Mean completed cycles | Interpretation |
|---|---:|---|
| Maximize mean work, then spend remainder | 9.0625 | Includes 3 further zero-work cycles |
| Maximize large-store growth exponent, then spend remainder | 79.5741 | Finite result for the asymptotic setting |
| Best fixed deterministic pair | [131.808082319, 131.808917743] | One feasible witness and a bound on the continuum, even granting early retirement in the upper bound |
| Full feedback | 286.885541 | Exact rational calculation, rounded for display |

Even the upper end of the third row lies over a factor of 2.17 below the feedback value. In this example a deterministic controller with exact continuous stock sensing can attain the feedback value. Thus an extra fluctuating work degree of freedom is not required for this difference. Granting **random** fixed devices broadens the third row's comparison class. We only prove that they achieve at most 286.796239 here, a bound obtained from the first two operations. Do not transfer the large factor to that wider comparison.

Panel B compares the last two rows across all twelve E2d cases with \(k=3\). The error bars are deterministic enclosures, narrower than the markers. Connecting segments guide the eye. At each store the certified improvement over fixed deterministic responses is at least 15.9%, with the largest lower bound about 127.3%. These are twelve selected comparisons, not a distribution over unknown environments. Allowing a per-cycle energy cost for feedback can change the ordering. A continued stream with unchanged law and a free apparatus are strong assumptions.

### Theorems and computations

* [Relaxed (E2)](../../docs/theory/control.md). A normalized exponential moment allows a formal infinite loss at death. A sorted marginal construction gives exact values on the continuous interval. A policy with no work debit larger than \(B\), plus a separate load, can retain a proved fraction independent of usable capacity. An equal-usable-store comparison may still grant very different total energies.
* [Settled (E2b)](../../docs/theory/settled.md). Use the entire store and fund every branch. Exponential stock \(A=e^U\) is the budget for the worst conditional exponential time under a hypothetical uniform input, linking this to prior change detection theory. For the binary family an optimal realization from full uses only a finite chain with extra randomization at full. The discrete state is an index of a likelihood statistic. Its energy spacing need not be uniform.
* [Implementation (E2c)](../../docs/theory/actuation.md). Very small capacities can require stochastic work for optimal operation. At every sufficiently large capacity in this family there is a deterministic optimum from full. At \(A=R^N\), rational \(R\) and positive integer \(N\), such exact deterministic attainment requires infinitely many distinct reachable stored values. A finite alphabet of work randomization restores a finite realization in the certified high-capacity regime. Finite deterministic approximations are also available. These are distinctions about mathematical exactness, not engineering recommendations.
* [Feedback value (E2d)](../../docs/theory/stationary.md). For any full-support finite innovation law with at least one strictly favorable mean-setting outcome, put \(\lambda=d e^{-h}\) and \(m=\#\{i:\lambda P_i\ge1\}\). The boundary for a strict gain even over fixed **random** work is total energy \(U_*=\ln[(d-m)/(\lambda-m)]\). At and below it a fixed lottery suffices. Above it a two-operation inequality gives a positive bound on the gap in suprema. No charge is imposed for observing the reserve. The proof does not price the marginal benefit against the marginal cost of a real feedback mechanism.

## A path a reader can follow

![A path and its finite-state interpretation](../../figures/png/ledger.png)

A separate example with \(U=3\ln(3/2)\), \(k=3\) and the same input law. The path in [ledger.csv](ledger.csv) lasted 78 cycles. The exact model mean is about 127.09. The first cycle returns precisely enough to pay the load, keeping the store full. A less probable input then leaves the top through a lottery. The right panel shows the transition possibilities, including return to the full state when a favorable input arrives there. Each row records pre- and post-stock as fractions, the observed uniform draws, the conditional branch probability and work factor, and the logged balance. The identity is \(x_{\rm next}=e^{-h}xT\) on every row, with zero spill. The transducer is ideal, so all intermediate work fluctuations of a finite thermal return are omitted.

## Reading and checking the tables

The main grid has \(k=3\) and \(R=6/5,4/3,3/2,7/4\), plus \((R,k)=(4/3,2),(3/2,4)\). The 18 capacities use \(N=0,\ldots,10,16,24,32,48,64,96,128\). The fixed mean-setting jump sizes are \(+1,-k\) in units \(\ln R\). Each control is compared at the same externally specified \(P,h\). All logarithms are natural. A blank decimal mean for an enormous value leaves the log column available.

| File | What to check |
|---|---|
| [relaxed.csv](relaxed.csv) | Usable \(H=N\ln R\) with unbounded terminal risk. The fixed mean-setting first step is strictly suboptimal from full in all 108 cases. The fraction for floor \(1/256\) is a lower bound at the same usable capacity. |
| [total.csv](total.csv) | Total \(U=(N+k)\ln R\) permits the same \(N\)-unit mean-setting ladder with a \(k\)-unit cushion. The additional residual cycles are counted separately. The log debit upper grants all \(U\) as usable. The bounded-debit lower reserves the smallest integral cushion of at least \(k\) units meeting the proof and retaining at least half the relaxed value at the *reduced* stock. Blank if it does not fit. |
| [tilt.csv](tilt.csv) | Equal total budget with the setting optimizing E1's exponent. The bracketing rationals certify the floors in the number of steps and residual counts. Feedback means between 1.031 and 6.216 times as large on this grid are much less dramatic than some comparisons to the mean rule. |
| [menu.csv](menu.csv) | Rounding down the top lottery to an auxiliary of 1, 2, 4, 16, 64 or 256 equal states. With 16 states the minimum observed fraction on this finite grid is .9600. The analytic uniform guarantee is looser. All unrounded means also agree exactly with a second integer recursion on the induced chain. |
| [low.csv](low.csv) | Two initial capacity intervals at 33 points each, including the shared endpoint. In 354 of 396 rows the best deterministic first move, allowing arbitrary control later, falls strictly short. These rows overrepresent extreme small stores by design. |
| [stationary.csv](stationary.csv), [cover.csv](cover.csv), [verified.csv](verified.csv) | Exact lower witness and upper bounds on 525 closed subintervals. Integer columns in billionths of a cycle round outward. A separate program checked the coverage and one-sided renewal inequality at each bound. Maximum relative width across the 12 pairs is under \(10^{-5}\). |
| [feedback.csv](feedback.csv) | A different, much weaker upper bound covering all fixed random work devices. The exact positive guarantee on the loss is retained as a rational. |
| [bellman.csv](bellman.csv) | Direct maximization over all possible kink sums and true continuation lotteries. Checks at 754 endpoints in 64 small scenarios including inactive cases. In 26 active settled scenarios, an exact separate linear system for uniform-input exponential lifetime returns the original stock at every state. |
| [samples.csv](samples.csv) | 18 settings × 32,768 uncensored simulations, generated from independent input and lottery draws. Largest absolute standardized differences are 1.502 for the means and 3.094 across 72 reported tail comparisons. Several tail times share a sample. These discrepancies are diagnostics. They have no bearing on whether the model holds in nature. |

In [total.csv](total.csv), the column **cutoff** is a sufficient high-interval index for deterministic control from full. It is present in 93 of 108 rows. A blank does not rule out deterministic attainment. **all_contact** records a different sufficient condition. **top** is the largest index, **grid_aux** an upper bound on the number of equal auxiliary states in a finite grid construction when the high interval is certified, **grid_bits** the bit length of the unreduced common denominator for that grid, and **lottery_bits** the bit length of the reduced probability denominator at full. These are descriptors of particular constructions.

## Rebuild in order

~~~sh
export OPENBLAS_NUM_THREADS=1
python -m experiments.control --workers 4
python -m experiments.control_check --workers 4
python -m experiments.tilted --workers 4
python -m experiments.stationary --workers 4
python -m experiments.check_cover --workers 4
python -m experiments.feedback
python -m unittest tests.test_control tests.test_settled
python -m figures.reserve
~~~

The last step also reads [E1 tables](../reserve/README.md). Set the number of workers to fit a smaller machine. The E2d exploratory excursion depths 160 and 256 were superseded by 384, which gives the stated precision on all 12 cases. Every depth has explicit one-sided bounds. The inequality tests, probability rewards, and comparisons underlying the claims use integer or rational arithmetic. Floating-point logarithms, plotting, matrix-power tail diagnostics and simulated draws are kept separate.
