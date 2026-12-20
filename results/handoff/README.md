# F4 · Can established users give up continuity?

[Stationary proof](../../docs/theory/maintenance.md) · [Collision theorem](../../docs/theory/offers.md) · [Prospective tests](../../research/design/F-forks.md) · [Replay](../../docs/marks.md)

The environment supplies the input, devices, and one activation per controller. The variables under study are how claims are allocated and how often a successful source has a chance to reserve its own site. Here a **controller** must arrive anew each round. A **mark** can only be read where it was made. The two need not share an immediate source.

## Existence, change of stability and loss

![Thresholds in a synthetic driven system](../../figures/png/boundaries.png)

For the specified binary model with independent changes to the two settings, the [exact signs](../conventions/bernstein.csv) imply two separate boundaries for every positive error up to .02. The graph joins values of the [rational brackets](../conventions/boundaries.csv) down to error .000001. Zero on the axis denotes the limit. At zero error the mixing claim can fail. In the lower region of panel A there is no positive fixed point. At the illustrated error .003, the open shaded interval runs from .01399877933 to .6073238275. The matched system has one locally attracting pair of fully occupied biased states, plus an unstable pair at smaller density. The two members of a pair exchange signs. No unconditioned success probability follows from the existence of an attractor. In panel B all sign-balanced states along the vertical line are stationary. To its right one balanced state is full and unstable to a bias. Its density coincides with that of the full biased pair. The local test for the pair applies strictly to the right of its left endpoint.

[1,977 representative equilibria](steady.csv) include several errors, branches and boundaries, one representative of each sign pair, and the density of the transverse crossing on each balanced line. **match** is the signed reader-mark moment conditional on activity. **wr, writer, reader** are signed conditional means, **triple** is positive-aligned mass per K, **per_active** the mean number of viable tickets, and **acceptance** the seated fraction of pooled tickets. **side** specifies the smooth formula differentiated (1 when capped). Eigenvalues and determinant are floating-point diagnostics. Direct twelve-type updates of the reconstructed candidates differ by at most \(4.45\times10^{-16}\) per cell. The actual attraction proof uses [short](../conventions/stability.csv) and [long](../conventions/stability-all.csv) integer enclosures. The first-order response at a capacity switch can differ on its two sides.

With independent offers, all initial censuses decay at and below .6073238275 for error .003, including those with initially strong agreement. The exact check covers **all** errors in the stated interval via [auxiliary bounds](auxiliary.csv) and [9,504 coefficients](margins.csv). An additional [diagnostic](descent.csv) compares the complete update and signed moments for 8,192 random censuses across errors and services. Each scored trajectory drops on its first step. This diagnostic is independent of the polynomial expansion. The deterministic [removal trajectories](remove.csv) start at the matched positive full equilibrium for .60. Switching to .02 keeps full occupancy through 1,200, with a final writer mean of .591. At .01, density at 120 is still one but by 1,200 it is below \(2\times10^{-75}\). With independent offers at .60, density is .00611 at 1,200 while the conditional writer mean remains .941.

## Finite forks

![Delayed loss and competing offers](../../figures/png/handoff.png)

Panel A draws **1,024 new histories per K** at λ=.60, carries every prefix up to the indicated time and branches from exactly the same census for the seven assignments. Continuations use separate streams. Estimates count already empty histories at zero. The graph shows a fork at round 300, K=4096. Dots and bars have pointwise Monte Carlo errors of 1.96 standard errors, with segments only a guide to the eye. A zero error estimate at an observed proportion of zero or one does not rule out rare failures. [Paired effects](A-effects.csv) report changes in density against an unchanged continuation, their paired Monte Carlo standard errors and conservative simultaneous bounds. See also [all endpoints](A-profiles.csv).

| At fork 300, K=4096 | Density +120 | Density +1200 | Nonempty +1200 | Full +1200 |
|---|---:|---:|---:|---:|
| Keep .60 | 1.000 | 1.000 | 1.000 | 1.000 |
| Shuffle selected winners | .849 | 0 | 0 | 0 |
| No reservations | .831 | 0 | 0 | 0 |
| Keep .01 | .988 | 0 | 0 | 0 |
| Keep .02 | .992 | .531 | .550 | .509 |
| Replace input marks by random masks | 0 | 0 | 0 | 0 |
| Bypass the work operation | .002 | 0 | 0 | 0 |

- The population can depend on a channel while appearing to function after its removal. Among the 1,016 prefixes meeting the full/90% condition at this fork, the .02 branch is still full for every prefix at +120. At +1200 only 51.3% are full. In the entire sample 556 late histories have non-tied old and new leaders, all still the same sign. These 556 exclude empty and tied outcomes.
- A switch to .02 after 10, 60 and 300 rounds gives unconditioned densities of 0, .039 and .531 at +1200 for K=4096. The last estimate has Monte Carlo error .0155. At K=256 the corresponding estimates are 0, 0 and .001. Finite maintenance is much more difficult than a fluid attractor alone suggests. At +120 the order can reverse. After a fork at 60, density with .02 is .519 at K=256 versus .070 at K=4096.
- Priority without location is not equivalent to no reservation at finite times. In particular, at K=256, fork 10 and +120, the means are .149 with shuffling and .001 without reservation. Shuffling retains the selection priority and the association of **site occupancy** with prior success, but strips persistent identity of a controller-position pair. Neither of these arms has an active history at +1200 on this grid.
- The two work controls differ. With bypass the mean density before any new allocation decays in expectation by a factor .95 per step, because there is at most one viable ticket per controller. At K=4096 and late fork, nearly every history still has an active site at +120 despite density .002. Masking still operates the mechanism against randomized inputs at a mean viable rate of .836, with additional possible capacity losses.

## Tracing both chains

[Panel B](origins.csv) physically realizes input symbols, locations and founder labels. At t=120 each history forks with common random numbers by round and location. In a shuffle, entire winners including settings and ancestry are permuted. A label identifies descendants of one initial controller. Many controllers with the same label can exist at different sites. **own** means its parent operated here last round. **other** means a valid mark is being used by a controller whose parent operated elsewhere. **distinct** is the subset of other where the new controller and the previous local writer have different founding labels. All three measurements are *before* the indicated encounter. They do not require that the sampled work response is positive.

| K, time in the keep branch | Histories | Mean labels | Other parent site / K | Different label / K | Fraction matching among different labels |
|---|---:|---:|---:|---:|---:|
| 256, 10 | 512 | 41.21 | .069 | .067 | .506 |
| 256, 120 | 512 | 6.17 | .388 | .277 | .975 |
| 256, 600 | 512 | 2.37 | .426 | .164 | .978 |
| 1024, 120 | 256 | 20.63 | .378 | .342 | .971 |
| 1024, 600 | 256 | 8.14 | .440 | .334 | .980 |

The fraction with a different label falls after 120 at K=256. At K=1024 it is still .373 at 240 and .334 at 600. Thus the prediction of rapid erosion transfers poorly to the larger system at this horizon. At 600, among 499 still active histories at K=256, 71 have just one label. None of 255 live histories at K=1024 has reached a single label. The expected work per reading from a different founder changes from −.116 to +.224 units at K=256. These are expectations under the specified physical operation, conditional on who reads what. The readers were selected over earlier rounds. This difference does not estimate a causal effect of crossing founder lines.

## Placement losses

Panel C compares [independent offers with uniform matching](C-effects.csv) on copied prefixes. With K=4096 and a switch at 300 the five matched arms are full in all 512 draws per arm at +600. Under independent offers, **483 of 512** at λ=.60 remain nonempty. Their unconditioned density is .0227, even though across all readers of valid marks .981 are aligned. At .61 every draw has survivors but the density is only .0597. At .65 density is .313, at .80 it is .818. The .80 contrast still exceeds .18 in magnitude. The [table](C-profiles.csv) includes early switches, K=256, bias among active sites counted as zero at extinction, and triple alignment both per K and conditional on survival. K=256 exhibits much stronger finite loss, e.g. at .61 after the late switch only 17.6% are nonempty. A finite observation at +600 is not a stationary density, particularly near the transition.

### Archives and uncertainty

- **A256.npz**, **A4096.npz**, **C256.npz** and **C4096.npz** contain uint16 arrays named by fork time and arm. Axes are history, check time, writer, reader, previous writer including blank. Parallel arms share the same history at time zero relative to that fork. No individual ancestry can be inferred from these arrays.
- **B256.npz** and **B1024.npz** contain **schema**, **prefix**, and one named array per arm. Axes are history, check time and field. Integer fields include the sum of squared label counts before normalizing. The [configuration](../../configs/forks.json) gives times and seed. Ages in A and C are relative to the fork. In B, step is absolute. All six archives support loading with pickle disabled.
- Profiles report mean and **se_** fields over independent histories, also retaining zeros for empty histories unless explicitly grouped as live. In A and C **same_rate** divides by **with_sign**, requiring a unique more common aligned triple both at the fork and at the endpoint. The group **established** uses only the full/90% condition at the fork and requires at least 40 such observations. Conditional alignment is an average over live histories. Rate columns ending in **fraction** and **yield** in B pool reads across histories, so large active histories receive greater weight. Per-K contributions such as **distinct_ok** and **distinct_work** retain history-level errors.
- In the A/C paired effects, each difference in density lies in \([-1,1]\). The radius \(\sqrt{2\log(2M/.05)/n}\) uses Hoeffding and a union bound over \(M=164\) potential comparisons including possible subgroups. Conditioning on the binary membership indicators justifies the bound at their realized sizes. The groups are not independent. Neither a subgroup comparison nor a trajectory selected for demonstration has the interpretation of a random sample from an astronomical population.

### Rebuild

Use the repository root. The exact stability verification needs C++17 with 128-bit integers. The count trials share F3's compiler and NumPy library requirements. The sample archive files are generated locally. Regenerating statistics requires only the score command if the archives are present.

~~~sh
export OPENBLAS_NUM_THREADS=1
python -m experiments.steady_certificate
python -m experiments.steady_proof --all
python -m experiments.offer_proof
python -m experiments.steadies
python -m experiments.mark_forks --workers 4
python -m experiments.mark_score
python -m figures.handoff
python -m unittest tests.test_forks tests.test_maintenance tests.test_marks tests.test_offers
~~~
