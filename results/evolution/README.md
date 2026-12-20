# B4a · Can a shared record help and hurt the same evolving system?

[Local law and interpretation](../../docs/cohorts.md) · [design](../../research/design/B-evolution.md) · [configuration](../../configs/evolution.json)

```sh
OPENBLAS_NUM_THREADS=1 python -m experiments.evolution --workers 4
python -m experiments.population --replay 128 0.01 reference 0 0 --out runs/replay.json
```

The second command reruns batch zero and returns its world zero. Arguments are capacity, grid q, arm, batch and index. The [group list](groups.csv) specifies the widths, seeds, arm names and actual reversal rule. The first command samples missing batches into a versioned, untracked cache (about 3.5 GiB), then summarizes them. Use `python -m experiments.population --workers 4 --recompute` to replace cached samples. 57 groups, 422 batches, 108,032 trajectories of 360 renewals. No pilot trajectory is included. Each primary arm has 4,096 worlds. All other designs have 1,536.

## Primary comparisons

Start with 16 coin followers in 128 slots, no reading, no informative cue response in those founders. The repertoire of possible responses and their encoded changes are given. Access to the last three outputs by context can evolve. The blind control cannot read, but pays the same trait-specific charges and leaves marks. **Differences are the reference minus this control**, with axes as fractions of all trials or slots. Intervals are normal approximations with paired world-level errors and Bonferroni correction over these eight planned comparisons. They quantify sampling noise under the program.

| Switch probability per visit | Survival with access | Without | Difference, adjusted interval | Average occupied fraction difference, adjusted interval |
|---:|---:|---:|---:|---:|
| 0.01 | 0.2314 | 0.6021 | −0.3706 [−0.3983, −0.3429] | +0.0721 [0.0579, 0.0863] |
| 0.12 | 0.3101 | 0.5918 | −0.2817 [−0.3108, −0.2527] | −0.0316 [−0.0433, −0.0198] |
| 0.35 | 0.4873 | 0.5945 | −0.1072 [−0.1371, −0.0772] | −0.0463 [−0.0580, −0.0346] |
| 0.80 | 0.4868 | 0.6047 | −0.1179 [−0.1481, −0.0878] | −0.0415 [−0.0533, −0.0297] |

All endpoint losses exceed the design's 0.05 descriptive threshold. At q=0.01 the average occupied fraction **increases**. At q=0.12 the occupancy interval spans the negative 0.03 threshold. See [all differences and paired errors](contrasts.csv) and [levels and world-level errors](levels.csv). Response metrics in these tables are averages over world-steps with inactive zeros.

The [time series](series.csv) shows that at q=0.01 the survival difference was +0.0796 at 60 renewals, +0.0366 at 120, −0.0947 at 180 and −0.3706 at 360. Intermediate contrasts were chosen for description after looking. At 60 even the policy charges were identical functions in the two implementations, yet the distribution of policies had already diverged. The comparison estimates a total access effect that includes selection. It cannot identify the effect of disabling access **after** reliance has developed.

## Secondary and unfavorable checks

- At K=512 the four survival differences against blind reading were −0.255, −0.087, −0.015 and −0.008, MC standard errors 0.015, 0.014, 0.012 and 0.012. The last two are poorly resolved. Exchanging one reading rule for another matters. At K=128 and q=0.01 external refreshing gave survival 0.651, independent draws from the register 0.317, uniform writing 0.339, and a one-slot record 0.180. The external control injects information. A comparison to blind for that new writing rule needs its own matched control.
- Using four globally ticking contexts instead of changes only on visits gave endpoint survival 0.100 at the nominal 0.01 and 0.471 at 0.12. Matching the mean intervisit autocorrelation in a visit model gave 0.094 and 0.480. Matching a one-step marginal does not force agreement of whole histories.
- At 0.12 and K=128 the arms with no heritable variation, only mark-propensity variation, or uninformative private cues had endpoint survival 0.025, 0.020 and 0.016. The free and high-charge arms gave 0.394 and 0.053. This example depends strongly on cue availability and the assumed cost scale.
- At 0.8 the population can evolve opposition to marks. The [decomposition](direction.csv) gives mean signed reliance −0.127 just before step 60 among active worlds then, −0.117 in the subset continuing to just before step 360, and −0.162 in that subset later. The within-continuing-world change was −0.045 (MCSE 0.005), while differential loss contributed +0.010. At 0.01 the components were +0.403 and −0.039. This is a telescoping identity on survivors, not a causal account of why a particular world died. The positive-only arm at 0.8 attained survival 0.529, higher than 0.487 with signed reliance.

## No invariant developmental ladder

[Events](events.csv) are measured with 12-step windows. P means private cue contribution, M dependence on a public sign, B an immediate benefit of reading with charges held fixed, H an immediate loss, D a contribution to action choice from using more than the latest slot. The [exact definitions](../../research/design/B-evolution.md) require no objective or communication protocol. Quantiles of first times condition on ever crossing. All other event proportions divide by the initial number of runs. Loss includes termination unless labeled active. The measures need not be nested.

At q=0.12 and K=128, 1,614 histories crossed P before M, 876 crossed M before P, 16 crossed on the same visit, 47 crossed only P, 392 only M and 1,151 neither. [Order counts](order.csv). Joint PMBD occurred in 59.8% at least once, but was active in only 11.9% at the endpoint. M had a positive immediate contribution above threshold at some time in 69.0% and a negative one in 60.4%, with overlap allowed. An older-record effect is almost guaranteed to come and go under fluctuating signs. A threshold crossing need not imply that a durable institution has been gained or lost.

[Sensitivity table](definitions.csv). At the same q, PMBD endpoint prevalence ranged from 0.049% to 24.54% over the nine specified readouts. At default thresholds alone, a one-visit window gave 0.59%, twelve gave 11.94%, and 36 gave 18.16%. A long window can combine different capacities expressed at different times. A short one can miss a persistent ability that is rarely consequential. This ambiguity is a measurement property, with the underlying trajectories held **identical**. It is one reason to avoid estimating the frequency of "civilizations" by counting these markers.
