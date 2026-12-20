# B4b · Intervene on the same past

[Design](../../research/design/B-forks.md) · [code](../../experiments/forks.py) · [timing replication](timing.csv) · [all contrasts](interventions.csv)

Run `OPENBLAS_NUM_THREADS=1 python -m experiments.forks --workers 4`. These are new histories, using the same underlying rules as [B4a](../evolution/README.md). Two different estimands require two different denominators. Positive differences favor the first arm named in each comparison.

## Independent temporal check from the beginning

At K=128 and q=0.01, 4,096 original worlds per assignment, no exclusions. Survival with ordinary access minus survival when reading has been disabled since the start. The four times were selected using B4a and fixed for this replication.

| After renewals | Access | Disabled | Difference | Adjusted normal interval | Conservative interval |
|---:|---:|---:|---:|---:|---:|
| 60 | 0.7319 | 0.6526 | +0.0793 | [0.0506, 0.1081] | [0.0403, 0.1181] |
| 120 | 0.6528 | 0.6152 | +0.0376 | [0.0076, 0.0676] | [−0.0027, 0.0777] |
| 180 | 0.5173 | 0.6099 | −0.0925 | [−0.1230, −0.0620] | [−0.1330, −0.0518] |
| 360 | 0.2375 | 0.6089 | −0.3713 | [−0.3995, −0.3432] | [−0.4080, −0.3335] |

Both uncertainty calculations support opposite directions at 60 and 180. The sign at 120 is less robust to the method. The contrast at 360 concerns the entire simulated history, including failure to become established.

## Interventions after 120 replacements

Copy every active reference world at step 120 and compare its potential futures under the programmed interventions. Match the entire past and future external innovations, with separate future demographic randomness. At K=128 there were 2,674 eligible worlds at q=0.01 and 2,354 at q=0.12, each from 4,096 original worlds. Survival for **240 additional renewals**, conditional on eligibility. See the design for the timing of the reversal and wipe.

| q | Intervention | Comparator | Survival pair | Difference | Conservative interval |
|---:|---|---|---:|---:|---:|
| 0.01 | half access | normal | 0.9877 / 0.3639 | +0.6238 | [0.5911, 0.6533] |
| 0.01 | disabled | normal | 0.9252 / 0.3639 | +0.5613 | [0.5224, 0.5975] |
| 0.01 | reversal and wipe | reversal | 0.3482 / 0.0625 | +0.2857 | [0.2481, 0.3219] |
| 0.12 | half access | normal | 0.9129 / 0.5514 | +0.3615 | [0.3196, 0.4014] |
| 0.12 | disabled | normal | 0.9690 / 0.5514 | +0.4176 | [0.3803, 0.4524] |
| 0.12 | reversal and wipe | reversal | 0.5544 / 0.5718 | −0.0174 | [−0.0667, 0.0320] |

The gate reduces actual reading probability without directly changing inherited policies or charges. Subsequent changes of policies are allowed. Half access leads disabled access in the slow case and trails it at q=0.12. At q=0.01, the half-access arm's mean occupied fraction was **lower** than normal by 0.110 over the first 12 future renewals (MCSE 0.0021), then **higher** by 0.162 over all 240 (0.0051). There is a short-term cost. The timing and the no-history comparison cannot be interchanged.

At K=128 and q=0.01, erasure alone without a reversal gave 0.345 survival versus normal 0.364. Switching all orientations without a wipe gave 0.0625. The combination restores much of the normal probability, not the much higher survival after a persistent gate. Mismatched-context reading gave 0.101. A 60-visit pulse of q=0.8 gave 0.059 with normal reading and 0.463 when reading was temporarily suspended. These exploratory comparisons point to the importance of sign alignment and correlated errors, without proving a unique mediator. At K=512 and q=0.12, normal survival was already 0.904. The extra protection from disabling access is then much smaller in absolute terms. Strong effects in one cell do not carry over unchanged.

## Uncertainty

For a binary paired difference each world's contribution is +1, −1 or zero. Standard errors use the variance across independent world pairs. The ten specified primary contrasts share a familywise 5% error budget. The adjusted normal intervals use the corresponding Bonferroni critical value. The conservative intervals compute exact binomial bounds on the two marginal discordance frequencies and subtract them in opposite directions, with a union bound over both marginals and the family. This construction tolerates zero cells. Secondary binary contrasts include pointwise conservative intervals. Occupancy is continuous, with world-level Monte Carlo errors. All coverage statements refer to repetitions of the **simulation design**.
