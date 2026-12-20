# B4c, f · Deliberately looking for a change of sign

Run `OPENBLAS_NUM_THREADS=1 python -m experiments.search --workers 4`, then `OPENBLAS_NUM_THREADS=1 python -m experiments.contexts --workers 4`. [Search plan](../../research/design/B-search.md) · [context comparison plan](../../research/design/B-context.md) · [screen](screen.csv) · [confirmation](confirm.csv).

**Question.** B4a found lower endpoint survival with an endogenous register in all four primary settings. Does this extend to a broader set of the same response rules? It does not.

The screen uses 256 ten-dimensional scrambled Sobol points, 512 trials per arm and point. Survival at step 360 was more than 0.05 higher with access in 13 cells and more than 0.05 lower in 106 cells. Both survival proportions were at most 0.01 in 42 cells and at least 0.99 in 42 cells. The coordinates and transforms were chosen to search a space, not to represent a natural distribution. Counts over this design do not estimate how common a phenomenon is. Extreme differences are selected from noise as well as structure.

We chose the three largest positive and three most negative screen differences. The independent confirmation sample used 4,096 paths per arm and cell with external histories paired. Intervals use exact binomial limits for each discordance direction and a union bound across both directions and the six selected primary comparisons. Selection was independent of these new paths. The evidence is conditional on the selected settings.

| Index | C | Depth | Screen difference | New access | New blind | New difference | Conservative family interval |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 118 | 16 | 7 | +.324 | .300 | .006 | +.294 | [.270, .317] |
| 138 | 16 | 7 | +.289 | .304 | .001 | +.303 | [.280, .325] |
| 244 | 4 | 7 | +.205 | .338 | .122 | +.216 | [.183, .248] |
| 86 | 1 | 7 | −.826 | .130 | .979 | −.849 | [−.866, −.829] |
| 146 | 1 | 3 | −.801 | .163 | .990 | −.827 | [−.845, −.807] |
| 175 | 1 | 7 | −.738 | .161 | .888 | −.728 | [−.752, −.701] |

For exact reproduction use the script's Sobol index, since displayed parameters in CSV files are rounded. All six directions were supported. Their context counts were conspicuously different, but so were other properties. In particular the positive cases had less accurate individual cues (u between .554 and .567) and slow per-visit switching. A simple division by any one property would be confounded.

## Within-setting challenge

[All outcomes](contexts.csv) · [planned C=16 minus C=1 contrast](primary.csv). New simulations, 2,048 worlds per arm, same six choices. Hold other parameters fixed within an index. Visit clocks only change orientation between visits to a given context. Step clocks can make a mark stale between two visits even if no one observes the change. No ability to recognize a stale sign has been added.

| Index | Blind | C=1 | C=4 | C=16 | C=128 | C=16 step clock | Difference 16−1, visit clock |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 118 | .008 | .080 | .141 | .312 | .170 | .012 | +.232 [.191, .272] |
| 138 | .001 | .362 | .369 | .294 | .032 | .057 | −.067 [−.118, −.016] |
| 244 | .125 | .241 | .335 | .436 | .288 | .111 | +.195 [.143, .247] |
| 86 | .980 | .129 | .553 | .892 | .971 | .983 | +.762 [.726, .794] |
| 146 | .982 | .160 | .329 | .564 | .877 | .954 | +.404 [.356, .450] |
| 175 | .886 | .161 | .551 | .828 | .868 | .843 | +.667 [.625, .704] |

The first five numeric columns give survival fractions. The blind arm can be shared because no absolute-orientation policies are present and reading is disabled. The first blind batch for each index reproduced its path summaries exactly with a different context count and clock under the same random streams.

Extra contexts can interleave good and bad periods, delay first use of a sign, change the distribution of acquired policies and reduce the number of meaningful records at any given time. The last point is especially important when C is large compared with the horizon. A step clock also changes the expected usable information of each mark. Enabling access at C=16 in cell 118 gave survival .312 with a visit clock but only .012 with a step clock. Meanwhile in cell 86 the apparent recovery with increasing C largely returns to the very high no-reading survival. It would be misleading to say that more contexts always promote survival or make archives more helpful.
