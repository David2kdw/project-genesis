# H3b extension · The same first observation under a reversal of provenance

[Original histories](../transfer/) · [post hoc design](../../research/design/H-balance.md) · [mirror amendment](../../research/design/H-mirror.md) · [proof](../../docs/theory/balance.md)

In the earlier sixfold expansion, no across-only arm reached the high-activity criterion at the last date. The static graph condition for this service requires at least 13 compatible labels, but they must also start at sufficient density. At density 1/6, 24 are needed for growth from equal shares. We went back to the original 16,384 checkpoints and selected **all 97** filled on both dates by a common aligned interpretation with identical positive label sets and at least 24 labels. All came from the high acquisition, favored-reading, K = 65,536 cohort. The original assignments were saved, including both layers. This is a mechanism test on a deliberately selected subset. It provides no unbiased frequency estimate for unknown settings.

## Which assignments differ?

Let x denote actual current counts, w actual previous counts and u a division of 65,536 as evenly as integers allow among the same labels. There are 393,216 sites after transfer. Each label can use every other label's records except its own. Every visible mark has the same interpretation. The only change at assignment is to provenance tags, which are thereafter copied from current carriers. No replenishment, reassignment on later dates, shuffling or priority.

The first four rules were fixed following the original H3b failure. The fifth, mirror, was added after inspecting the four deterministic predictions, before the finite continuations. A fresh random remainder allocation is used for each trial, shared by previous and mirror, independent on the two dates in both. Subsequent noise is independent in each intervention. Each row uses 97 starts with 24 repeats each.

| Rule | Current, previous | Positive deterministic limits | Finite high at 1,024 | Extinct by 1,024 | High rate |
|---|---|---:|---:|---:|---:|
| Unaltered | x, w | 0/97 | 0 | 2,328 | .0000 |
| Previous | x, u | 0/97 | 0 | 2,328 | .0000 |
| Current | u, w | 97/97 | 2,079 | 248 | .8930 |
| Both | u, u′ | 97/97 | 2,090 | 238 | .8978 |
| Mirror | u, x | 97/97 | 2,093 | 235 | .8991 |

The deterministic model uses exact equal shares without integer remainders. Both the uniform-current lower bound (valid for **any** previous distribution) and all 194 low-side checks use [outward bounds](certificate.csv) and [case-specific margins](collapse.csv). See [the proof](../../docs/theory/balance.md). The deterministic comparison does not imply permanent survival at finite capacity.

![Comparison of previous and mirror, and conditional frequencies in mirror](../../figures/png/inversion.png)

A and B use the same density data on different time axes. C counts how many starting histories had each empirical frequency in the mirror intervention. The bars show the group means. The active threshold is .15 of expanded capacity.

## What the first step misses

Inverting the assignment permutation gives an **identical aggregate first-step law** under previous and mirror. Finite observed mean densities at that date differed by −.00000338 ± .00001021 (mirror minus previous, conditional MCSE). At the second date the mean difference was .00394, even though every trial was still high. By date 20 the difference in high rates was 1. At 1,024 it was .89905 ± .00567 conditional on these starts. The separate standard error based on variation across the 97 checkpoint means is .01407. A zero estimated error where every trial agrees is a sample property. Comparing current and both gives only a small difference, both minus current .00473 ± .00813 conditional. Failure risk was greatest just above the equal-share boundary. In mirror the high counts were 435/624 with 24 labels, 462/504 with 25, 429/432 with 26, and 767/768 with 27–32. Each label count has a different composition of original histories. This association does not identify the effect of adding a label to a fixed state.

The intervention is intentionally artificial. It creates new inherited tag assignments and can require extensive external work. Its scientific use here is to separate a record's availability today from the composition of the future users who must replace it.

## Reproduction

Requires the archived [formation layers](../transfer/checkpoints/) from H3b.

~~~sh
python -m experiments.balance
python -m experiments.balance_certificate
OPENBLAS_NUM_THREADS=1 python -m experiments.balance_sample --workers 4
python -m experiments.balance_score
python -m figures.inversion
python -m unittest tests.test_balance
~~~

[Fluid trajectories](fluid.csv) are numerical, with status and first comparison date. [Finite means](census.csv) give cumulative visible and potential encounters in units of capacity, fractions, counts and errors. [Contrasts](contrasts.csv) and [by-start summaries](by_start.csv) separate unaggregated preparations. Conditional errors for a difference average the within-checkpoint variances of repeat-level differences, divide by the number of checkpoints times 24 and take a square root. Across errors divide the sample standard deviation of checkpoint means by the square root of the checkpoint count. They include continuation noise and are undefined where only one checkpoint has that size. These errors should not be added together.

[Paths](paths.npz) are indexed by history, arm, replicate, date, field. The final arrays replace date and field by current/previous layer and label, zero-padded to the maximum number r. Passage arrays use the same four events and censoring as [the diversity study](../diversity/). The cohort row indices in history point into the high_favored_65536 checkpoint file. The implementation did not filter trials by any outcome from the new draws.
