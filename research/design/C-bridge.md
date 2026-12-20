# C3b · Can the same local dynamics reverse the prospects for spatial spread?

2026-12-20 UTC after B4a, before the new local samples and spatial comparisons. Exploratory question **selected** because B4a at q=.01 had lower mean lifetime and higher mean occupied area with reading. Nothing about actual extraterrestrial mobility is inferred.

## Mechanism

Regenerate 64 paired libraries, each with 256 new finite histories per arm at K=128, switch .01, 360 steps, the rest as in configs/evolution.json. Library b uses seed 875000+b and arm keys reference/blind. Each accepted episode samples uniformly within the library for its arm. Terminate at loss or a hard local cap at step 360, whichever comes first. This is an explicit imposed stop. One renewal = one artificial year here. Every launch aims blindly at one of the nearest reachable sites. Children start from new initial conditions with the same library law, without copying the previous site's actual history. There are no additional initiations.

Compare these intensities λ times w at local age t, using the count **entering** each step.

- Calendar, w=1 while active, λ=1/207 per year.
- Load, w=n/K while active, λ=1/104 per year.
- Repeat both with λ separately normalized by the empirical library so the expected number of attempts over an episode is exactly 1.10 for every library, choice and arm. These interventions *change rates*. They are counterfactual tests of shape after matching the mean.

The first two rates deliberately place reproduction means on opposite sides of 1 according to B4a. They are not data-derived estimates of real rates. Compare with an infinite supply of fresh sites where every attempt can succeed. Predict a change in the sign of the **mean potential offspring** contrast in new samples. It is an open question whether finite spread shares the reversal. At matched means, check if heterogeneity or exclusion still matters.

## Spatial design

Static 17 × 17 planar lattice at unit spacing. One fixed central anchor. Up to 4 or 24 nearest targets (deterministic site ID tie rule), range 3.05, speed 0.1 c. Horizon 4,800 years, no refractory delay. Any path to generation ten takes <3,906 years if the intermediate episodes are accepted, since each parent can launch only for 360 years. Use 64 shared-seed independent worlds per library and setting (seed 885000 + 64 b + world). Decouple arms within a library where indicated by the cohort simulator. Shared randomizations are for precision. Numerical count differences are assessed over independent libraries.

Primary outcome is probability of reaching depth 10 at least once, by relation, arm and neighborhood. Contrast access minus disabled in each of eight settings with a paired library standard error. Provide simultaneous 95% normal or Student intervals using Bonferroni over these eight contrasts. Primary interpretations retain uncertainty even if an individual unadjusted test would differ. Other summaries are descriptive. Compare with the exact fresh-target finite-generation probability, extinction fixed point, mean potential descendants, realized number of episodes and extent of reuse. Do not call a finite horizon event permanent survival. If a computational pilot is needed, keep it on a separate seed.
