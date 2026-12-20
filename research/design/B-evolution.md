# B4 · Evolving reliance, inheritance, and the cost of shared error

Plan frozen after the [location pilot](../../results/pilot/README.md) and B3a. Observational labels and grids are choices made for the present experiments. The pilot helped select them. B4 uses fresh seeds. Subsequent programs may reuse the B4 paths for descriptive diagnostics, but primary comparisons are fixed here.

## Questions

1. In these laws, does access to an endogenous trace help a neutral starting cohort survive, or can the same access hurt it? Does occupancy tell the same story? The pilot suggests a change with the environmental switching rate. The analytic rare-policy and low-density optima supply no finite-cohort prediction for this experiment.
2. Can public response appear or disappear without sustained private cue response? Can an older cohort still change the current distribution of actions? Does access to older signs help when compared with only reading the latest one? A mathematical dependence on a trace does not imply cumulative improvement.
3. Which apparent results arise from restricting the strategy space or the clock? If reversal is common a population might evolve opposition to its own trace. Surviving populations are a selected subset. Separate within-path change from differential loss.
4. A separate fork study will compare short and persistent changes after the first 120 replacements, on a fixed pre-intervention set. Another study will test a Markov approximation to the capability labels. Protocol details to follow before their own data collection. Do not use B4a summaries to tune their evaluation split.

## B4a design

Unless varied below use the defaults in the pinned configuration. Capacity 128, 4 independent contexts selected iid uniformly each step. A symmetric orientation changes with probability q on **visits**. H=2.1, L=0.16, u=0.64, e=0.01, three-sign majority. A single sign per visit sampled by action output. Start with 16 coin responders who make no use of the archive. Private policy is coin, cue or reversed cue. Reliance spans −1 to 1 in steps of 0.25. Negative values invert the mark. Costs and changes of inherited policy as configured. No new seeding or external losses in this study. Duration 360. Count activity after the renewal, without conditioning on eventual success.

Use 256 worlds per reproducible batch. External draw streams match between treatments within q, capacity and batch. Different arm names select independent streams for within-world action, slot and transmission randomness. A fixed number of external variates is drawn each step regardless of events. No inference assumes equal demographic noise between treatments. Keep both paired differences and marginal levels. Reruns of the same random designs are not independent samples.

- For q in 0.01, 0.12, 0.35, 0.80 at K=128 use **4,096** worlds per q and arm for reference and disabled reading (same charges, mutation and writing). The primary effects are access minus disabled reading on endpoint survival and on time-averaged occupied fraction over all 360 post-renewal counts. Use paired world-level standard errors and normal intervals with a Bonferroni correction for these eight summaries. Count a difference in survival of 0.05 or occupied fraction of 0.03 as substantial for this descriptive study. Do not label smaller effects universal or unimportant. Report all signs, all comparisons and raw denominators.
- For each q at K=128 use **1,536** worlds per additional arm. Vary one element from the reference at a time. Depth one, independently sampled signs, unweighted writing, external writing, no negative reliance, five base policies including constant signs, globally ticking context states, and a visit-clock rule matching the average intervisit sign correlation of that global clock. At K=512 include reference, disabled reading and depth one, each with 1,536 worlds. Pair to the corresponding prefix of the reference where available. For one-step sign autocorrelation \(r=1-2q\), averaging \(r^L\) over a geometric wait L with mean C gives \(r/[C-(C-1)r]\). Set the matching q to one half of one minus this expression. This only matches marginal orientation transitions. It does not match their timing or cross-context dependencies.
- Additional controls at q=0.12, K=128, 1,536 worlds per arm. Disable policy change entirely. Disable only change to the base. Remove informativeness of the private cue (u=0.5). Set both charges to zero. Raise both to 0.15. These point controls are exploratory, not a global sensitivity analysis.

## Measurement and events

For a given current composition and orientation, compare a policy's match probability \(p_j\) with counterfactual probabilities \(p_j^0\) if its current record is suppressed, \(p_j^1\) if only the newest visit is available, and \(p_j^c\) if the private cue is made uninformative. Costs stay fixed. Compute per-current-carrier summaries with frequencies \(f_j\), charge multipliers \(w_j\), \(D=H-L\).
\[
 E_r=\sum f_j |p_j-p_j^r|,\quad
 G_r=D\sum f_j w_j(p_j-p_j^r).
\]
\(E_r\) is a total variation distance for each binary response, then averaged. It avoids cancellation of opposing policies. \(G_r\) is a signed change in expected pre-competition output. It is neither a change in eventual growth nor a comparison with deletion of the entire archive since the start. Inactive steps have zero contribution.

At the end of each replacement with a full window of 12 consecutive visits and positive count afterwards, measure the following from the preceding actions including this one. There is no reseeding, so these histories were continuously active.

- P, useful private response, mean \(G_c\ge0.04\).
- M, material influence of a public record on current policy, mean \(E_0\ge0.10\).
- B, net positive immediate output contribution from reading **at fixed costs**, M and mean \(G_0\ge0.02\). Report harmful influence separately when M and mean \(G_0\le-0.02\).
- D, influence beyond the newest visit, mean \(E_1\ge0.025\). With depth one this must vanish. Neither this nor B requires private sensing.
- PM and PMBD are conjunctions, two deliberately narrow proxies. They are not definitions of intelligence or civilization.

Track ever, endpoint, first crossing, subsequent loss with and without termination, recovery, and relative order of P and M. Report all-run probabilities. A visit-averaged gain can be positive in one window and negative in another. For the reference and blind arms at K=128 vary window length over 1, 12, 36 and multiply all thresholds by 0.5, 1, 2 in a factorial sensitivity check. Endpoint and ever proportions are the sensitivity targets. No changes to the dynamics are allowed.

Compare signed reliance before replacements 60 and 360 among those active at 60 and those active at 360 (times are one-based here). Use a telescoping difference of survivor composition and within-continuing-world change. If a group is empty, leave the respective estimate blank. Interpret all secondary contrasts descriptively with Monte Carlo errors, not a second family of significance tests. Preserve full tables including null and unfavorable contrasts.
