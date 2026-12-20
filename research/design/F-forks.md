# F4 interventions after the stationary analysis

20 Dec 2026. Reference state [the original hypotheses](F-maintenance.md), main mathematical result at ba721aa. Before fixing this panel I saw F3 data, the positive stationary classification with matching, one selected site history with shift at seed 5, and a deterministic collision sweep. In the sweep I saw no biased steady root at .60 but one at .61, .65, .8, 1. No finite fork panel has run. This is a public-in-the-repository timestamp for internal tests, not an external registration.

## Panel A · Which routes are still needed after a shared prefix?

Use the F1 binary rule with λ=.60, all sites initially filled, fresh independent fair offsets, no valid marks, exactly as in F3. New seed and batch keys. For each K=256,4096 simulate 1,024 base histories. Copy **all** histories at t=10,60,300 including the empty ones. At each fork follow for 1,200 more steps with matching, varying exactly the following settings. Common prefix. Continuations may use disjoint random streams conditional on the copied states. The purpose is the effect averaged over draws, not maximal coupling of individual counterfactuals.

| arm | change from the base |
|---|---|
| keep | no change |
| priority | shuffle the winning controllers uniformly among just the selected destinations, retaining who won and which sites are filled each step |
| none | remove all reservations |
| low | lower λ to .01 |
| small | lower λ to .02 |
| mask | mask all incoming marks by independent uniform symbols |
| bypass | all controllers continue writing but skip the work contact and use exactly one attempt |

Record activity density, nonempty, full, largest aligned triple per capacity, its sign relative to the fork leader (ties excluded from this sign comparison), and current writer bias at offsets 0,1,10,50,120,300,1200 after each fork. Key estimands are the **paired** changes in density at 120 and 1200 vs keep, with uncertainty over prefix histories and future draws. Report unconditioned means, including zero after extinction. Also separate histories that met the F3 strict criterion at the fork (full and ≥90% in one aligned triple), when at least 40 such prefixes exist. State all denominators. Inspect rather than assume whether more retention always helps or whether standing variation makes the larger system safer after a change.

Predictions based on the fluid results. At late forks and 1200 rounds, priority and none should lose substantially more mass than keep, even if very similar at first. A pre-aligned system at larger K should usually cope better with .02 than .01 or no retention. Early and late .02 switches should be very different. Systematically better maintenance by the smaller K would point to sampling-assisted retention. Mask and bypass are destructive controls with mean total viability <1 at every composition. Bypass should decline more slowly than masking.

## Panel B · Visits, actual transfer and relatedness

Count identities in a separate panel using physical sites. For K=256 use 512 histories, for K=1024 use 256 histories. Pair all random draws by site/time where possible. At t=120 fork keep, priority, none and small. At t=10,60,120 on the common path and at +1, +30, +120, +480 on the forks measure the fraction of all places carrying marks from the present controller's own parent, from other sites, and from **different founding lines**. Record matching counts, number and concentration of founder labels, available work conditional on origin, and simultaneous activity. Founder tags are unique for initial controllers. Distinct tag reads are a subset of cross-site reads, which also include relatives. I expect that distinct tags will become much rarer, potentially disappearing while active signal use continues at high occupancy and many users still arrived from elsewhere. Evaluate this possibility with and without conditioning on continuation. A disappearing label does not show physical copying of the mark, or continuity of the actual writer. Inspect the limits of this test in a population with one surviving founder.

## Panel C · Placement as a hidden dependency

At K=256,4096 simulate 512 copies of the base prefixes at t=0 and 300 through 600 additional rounds. In each copy set λ=.55,.60,.61,.65,.80 and compare independent offers to free places with collision losses against matching at that same λ. Measure live, density, mean writer bias magnitude among active sites (zero when empty), conditional mean alignment, and aligned mass per K. Use times +1, +10, +50, +120, +300 and +600. Compare paired changes in activity at +600. The full-occupancy entry criterion should be nearly unreachable in a collision system. Report absolute mass, do not use this criterion alone to call failure. Keep the route independent of proposal type under both rules. The new operation includes a tie breaker among competing tickets at a destination.

Hypotheses. Requiring a complete matching grants a powerful service. At .60 replacing it after formation should destroy much of the gain from starting with high agreement. At .80 colliding claims should matter less. A continuously tunable range near .61 may have low-density activity with a detectable net sign. Test whether the unconditioned finite means and the fluid stationary possibilities agree even in order of magnitude. Compare transient and long-run behavior.

## Uncertainty and separation

All inference is conditional on the stipulated artificial laws and horizons. Unit of replication = one independently launched history. Inspect distributions and paired Monte Carlo errors. For the preselected density differences, give simultaneous distribution-free bounded-difference radii using union bounds as well as the (usually smaller) standard errors. Multiple times from one prefix are dependent. Empty and singleton denominators are never silently imputed as success. Changes of protocol are diagnostic, not additive decompositions of a single effect. Further experiments following these panels will be labeled as such. Archive seeds, code and summaries. No split is conditioned on an outcome from the future of that fork.
