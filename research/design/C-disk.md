# C5 · Ballistic sparse space, growth, motion and the age of a map

20 December 2026 UTC. [Configuration](../../configs/disk.json). No catalogue, no fitted Galactic rates. The disk dimensions give room for light propagation over a significant part of the observation horizon. These are candidate sites, not a census of stars. Motion is a controlled approximation in one inertial frame. No circular orbits or relativistic frame changes. A completed site activation samples a new episode law even when triggered by a relay. Descent is a causal label.

## Pilot

An engineering pilot with seed 15000000 at one million positions gave 30,354 episodes, 41,006 flights, 5,926 active locations and 4,561 distinct locations visible to a static observer at (26,000,0,0) at year 200,000. Of these 3,594 were currently empty. There were 3,536 received broadcasts of which 3,446 had ended at the source before reception. Hence many visible locations could be active because of a *different* episode. The check used about 8 seconds and a peak around 221 MiB on this host. This observation motivated the following comparisons, prior to formal runs.

## Scale check

Run one fresh process each at N=10,000, 100,000, 1,000,000, 10,000,000. Use a distinct fixed seed at each size, 15000101 through 15000104. Multiply all disk scales and observer position by the cube root of N divided by one million, keeping local rules and expected spatial density scale fixed. Same horizon in absolute time. Do not compare visibility fractions across these sizes as if they measured the same physical system. Record raw event counts, end state, runtime phases, peak process memory, and an audit of the complete history. Report once, distinguishing performance measurements from reproducible outputs. Do not construct dense all-pairs matrices. This tests the ability to run a sparse, large-coordinate-domain system. It cannot demonstrate feasibility at every conceivable density, lifetime or resolution.

## Ensemble

Use the unscaled disk and 24 paired seeds 15001000 through 15001023 for all five treatments. Baseline, zero drift, slower relays (.005 c), faster relays (.08 c), and no relays. Hold the potential spontaneous proposals, disk positions and per-site activation random streams fixed within a pair. The realized genealogy and the consumption of random choices need not agree. Interpret pathwise divergence as a property of this coupling. Compare static vs moving Jaccard overlaps for current and visible sets. Do not impose an assumed sign on speed or drift effects.

Audit every run. For the baseline observer at times 25, 50, 100, 150 and 200 thousand years and a central control at 200 thousand years, compare retarded-state counts against a separate forward calculation of arrival intervals. Every episode radiates from ages 1 to 13 kyr and is alive for 16 kyr. A 4 kyr trace follows the end of any emitting episode. Count distinct sites with a received signal or trace once, prefer a received signal for attribution when both are present. Compare to a direct unretarded map (delay set to zero for observation only) and to activity now. Partition visible locations into empty now, same episode still active, active successor with same root, or new family. Count how often the responsible root still has *any* active member. No horizon truncation of the scheduled stop time when calculating activity, and no inclusion of flights as active sites. A different convention about continued existence in transit could change those conclusions.

Primary quantities at year 200,000, off center, per history

1. active sites, visible sites,
2. fraction of visible sites now empty, fraction still in the same episode, fraction whose family has some active member,
3. Jaccard index of active vs visible sites.

Summarize spread across histories and paired contrasts relative to baseline, with approximate 95% Student intervals Bonferroni-adjusted across the 24 primary contrasts. If any denominator is zero, record it, exclude the undefined fraction and disclose sample counts. Other outcomes are descriptive. The primary purpose is to distinguish object, episode and family identity and demonstrate the cost and resolution of the simulator. All conclusions depend on imposed clocks, eligibility, exclusion, observations and synthetic coordinates. No estimates of real activities or identification of emissions with intelligence.
