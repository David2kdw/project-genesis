# C5c · Does faster transport have opposite effects on sites and lineages without spatial competition?

20 December 2026 UTC. Follow-up to the paired results in [C5](C-disk.md). The C5b run has started. Its progress log shows total episode counts for completed tasks. The family-status summaries have not been opened.

## Theory before numbers

Use a potential tree of activity whose shape, lifetimes, launch ages and route lengths are held fixed as speed changes. Every birth gets a fresh site. Uniform external initiations in a finite interval starting from empty, no interaction between families. Accelerating moves every start and ending weakly earlier. Total site-time up to a fixed calendar horizon can only increase. A family's last possible ending can only move earlier. For a uniformly sampled founder age the mean number of active sites should rise (weakly), the fraction with current **or future** activity should fall (weakly), and the active family fraction should also fall when all inter-generation gaps are bridged by parent lifetimes. Seek a counterexample for active fractions with gaps. Distinguish these statements from assertions about a single age or the same family on a finite geographic network where the potential tree can change.

## Quantitative control

Use years in thousands. A fresh site lives 16, launches at rate .15 on ages [2,12), with deterministic additional travel d. Take distances 25,100,200,300 light years and speeds .005,.02,.08 c. Delays are in [0.3125,60]. Ages uniform up to T=100,150,200, and report additional fixed-age values. Predictions for long times and comparisons based on the full potential history are retrospective.

For \(R(t)=P(\text{active at }t)\) take R=0 at negative ages and 1 at ages [0,16). For \(V(t)=P(\text{active at }t\text{ or later})\) use V=1 for all t<16. At t≥16 apply the same recursion to both,
\[
 F(t) = 1-\exp\left(-.15\int_2^{12}F(t-u-d)\,du\right).
\]
Track expected active site counts with the additive linear equation including the root. Do not infer either family probability from that mean. Bound the solution on a mesh with outward rounding, compare resolutions, check the no-gap identity for d≤4, and test signs across all distance/speed combinations. Seek an exact independent mean via finite sums of uniform convolutions. These comparisons isolate timing away from finite targets. No fitting of d to the disk results.
