# B4d · A record can survive one population without helping the next

Run `OPENBLAS_NUM_THREADS=1 python -m experiments.legacy --workers 4` and `OPENBLAS_NUM_THREADS=1 python -m experiments.legacy_check --workers 4`. [Protocol and amendments](../../research/design/B-legacy.md) · [first action](arrival.csv) · [survival](survival.csv) · [conditional check](conditional.csv) · [replication](replication.csv).

Completely remove all carriers at step 120 at eligible sites. The first empty step includes the removal. The storage rule inserts a blank at each encounter with a context. Inject 16 fresh, unrelated carriers after a gap g. We force arrival and specify the compatibility of the channel. This is a test of how a programmed physical legacy can matter, not an estimate of independent origins, of deliberate communication or of discovery of a code.

## A first-visit prediction made without continuing the simulator

C=4, d=3. Fix one of the C possible contexts for the first post-gap visit. During the gap it received \(i\sim\mathrm{Bin}(g,1/C)\) blank entries. For \(i<d\) let \(S_i\) be the majority sign among the newest \(d-i\) pre-gap slots, measured relative to the pre-gap orientation of this context. Use 0 on a tie, including no records. For \(i\ge d\) the sign is also zero. In the visit-clock model, that orientation has correlation \((1-2q)^{i+1}\) with the one at return. Thus conditional on the full pre-gap world,
\[
 V=E_{i,\mathrm{context}} |S_i|,\qquad
 A=E_{i,\mathrm{context}} S_i(1-2q)^{i+1}
\]
give probability of a usable sign and its expected signed alignment. The visiting context is uniform and independent of the preceding gap. If the archive was full, the probability of any surviving physical sign is \(\Pr(i<3)\), equaling 1.0000, 0.9492, 0.3907 and 0.00264 for gaps 1, 4, 12 and 36. The code checks actual initial occupancy in each register. V can be smaller due to ties. For coin fallback and initial reliance x=.75 the predicted match difference from deletion is \(xA/2\), and the per-carrier output difference is this times \((H-L)e^{-c_m x}\). Flipping every old mark negates the first difference, even though it need not negate subsequent effects.

There were 2,735, 2,319 and 2,237 eligible worlds out of 4,096 each for q=.01, .12 and .80. After one empty step all still presented at least one sign in the first context. Observed fractions permitting a majority vote were 0.991, 0.961 and 0.822. Conditional match differences averaged +0.338, +0.206 and −0.086. The same readable polarity can be disadvantageous in rapidly reversing conditions. For founders initially ignoring all marks the first effect was zero by construction.

**Rare-event check.** At q=.01, g=36 an empirical-SE comparison for the first-action difference gave −3.08. Only three worlds presented valid votes and the sum of their signed alignments was one. Conditional on each prior world the sign has probabilities \((V-A)/2,1-V,(V+A)/2\) for −1,0,+1. Convolving these laws gives mean 6.337, SD 2.676 for the sum and unadjusted probability 0.0577 of an absolute deviation at least as large. The apparent severity depends on estimating variance from just three nonzero terms. No grid cell was deleted.

## Matched future outcomes

Below are end survival fractions after 60 post-arrival replacements for initial readers. Absolute signs can take different meanings relative to the current orientation. "Invert" flips only the pre-existing signs, once. New deposition uses the same original mapping in all arms.

| q | Gap | Retain | Clear | Invert | Retain minus clear, conservative family interval |
|---:|---:|---:|---:|---:|---:|
| .01 | 1 | .8761 | .8322 | .0227 | +.0439 [.0087, .0788] |
| .01 | 12 | .8592 | .8252 | .5218 | +.0340 [−.0003, .0682] |
| .12 | 1 | .3096 | .3424 | .0772 | −.0328 [−.0818, .0164] |
| .12 | 12 | .3329 | .3290 | .2514 | +.0039 [−.0449, .0527] |
| .80 | 1 | .0022 | .0072 | .0089 | −.0049 [−.0142, .0044] |
| .80 | 12 | .0085 | .0040 | .0049 | +.0045 [−.0063, .0152] |

[Survival table](survival.csv) includes matched normal and conservative binomial-component intervals over 12 planned contrasts. The largest effect was from **alteration** rather than presence. At q=.01 and g=1, inverted minus cleared survival was −0.8095 with conservative interval [−0.8339, −0.7810]. The trial fixes interpretation and gives no reason to expect unrelated real systems to share a decoding scheme.

## A delayed effect on initial non-readers

After looking at the results we selected q=.01, g=4 for a second comparison. The original inverted-minus-cleared difference for initial non-readers was −0.0486 (MCSE 0.0119). On 16,384 new histories, 10,862 eligible, the difference was −0.0250 (0.0061), conservative pointwise interval [−0.0423, −0.0078]. Retain minus clear gave +0.0155 [−0.0015, +0.0324]. When policy change in the reading coordinate was prevented and all innovations were shared, every count at all 60 steps matched across the three arms. That equality is implied by the absence of any other causal route and serves as a code check. With changes allowed, new policies can access surviving signs and pass effects forward through later records. The smaller replicated magnitude is a caution about selecting an extreme exploratory contrast.
