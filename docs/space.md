# Spatial histories and observations

The spatial process describes generic activity at locations, possible transfer to other locations and information that can reach a stationary observer. Specifying what activity represents and whether it is detectable is part of an experiment. The process does not infer colonization drives, identify species or require centralized plans.

## Try a complete record

From the repository root, with Python, NumPy and SciPy installed, run

    python -m genesis space configs/space.json --seed 5 --out runs/space.json
    python -m genesis audit runs/space.json --routes --replay
    python -m genesis observe runs/space.json --time 3500 --site 442
    python -m genesis why runs/space.json --attempt 17
    python -m genesis observe runs/space.json --time 3500 --position 0 0 0 --unlimited
    python -m genesis observe runs/space.json --time 3500 --instant

All identifiers are zero-based. No presentation step changes the simulated history. The [small example](../configs/space.json) was chosen to expose multiple mechanisms. In the tested environment its 100 activations include descendants whose parents had already ceased activity before arrival. At year 3,500 there are 14 active sites and 10 visible sites with only one in common. At site 442 the observer sees a trace of episode 65, while episode 89 of the same family is active. The observation samples year 3210.48 there. The query returns both ancestries.

Attempt 17 is a relay. At year 897.98 its sender had six eligible choices. Site 438 was drawn with probability one sixth. Episode 12 had already stopped there at 1070.40 when the relay arrived at 1087.40. The exclusion interval ended only at 1100.40. The query shows the resulting refusal, the earlier episode and the possible routes. This is a retrospective reconstruction of the local decision and the cause of the recorded outcome. A different destination would require a new simulation to estimate downstream effects.

Two other examples are available.

    python -m genesis space configs/bridge.json --seed 5 --out runs/bridge.npz
    python -m genesis audit runs/bridge.npz --routes --replay
    python -m genesis space configs/disk.json --seed 15000103 --compact
    python -m genesis space configs/disk.json --seed 15000103 --out runs/disk.npz

The last two commands use a million synthetic candidate positions. Choose compact JSON when only summaries are needed. A full record with a path ending in .npz stores typed numeric tables in a compressed archive and skips the conversion of every position to Python lists. All three query commands read either full format. For large output avoid printing complete JSON to a terminal.

## Physics and event order

Units are light years and years in a single flat-space inertial frame, with \(c=1\). All episode ages are coordinate times. Proper-time aging, scattering, aberration, redshift, Galactic potentials, energy costs and gravitational dynamics are omitted. Ballistic positions are prescribed for all times. A small speed is a way to perturb a network on a finite horizon. It is not an orbit integration.

- **Disk.** Sample the cylindrical radius with density proportional to \(r\exp(-r/a)\) on \([0,R]\), uniform azimuth, independent two-sided exponential height (scale h). Thus the projected surface density falls exponentially. The vertical distribution is unbounded. A positive drift sets the same speed in independently chosen isotropic directions. Initial positions use a separate stream. For general Cartesian arrays use the Python Sites class.
- **Exogenous proposals.** A superposition of equal independent per-site Poisson processes at rate origin_rate per year, started empty at time zero. Draw the next time at aggregate rate \(N\lambda\), then a uniform target. Fixed anchors are additional [year, site] proposals. Neither a Poisson origin nor an anchor bypasses exclusion.
- **Acceptance.** At any site, activity covers the half-open interval [start, stop). An arrival during it is busy. An arrival before stop + refractory then faces a refractory refusal. Otherwise it activates the site, increasing the local ordinal and choosing a fresh, equally weighted profile. Exact ties between proposals are broken by anchor, origin, relay, then proposal ID. The queue is chronological in **arrival** time. The attempts table is in **creation** order. No ancestral properties automatically pass to a successor, although root, parent and temporal depth are retained as causal labels.
- **Launch clock.** Conditional on its profile each activation independently draws Poisson departures with piecewise constant intensity launch_rate times the optional weights on its launch windows. In a window [age a, age b) with weight w the mean is \(\beta w(b-a)\). A relay can arrive after its initiator loses the capacity to launch or ends. Departures must occur inside their own windows. A departure with no reachable target is recorded as unreachable. Proposals arriving after the horizon remain in flight. Scheduled episode stops can lie after the horizon.
- **Site streams.** A named key from the run seed, site and ordinal select a generator for profile and departure draws. This permits deliberate pairing of histories that start from the same sites and exogenous inputs. Two arms with different earlier occupancy can assign a given ordinal to different families, block different proposals or consume different numbers of choices. Such a pairing is a convention, not a unique causal decomposition.

## Navigation and causality

At departure t let r be target minus sender position, u the target velocity and v the travel speed. Assume \(|u|<v<1\). A relay flies a straight constant-speed path in the chosen frame, using a prescribed target ephemeris. Solve
\[
 |r+u\Delta|=v\Delta,\qquad
 \Delta=\frac{r\cdot u+\sqrt{(r\cdot u)^2+(v^2-|u|^2)|r|^2}}{v^2-|u|^2}.
\]
The implementation rationalizes the numerator for negative dot product. Keep \(\Delta>0\), \(v\Delta\le\text{reach}\), excluding the sender. Of these, retain the earliest k intercepts (neighbors), breaking ties by site ID, and draw one uniformly. Multiple proposals may choose the same location. A sender has no access to whether a target is occupied or will accept. Ephemeris knowledge is an assumption. A failed arrival still consumes the attempt. Exclusion of zero-duration travel also removes contacts at exactly co-located points.

The initial positions are indexed in a k-d tree. For a query centered at the departure point, any eligible target must have begun within distance
\[
 R+u_{\max}(t+R/v)
\]
by the triangle inequality for \(R=\text{reach}\). Apply the exact interception test within this superset. Static queries may reuse an LRU cache. The memory required for geometry is linear in N plus the index. The queue and complete ledger grow with events. This sparse algorithm can become slow for dense neighborhoods, large drift times the horizon or a large number of high-rate activations. There is no general linear work guarantee.

## Observation

For a receiver at fixed point o and observation time T the simulation computes the lookback \(\tau\) using the intercept formula with \(r=x(T)-o,\ u=-\dot x,\ v=1\). The recorded state is evaluated at \(T-\tau\). The receiver's optional limit is applied to this distance. States before time zero give no evidence. The comparison flag --instant sets the light delay to zero for **observation only**.

There is a separate forward algorithm. A signal emitted at t arrives at \(g(t)=t+|x(t)-o|\). Since \(|\dot x|<1\), g is strictly increasing even through a passage at o. Push every interval [a,b) to [g(a),g(b)). A finite instrument radius L admits a source exactly when \(g(T-L)\le T\). This gives an independent range check without solving a quadratic. At exact floating-point boundary coincidences, tiny shifts relative to an interval endpoint can flip membership. [Forward checks](../tests/test_arrival.py) include exact integer boundaries, empty and moving examples. [C5](../results/disk/README.md) compares both algorithms at scale.

All the following counts are of **distinct sites**, not independent trials.

| Field | Meaning |
|---|---|
| active, launch, emitting | At T, respectively alive, inside a launch window, inside an emission window. No range cut. |
| past_active | Alive on the past light cone, without an instrument cut. |
| received | Inside the receiver limit and emitting at the appropriate source time. |
| relics | Inside the limit and within the relic interval of an earlier profile that emitted at least once. |
| vacant_relic | Showing such a trace without a locally active episode at the sampled **source time**. |
| visible | Union of received and relics. |
| received_after_end | Received signals from episodes that have ended by T. |
| visible_but_empty, active_unseen | Set differences of visible and active at T. |

A relic covers [stop, stop + relic). It models a detectable post-activity trace, with the same travel delay as a signal. Only a profile with a nonempty emission window creates one. Its visibility does not imply occupation and it does not block renewal. A site can show both a trace and new emissions. For attribution, prefer a received signal, otherwise the most recent visible relic. The observer command also reports a partition by current identity.

- same is still the same local episode.
- successor has a different local episode with the same root.
- other now belongs to an independently initiated family.
- empty is unoccupied at T.
- ongoing is a separate count of visible sites whose attributed root has **any** active member at T. Common roots count families once. Active descendants need not be visible. Families with only ongoing flights do not count as active.

The Jaccard index is the overlap of visible and active sites divided by the size of their union. Fractions with empty denominators are reported as empty strings. The time argument of observe is reception time. Ancestry, scheduled stop, currently active identity and the ledger are simulation ground truth available to a researcher, not additional observations available to the model receiver.

## Profiles and scale transfer

Explicit templates provide a positive duration and optional lists launch and emit of ordered, disjoint half-open age intervals. Missing windows default to the entire lifetime. An empty list disables that function. Positive intensity weights may be specified per launch interval.

The [bridge example](../configs/bridge.json) takes independent initially occupied histories from the [local cohort process](cohorts.md). It permits no reseeding or forced resets. Convert each active step into step_years of coordinate time. For launch and emission, use all, none, or a classification from the previous completed measurement window. P means an immediate predictive cue gain above threshold, M means a reading intervention changes behavior, PM requires both, B and H mark beneficial or harmful reading and D marks an effect from older records. PMBD combines the named positive conditions. See [measure.py](../genesis/measure.py) for exact definitions. The alternative launch label load allows all active times and weights intensity by the cohort fraction at step entry. A world still occupied at the calculation cutoff becomes a **forced** finite ending. The cap is recorded. Thresholds, eligibility laws, units and reuse of a finite library are assumptions. Descendants draw fresh profiles, so the bridge includes no transmission of an evolving policy across space. [Experiment C3b](../results/bridge/README.md) varies the coupling.

## Record schema and audits

A full genesis.space.1 record contains the input config, seed, actual profile bank, initial Cartesian position and velocity arrays, episodes, attempts, totals and snapshots. Episode fields give site, zero-based ordinal at that site, profile, start, stop, parent, founding root, depth and incoming attempt via. Attempt fields give kind, parent, target, depart, arrival, outcome and child or blocked_by when applicable. The sentinel −1 indicates an absent index. A missing arrival is null. All profile and record IDs index arrays.

The compressed representation genesis.npz.1 has a UTF-8 JSON header in a byte array, positions and velocities as floating point matrices, and two structured arrays with integer indices and double precision times. Missing arrival uses NaN in this representation alone. See [storage.py](../genesis/storage.py) for the ordered categorical dictionaries. No pickle deserialization. Work with trusted local files and enough memory to unpack them.

1. Default audit reconstructs decisions from a separately sorted list of all recorded arrivals, checks acceptance, refusal and expiry, family relations, flight equations and lengths, then totals and snapshots. It cannot detect a consistently omitted proposal or an incorrect sampling law by itself.
2. --routes recomputes all eligibility lists and checks the selected destination or claimed absence. It shares the navigation routine, which is also [compared to exhaustive searches](../tests/test_geometry.py).
3. --replay regenerates the entire history and checks exact agreement, including initial conditions and profile bank. This can detect changes in seeds, configuration or code. It is not an independent implementation. Use the recorded software environment for bitwise replication.

For related mathematical results see [branching approximations](theory/branching.md), [two-site returns](theory/alternating.md), [repeated use](theory/reuse.md) and [arrival coverage](theory/coverage.md). The [static catalogue](theory/sky.md) is a separate geometry check. Its percolation probabilities cannot be inserted as waiting times.
