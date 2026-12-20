# Reading the finite-cohort simulator

A site holds a count of temporary carriers and an independent physical store for each of several recurring conditions. One "carrier" means one continuation of a response policy with one claim on space. A "record" is a change in the shared medium detectable at a later encounter. No teaching, language, consciousness, group intention or social units are implied. The assumed copying, discrete replacements, minority policy variants and binary encoding are strong restrictions. This model tests the consequences of those choices, including choices that may load it toward fragile behavior.

## Run or inspect

```sh
python -m genesis cohorts configs/habitat.json --seed 5 --steps 300 --out runs/local.json
python -m genesis register configs/habitat.json --points 81 --out runs/limit.json
python -m experiments.population --replay 128 0.01 reference 0 7 --out runs/trial.json
```

The first command uses a demonstration with seed arrivals, a change of regime and two imposed disturbances. It is distinct from the fixed experimental designs. At seed 5 the first injection is at step 6. The first activity ends after step 105, before the planned high-switch interval 140–199, wipe at 200 and removal at 250. Indexing starts at zero. The second command uses **only** the rule section, and gives the infinite, single-context stationary limit with a positive cue fallback and no costs. It does not integrate the finite configuration or use its schedules. The third command replays one path of [B4a](../results/evolution/README.md) in its actual batch.

```python
from genesis.cohorts import Cohorts
from genesis.policies import Change, Habitat

sim = Cohorts(Habitat.load('configs/habitat.json'), seed=80, worlds=32)
for _ in range(100):
    sample = sim.step(inspect=0)
print(sample.detail)
control = sim.fork('baseline', schedule=())
treatment = sim.fork('gate', schedule=(Change(100, 40, access=0.5),))
for _ in range(40):
    a = control.step().values
    b = treatment.step().values
print((b['next_n'] - a['next_n']).mean())
```

Passing a new schedule replaces the old one in the fork. Omitting it keeps future changes. Conditional forks begin at the same microstate, sharing external innovations by value. Use distinct arm names to refresh independent future action, slot and transmission draws. This short example is for operation, not inference.

## State and chronology

The [configuration](../configs/habitat.json) is one JSON object. All omitted fields have the defaults in [policies.py](../genesis/policies.py). The common archive and world orientation are in absolute signs −1 and +1. Zero in an archive means no mark. The physical medium at a world has C registers, each D slots in newest-first order. The first encounter draws from an initially fair orientation in each context, independently between worlds. At each step the [transition engine](../genesis/cohorts.py) does the following.

1. Pick a context iid uniformly (order **random**) or visit the next in cyclic order (**cycle**). Under clock **visits**, flip only the encountered orientation with probability q. Under **steps** flip all orientations independently with q. Skip the first simulated switch since the initial vector is already fair. Unvisited, previously unseen contexts can receive a switch before first use without changing their fair distribution. A scheduled **reverse** then complements the full vector.
2. A site-wide **reset** removes all carriers, and a **wipe** clears all traces independently. Unscheduled shocks have per-step probabilities **disaster** and **erosion**. An empty site not being reset may receive an independent injection of **seed_count** carriers with probability **seed_probability**. All founders share **founding_base** and **founding_x**. Initial count **initial** may be zero. None of these inputs models a physical origin process. A replacement cohort does not inherit a policy from dead carriers through the record.
3. Read the chosen context's prior signs. Majority gives a shared binary sign or no vote on a tie. Sample means each user independently samples one occupied slot uniformly. This is integrated in the action probabilities. Blank slots are skipped when voting or sampling but consume age and capacity. Classify a vote by its match probability f relative to this visit's orientation. A missing vote forces the fallback.
4. A policy consists of one fallback (**coin** fair, **plus** or **minus** fixed, **cue** correct with probability u, **inverse** correct with probability \(1-u\)) and a signed reliance \(x\in[-1,1]\). Given a usable vote it reads with probability \(a|x|\), where a is **access** (default 1). It follows a sign at positive x and reverses it at negative x. With baseline match probability \(p^0\) the total is
\[
 p=p^0+a\mathbf1_{\rm vote}\big[(1/2-p^0)|x|+(f-1/2)x\big].
\]
5. For each policy j, independently sample \(c_j\sim\mathrm{Bin}(n_j,p_j)\) correct actions conditional on the shared state. Multiply output by the charge factor \(w_j=\exp(-c_s\,\mathbf1_{\rm sensor}-c_m|x_j|)\). The charge is attached to the available policy even when blocked. Define \(R_j=w_j[H c_j+L(n_j-c_j)]\), \(R=\sum_j R_j\). The [slot model](theory/finite.md) gives \(N'\sim\mathrm{Bin}(K,1-e^{-R/K})\). Occupied labels are multinomial with probabilities \((R_j/R)_j U\), for row-stochastic policy-change matrix U. There is no recruitment from zero.
6. A single action sign is preserved before crowding. Conditional on the realized actions this is independent of the slot lottery. **output** draws the correct sign with probability \(H\sum_jw_jc_j/R\). **uniform** uses \(\sum_j c_j/\sum_j n_j\). **external** writes the true orientation. **off** writes a blank. A sign independently flips with probability **error**. Insert the result into the visited register and drop the oldest entry. An empty visit writes a blank even in the external control. An active site that fails to renew can leave a last mark. A record can persist for many unobserved steps if a context is rarely visited.

The control **read** has modes normal, off, latest (newest slot of that context only, even if blank), and other (next context cyclically). Writing always happens in the actual context. Scheduled changes have integer **start** and **duration**. Intervals are left-closed, right-open. A true boolean intervention is applied at every step in its interval. **switch**, **cue**, **access** and **read** may be overridden for an interval. Overlapping assignments to the same variable are rejected.

### Policy change

Each transmission changes the fallback to a uniformly chosen *different* allowed fallback with probability **mutation_base**, unless only one exists. Independently it attempts a one-position move left or right on the ordered **strategies** list with probability **mutation_record**. Both directions are equally likely and moves past an endpoint stay there. This is a finite transition graph, not open-ended evolution. Uneven grid spacing would change the implied scale. When many types are present we independently randomize categorical labels using NumPy's multinomial function after moving the largest entry to the remainder slot for numerical stability.

## What a trace explains

- **before, n, next_n** are counts entering a step, after interventions and injection, and after stochastic slot filling. **removed** marks a site-wide reset of a nonempty population. **loss** means a nonempty acting cohort was followed by zero slots. **episode_age** counts active visits since injection. The identities of carrier continuations are integrated out.
- **context, orientation, source, signs, source_times, valid, match_if_read** allow a prior vote to be traced through the record history. Missing source times are null, an unavailable match probability is −1. **retained** is physical occupancy of the source register, **oldest_age** elapsed steps since its oldest surviving entry, **prior_episode** how many occupied entries predate this episode. The other-context intervention changes the source.
- **correct, intensity, filled** refer to realized correct actions, total attempt intensity and conditional probability a slot fills. **write_match** is the probability before corruption, **corrupt** the event, **record** the actually deposited sign. Listed policy rows give indices, rules, counts, conditional match probabilities with and without the record and with latest-only reading, realized correct actions, pre-competition intensities, post-change shares and next counts. Rows empty at both ends are omitted, so displayed shares may sum to less than one. A newborn variant can have a positive next count despite zero intensity of its own.
- **reliance, signed_reliance, sensor, signed_sensor** describe inherited composition. **private_use** measures actual chance of using an informative or inverted cue channel. **record_use** is the chance of consulting a valid vote. **type_concentration** is the sum of squared current type frequencies.
- **expected_match, expected_output** average over this step's action randomness, including charges for output. **record_effect** and **deep_effect** are within-policy changes in the binary action distribution when disabling reading or keeping only the latest slot. **record_gain, cue_gain, deep_gain** are signed changes in conditional output against suppressed reading, uninformative cue or latest-only reading. All hold costs and current composition fixed. Inactive steps contribute zero. These immediate effects, defined in [the design](../research/design/B-evolution.md), cannot replace full [future interventions](../results/forks/README.md).
- All measurement is downstream of the physical transition. Sampling with diagnostics disabled has the same state path. [Classifiers](../genesis/measure.py) are optional functions on recorded data. They do not set the renewal rule.

## Reproducibility and limits

The generator uses named PCG64 streams for exogenous innovations and independent endogenous draws keyed by arm and fork time. A replication is identified by its configuration, **batch size**, seed, arm, schedules and index in the batch. Drawing world 7 in a batch of 256 does not give the same innovations as simulating one world with seed 7. `Cohorts.trace` starts from the initial state. Individual draws reflect NumPy implementation details, so use the pinned versions for path-level replication.

The simulator assumes synchronous replacement, binary choices, cost-weighted resource mixing, a finite repertoire and one transmission channel. It cannot establish what intelligence, life or a civilization is. Relics can be read without teaching or shared ancestry because the code supplies a compatible interface. An intervention deliberately changing this assumption has [large effects](../results/legacy/README.md). There is no conversion factor from steps to years.
