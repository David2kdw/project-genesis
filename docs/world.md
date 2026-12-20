# A single world as a network of reversible capacities

Run at the repository root with Python 3.11+ and NumPy/SciPy. The files in `configs` are inputs, not estimated rates. The model uses dimensionless time. The CLI is also importable from Python.

```bash
python -m genesis trace configs/world.json --time 40 --seed 5 --out runs/world.json
python -m genesis law configs/world.json --time 12
python -m genesis law configs/world.json --mark conjunction --odds 0.1 --time 12
python -m genesis trace configs/world.json --scale 'feedback gain=0' --seed 5
python -m unittest discover -v
```

The example seed 5 was deliberately chosen to illustrate losses and returns. It is not a random case offered as typical. Inspect the JSON in any editor. When no `--out` is given it goes to standard output.

## Interpretation

We model a **site**, not a species, a planet with a single mind or an entire history of matter. More than one substrate or lineage may underlie a capability. The network cannot resolve simultaneous groups or explain how a capability originates. These are input transitions, not emergent intelligence. A `mark` is a user-defined set of states. First hitting a mark is called success only for probability calculations.

| State | Operational meaning in the example | Important exclusions |
|---|---|---|
| empty | No modeled activity or reusable residue | No inference about prebiotic development |
| cycle | Activity capable of continued renewal in this environment | Does not establish autonomy or open-ended evolution |
| response | Cycle plus contingent feedback | Does not imply consciousness, reasoning or even learning |
| commons | Cycle plus a shared store reused across replacements | No imposed language, division of labor or intent |
| joint | Both capacities are present | Merely a conjunction, neither necessary nor sufficient for every meaning of civilization |
| residue | Reusable structure after loss of activity | Reuse is possible, not guaranteed |
| closed | End of the site's opportunity window | Absorbing within this model |

The shared store can precede feedback, as with a persistent collectively modified environment. Both can be lost or reacquired. `legacy` here includes an in-use store and an idle residue. The store's presence need not be detectable from outside. Passive traces, artificial radio signals and evidence for observers are different objects.

Rates describe **assumed mechanisms**. A channel is a four-element list `[source, target, rate, cause]`. Rates must be positive, finite and expressed in inverse model time. Omit absent channels. Different causes may have the same endpoints. Distinct states can have identical trait labels. The state list, channel graph, mark names and starting state may be replaced. No hidden ordering of traits is used. The exact solver is intended for small networks with well-resolved floating point rates. Dense matrix exponentiation has cubic cost.

### Why this default graph

The origin rate and selected capability rates are of comparable order so that alternatives and repeats can be studied in short examples. A local extinction rate of 0.23 is shared across all active states. With a store, it splits into rates 0.16 for leaving residue and 0.07 for erasure. The basic gain and loss rates for each capacity ignore the other. A common closure rate of 0.08 gives a checkable exponential survival function. This deliberately denies an automatic survival bonus for sophistication. The separate fact that activity can exploit residue, and the **reduced** total origin rate in residue (0.20 versus 0.24), are modeling assumptions, not empirical facts. An endogenous or state-dependent closure process is a different model.

## Mechanics and recorded evidence

From state i the waiting time is exponential with total rate \(a_i=\sum_{e:i\to j}r_e\). The next channel is sampled with probability \(r_e/a_i\). The exact generator has off-diagonal entries equal to summed rates and diagonal entries \(-a_i\). The initial row distribution p evolves as \(p\exp(tQ)\). Memoryless dwell times, constant rates and independence of competing clocks within a state are strong restrictions. A state label can hide ages or resources that make them untenable.

- `events` gives each time, preceding wait, source, target, cause, rate, total hazard, a uniform channel draw and other choices available. The order of channels matters for replay. A recorded cause is the label of the sampled mechanism, not a proof of unique causation in nature.
- `first` contains first arrival times. A JSON null means not seen by the cutoff. Consult the last state to distinguish unresolved cases from irreversible losses. An active start counts at time zero.
- `tail` records the last interval and the model probability of no further jumps for that duration. `log_density` sums log channel rates minus integrated exit hazards, including this interval. It is a density with respect to continuous jump times and discrete channel identities. It is not a dimensionless path probability.
- `law` returns **current** state probabilities and each mark's **ever** arrival probability separately. `mean_if_hit` is conditional on that mark having been reached by the deadline. A null value denotes conditioning on an impossible event.
- `--mark` makes first entry into the specified set absorbing. All reported probabilities then refer to the stopped process, including any other marks. Omit it for the actual reversible trajectory. `--odds` multiplies eventual odds, not finite-time odds. `--conditional` restricts to eventual hits and can still produce no hit before the requested time. These options do not describe interventions available to the inhabitants.
- Repeating `--scale 'cause=factor'` multiplies every rate with that label, before the stop or transformation. Removing a route can create traps. Total and relative rates generally both change. Two same-seed trajectories may diverge at the first change to the event list. Compare distributions or use a designed coupling for causal contrasts.

A seed determines the NumPy PCG64 stream, labeled `chain` and derived as in [randomness.py](../genesis/randomness.py). Replay requires the same configuration, numerical environment and ordering. The batch routine in [fate.py](../genesis/fate.py) independently uses uniformization, a common clock with transition matrix \(I+Q/\nu\), \(\nu=\max_i a_i\), discarding virtual self transitions from the jump count.
