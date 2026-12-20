# Replaying a history of marks

[Model equations](theory/conventions.md) · [Experiment panel](../results/conventions/README.md) · [Engine](../genesis/marks.py) · [Example](../configs/marks.json)

~~~sh
python -m genesis marks configs/marks.json --seed 5 --steps 270 \
  --site 13 --fork 120 --mode shift --duration 10 --out runs/marks.json
~~~

All sites are numbered from zero. Each row t describes the census after t completed renewals, followed by one encounter causing the change from **before** to **after**. The baseline rows run from t=0 to 269. Under **intervention** the **continuation** starts from the same pre-encounter state at t=120. At 130 the old rules are restored to the now altered world. Both branches use random numbers keyed to the same site and round, including fresh inputs and bath uniforms. A difference on a particular seed is a paired illustration, not an effect estimate.

### An actual example in the pinned runtime

With the command above the population first fills capacity with at least 90% in a single triple at t=87. At t=120 the counts of matching old marks and readers are 253 before any filtering, out of 256. There are 134 same-site children from the preceding round and 122 children from other sites, 77 with a different founder from that of the writer. These are different tests for crossing a lineage boundary. The branch adds one modulo the alphabet to every mark used as input. Only three now have compatible offsets. The fresh symbol at site 13 is 1 and the original mark 0. Its current offsets both equal 1, so its working symbol is 0 normally, 1 after the intervention. In this draw the bath replaces the state with a high one. The site has zero work normally but loses one activation unit after the shift. Either way it leaves the same new mark. Normally it pays for one ticket but the pool does not place it. Under the shift there is no ticket.

Across all sites, net work changes from +67 to −115 activation units. Viable tickets change from 313 to 134. With 57 excess tickets lost normally, the two successor populations are 256 and 134. At t=130 the altered world still has one active position. At t=134 it is empty. The baseline remains full at the end. This is a chosen demonstration of a mechanism. The [grid](../results/conventions/README.md) has separate keys and denominators.

### Inputs and outputs

- **rule** contains d (2 through 64), **same** (zero increment), **setting** (high Gibbs probability), **reset**, **success**, **change** and **local**. Each position can issue up to two tickets. The endowment is one attempt per activation. Its value is logit(setting) minus logit(1/d) in thermal energy units.
- **capacity**, optional **initial** count (default full), **opening** = random iid offsets, aligned (independent writers, self-compatible readers), zero (common convention), or balanced (all pairs approximately equally represented). A partial population is assigned to random positions. Initially there are no informative marks. No controller is introduced later.
- **mode** = normal, shift (add one), random (independent fresh mask), or bypass (write, discard working symbol and use only the endowment). **placement** = matching, or collision (send each pooled claim independently to one uniformly random unreserved site and break ties by independent priorities). The collision option can waste claims at low coverage. Reservations always have priority.
- A fork can override any of **mode**, **placement**, **local**, **change**, **reset** or **same** for a positive duration, or to the end if omitted. The initial population, capacity and alphabet cannot change at a fork. In Python, use **MarkHistory.fork** for more complex interventions. After changing a source parameter the underlying random uniforms still match though realized symbols need not.
- **valid**, **matched**, **agreement** describe the unaltered substrate among actors. The first counts incoming nonblank marks, the second their matches to the reading offset, the last the largest number sharing any one common triple among current writing offset, current reading offset and old writer's offset. **compatible_after_filter** counts matches on actually retained old traces after any shift. It is zero if traces are masked or bypassed. **public** is the raw match probability from independent uniform draws of a current reader and a previous writer, null if either is absent.
- **own** and **other** partition valid positions by whether the controller's parent was on that site. **distinct** counts incoming marks with a different founder from the reader. Mechanical copies can move, and different sites may share a founder. **origins** and **root_concentration** count represented founders and sum squared fractions. None measures independent de novo origins.
- **effort** equals active sites plus total **work**. **delivered** counts viable claims after failures. **held** counts those reserved. **available** counts all proposed to the common pool. **wasted** is viable but unassigned. **filled** equals delivered minus wasted. In the site log **children** are the actual successor locations of the present controller, whereas **arriving_source** gives the parent of the controller that will occupy *this* location. Negative physical work can mean no attempt at all. A blank site still has an external input.
- **--site** appends a readable per-round ledger for one location. **--detail** additionally saves every site's columns, suitable for reconstructing the complete path for small runs. In these arrays x is the most recent symbol, m the actual incoming mark, k the old writer's offset (d for blank), w and r the current offsets, origin the current founder index, writer_origin the previous writer's founder and parent the previous source location. A missing index is −1. The individual view converts missing labels to JSON null. The age of a physical mark is one step. Further memory can persist in the configuration of copied settings.

Simulation evidence in the JSON belongs to this one seed. The [large binary count experiments](../experiments/convention_counts.cpp) integrate out symbols, identities and ancestry. They use the same allocation law in distribution with matching enabled, without guaranteeing the same sample given a numeric seed.

### Separate priority and continuity

~~~sh
python -m genesis marks configs/marks.json --seed 5 --steps 300 \
  --site 13 --fork 120 --shuffle --detail --out runs/shuffle.json
~~~

After all claims are settled and the winners' offsets are copied, **shuffle** permutes the winners over precisely the places they occupy. The substrate, mark, old writer label, and input stream remain attached to each site. A selected controller moves with its settings, founder, parent index and reservation status. After shuffling, **arrived_by_reservation** says how that controller qualified. Its destination may differ from its parent's site. For a single step, the unchanged branch and the shuffled branch have the same tickets, places filled, complete winners, statuses and newly written marks. Subsequent reads can differ. Use **--no-shuffle** to suspend this rule when starting from a configuration with **shuffle** set to true.

See the [matched, shuffled and collision experiments](../results/handoff/README.md) for unconditional differences and [the global loss result](theory/offers.md) for independent offers. The site engine always samples finite populations. No inference of stationarity can be made from one trace.
