# C3e–g · Reuse under competing routes

[Mathematical model and proofs](../../docs/theory/reuse.md) · Designs [C3e](../../research/design/C-graph.md), [C3f](../../research/design/C-jitter.md), [C3g](../../research/design/C-topology.md).

There is one initial activation, no outside replenishment, h=2 time units before the earliest possible arrival, w=5 time units of Poisson offers. The measured event R is **at least one site activated twice**. It says little by itself about the depth of the relay. For unit-degree normalization (equal_edges=0), each active sender splits rate β equally over its neighbors. For equal_edges=1 it assigns rate β to each edge. All examples are constructed.

Run in order from the repository root (no network access).

~~~sh
export OPENBLAS_NUM_THREADS=1
python -m experiments.network_paths --workers 4
python -m experiments.network
python -m experiments.jitter --workers 4
python -m experiments.topology
python -m unittest tests.test_fronts
~~~

## Agreement checks and a failed approximation

- [Events](events.csv) counts 55,296 independent engine runs, 11,266,741 proposals including anchors. First activation paths have at most n−1 links. One more offer can witness a repeat by time 7n. One history in 128 also undergoes a ledger audit. [Finite](finite.csv) uses independent endpoint samples. Its column vs_engine_z compares binary proportions using pooled standard errors when both expected counts exceed or equal ten in each group. Of 54 common settings, 39 allow the comparison. Largest absolute z was 3.203 for the cube with B=10, β=4. [Fresh replication](replication.csv) gave 7418/16384 vs 119487/262144 (z=−0.76). We kept both runs. The unit tests also compare the exact same Poisson events on 245 random weighted networks of 2–8 vertices with all proposals processed in time order.
- At β=128 all six shapes reached every site on every trial with B=8, 9 or 10. All such histories repeated with B=8, none with B=10. Zero observed failures in 16,384 trials still allows failure probabilities up to 0.000183 at one-sided 95% confidence per setting.
- At B=9, square and tetrahedron gave .87457 and .87567 vs .875 limiting. Ring and cube gave .99188 and .99304 vs .99219. The rooted star and path gave .98273 and .88959 vs .984375 and .88889. Equalizing per-link rates restored a common .875 limit with samples .87518 and .87177. [Candidate counts](senders.csv) give the full distribution of first senders with a potential late offer, including zero. Largest total variation distance from the limiting law among these eight settings was .01246 (rounded up).
- [Growing](growing.csv) contrasts exact stars and approximate complete networks with k neighbors of the root at β=k(log k+c), B=10. Only k=8,16,32 were simulated on cliques. At k=8,c=−2 the approximation .243 was poor against .910 observed. Its rigorous error bound .9999998 was uninformative. Other links readily overtake the direct paths here. The bound shrinks to 0 as k increases at fixed c. Large k rows are formulas only.

## What the high-rate limit missed

For first busy times iid uniform on [8.5,10.5], star and tetrahedron estimates at β=128 exceeded .25 by 3.68 and 3.74 nominal binomial standard errors. This triggered C3f. [Smooth](smooth.csv) uses 131,072 fresh endpoint draws per shape, integrates out busy times, and shares innovations across rates. At β=128 the tetrahedron gave .263193 (SE .000038) vs .263184 predicted by direct paths, the star .268141 (.000038) vs .268107. Against the new values the original estimates differ by −.16 and −1.64 standard errors respectively. Rate corrections vary by shape, with negative corrections on the square, ring and cube and a vanishing first-order term on the path. The table's error envelope bounds the neglected routes, excluding quadrature and sampling errors. high_rate_z in finite.csv uses the infinite rate as reference even where finite corrections can be large.

[Window](window.csv) tests B=9+v/β at β=128. Moving from v=0 to v=2 delays reopening by just .015625. The .875 common limit for the square and tetrahedron at v=0 gives way to observed .3953 and .5903. Degrees differ. The [regular comparison](regular.csv) controls both degrees and distances from the initial site. The triangular prism and complete bipartite graph on six sites have limiting probability 31/32 at v=0, yet at v=2 their integrated limit estimates are .71560 (.00042) and .67851 (.00044). Direct finite estimates .71639 (.00125) and .67961 (.00129) support the separation. Near saturation a plug-in variance led to a [misleading diagnostic](../../research/failures/boundary-diagnostics.md) which we corrected.

[Derivatives](derivatives.csv) reports analytic derivative integrands at step 0 and centered differences on common draws. The exact limiting slopes are −1/16 and −61/864 respectively. At step .05 both finite differences were over three standard errors from the slopes, at step .001 both were within 1.44. Numerical differentiation introduces bias. The mathematical proof is independent of these checks. Reported standard errors describe Monte Carlo variation, with no correction for multiple exploratory comparisons. None measures uncertainty over which clock assumptions would apply to natural systems.
