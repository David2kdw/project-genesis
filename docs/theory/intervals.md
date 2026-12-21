# I1 · Recovering activity intervals from repeated binary visits

Consider one **resolution cell** observed on dates \(1,\ldots,m\), indexed in increasing order with arbitrary spacing. We know the joint law of m bits. Each bit reports at least one recovery. No count, emitter identity, flux or linkage is retained. Later we examine how hard this law is to estimate from independent replications. Having one actual history, a set of unrelated fields, or a list of only triple confirmations is a different experiment.

The result concerns *spells*, defined by continuity of eligibility for observation. A single organization may have many, no organization need be involved, and several overlapping spells can be present. This develops [C1](coverage.md) for a nonstationary finite calendar with imperfect observations. The mathematics uses elementary marking and inversion, with [earlier work on related models](../../literature/notes/intervals.md). We make no priority claim.

## 1. Model on a visit grid

For every \(1\le a\le b\le m\) there is an independent Poisson number of spells with finite mean \(w_{ab}\ge0\) **eligible exactly at visits a through b**. Spells missing every visit leave no trace in w. A spell at j is recovered with probability \(q_j\in(0,1]\), independently across spells and dates. There are no false positives. Stationarity, memoryless lifetimes, equal durations and equal new arrivals per date are unnecessary.

For example take an arbitrary Poisson measure on emission onset, distance, lifetime and other marks. A single arrival interval might be \([s+r,s+r+L)\) in units where light speed is one. Restriction to its first and last eligible dates partitions the visible part of the measure into disjoint sets, giving precisely this form. This remains true if the lifetime distribution depends on start date or location. Random shared field conditions, multiple episodes from one origin, correlated sites and fragmented beams need separate assumptions. See §5 below.

Define the expected number eligible throughout i to j
\[
 C_{ij}=\sum_{a\le i,\ b\ge j} w_{ab},\qquad i\le j.
\]
Allow \(C_{0j}=C_{i,m+1}=0\). Both directions between C and w are simple, including at the diagonal
\[
 w_{ab}=C_{ab}-C_{a-1,b}-C_{a,b+1}+C_{a-1,b+1}.                 \tag{1}
\]
It follows by differencing first in the start and then in the end. Thus \(\sum_{b\ge a} w_{ab}\) gives the mean number newly *eligible on the grid* at a. When this mean is positive, the fraction of it with \(b\ge j\) gives the conditional survival of these spells to j. Left and right censoring remain, including every start before visit one and continuation beyond the last. Neither spells that end in a gap nor changes of state inside a gap can be enumerated independent of the continuity assumption.

## 2. A transform of the observable law

For a subset A of dates write \(V(A)=P(\text{no positive bits on A})\). A finite model implies \(V([m])>0\). Put \(B(A)=-\log V(A)\) and for nonempty S set
\[
 h_S=\sum_{\varnothing\ne A\subseteq S}(-1)^{|A|+1}B(A).
\]
The empty values are \(V=1\), \(B=h=0\). For example, \(h_i=B(i)\), \(h_{ij}=B(i)+B(j)-B(ij)\) for distinct dates. Here subscripts on h denote *sets*. The two subscripts on C denote endpoints and may coincide.

**Observation identity.** With the assumed independent recoveries,
\[
 h_S=\left(\prod_{j\in S}q_j\right) C_{\min S,\max S}.          \tag{2}
\]
Indeed the void exponent is a sum over spells of their intensity times the chance of a hit *anywhere* on A. Independently mark each spell in advance with its set R of successful dates. The alternating sum of the indicators of \(A\cap R\ne\varnothing\) over nonempty \(A\subseteq S\) is \({\bf1}_{S\subseteq R}\), by inclusion–exclusion. This step even works for arbitrary dependent marks **within** each independently marked spell. The independent-date assumption then gives the product. Contiguity reduces eligibility throughout S to eligibility at its endpoints. In particular the ordinary probability of m successes is **not** the chance that a single spell generated them.

The transform loses no information. The alternating sum is its own inverse, giving B from h. Exponentiation yields V. For a pattern with ones exactly on R its probability is \(\sum_{D\subseteq R}(-1)^{|D|}V(R^c\cup D)\). These steps assume the population law. Using empirical proportions can produce undefined logarithms and negative intensities.

### Complete model check

For any proposed q in range construct \(C_{ii}=h_i/q_i\), \(C_{ij}=h_{ij}/(q_iq_j)\) for \(i<j\) and w by (1). In addition to positive full silence probability require

- every entry of w nonnegative,
- for every subset with at least three dates,
  \[
  h_S=h_{\min S,\max S}\!\!\prod_{j\in S,\ \min S<j<\max S}\!\!q_j.   \tag{3}
  \]

These are necessary **and sufficient**. With these intensities an independent Poisson construction has exactly the specified h by (2), hence the original law. In particular triples need not test higher-order interactions. Keeping single and pair marginals plus one suitable triple suffices to determine all w under a common q if the model holds, but does not test all its restrictions. An m-date table has \(2^m-1\) free probabilities. Three dates with arbitrary interior w and common q have seven continuous parameters and a locally invertible map when \(w_{13}>0\) and \(0<q<1\). A good fit on three dates alone is weak evidence about mechanism.

## 3. Sharp identification for one common q

If there is a spanning pair \(i<k\) with \(k\ge i+2\) and \(h_{ik}>0\), then every \(i<j<k\) must give
\[
                       q=h_{ijk}/h_{ik}.                        \tag{4}
\]
Check the range of q and the complete model conditions above. In a compatible law, q and **all** w are unique. One does not need to recognize any individual repeat.

For a compatible collection of just single and pair laws there is a simple sharp set. Take missing end terms as zero and write
\[
 d_i=h_{i-1,i}+h_{i,i+1}-h_{i-1,i+1},\quad
 q_{\min}=\max\left(\{0\}\cup\{d_i/h_i:h_i>0\}\right).
\]
For \(a<b\) the quantity \(q^2w_{ab}\) from (1) depends only on pairs. On the diagonal it is \(qh_i-d_i\). Hence every q in \((0,1]\cap[q_{\min},1]\) works for those marginals. When checking possibly incompatible pair data also require the off-diagonal differences nonnegative, \(d_i\le0\) wherever \(h_i=0\), and a nonempty q range. Marginal probabilities must describe consistent bits with finite log voids. The constructed model proves sufficiency. If no spanning pair exists and all higher h vanish, the same feasible set holds for the full law. The boundary \(q_{\min}=1\) can force perfect recovery even with two dates.

**An exact rival.** For any admissible \(q<1\), take \(1<r\le1/q\). Change q to \(rq\), divide all w by \(r^2\), and add \((r-1)C_{ii}/r^2\) to each diagonal. All one- and two-date binary laws are unchanged. Every h of order \(k\ge3\) is multiplied by \(r^{k-2}\). This proof covers unequal visits and time-dependent intensity. The rival need not obey a stronger mechanism that links neighboring w values, such as a known stationary duration model. If only full-span spells are allowed, \(h_{ij}/h_i=q\) whenever \(h_i>0\), so **two** visits can suffice in that model.

## 4. Distinct recovery probabilities

Assume a compatible law. Call a date j crossed if some pair \(i<j<k\) has \(h_{ik}>0\). Every crossed date has \(q_j\) fixed by (4) with j in the middle. All such ratios for a given j must coincide. An uncrossed date can lie only at an endpoint of any positive-intensity interval containing it. This includes the first and last dates.

**Upward closure.** Raise \(q_j\) to \(q'_j\ge q_j\) on any uncrossed date. Independently for each eligible spell keep j with probability \(q_j/q'_j\), otherwise trim that endpoint, deleting an empty spell. Independent thinning and superposition preserve the required independent Poisson form. The set of successful dates has exactly the old law. Repeating on other uncrossed dates is valid, including the two ends of a single interval. Thus simultaneous feasibility can be tested by setting every uncrossed q to 1 and checking (1)–(3) with the fixed interior ratios. For all data including possibly incompatible laws also test zero endpoint h in (3) against every higher-order h with those endpoints.

**Sharp marginal bounds.** Use that all-ones assignment on the free dates as a reference. For one such date j alone let \(x=1/q_j\ge1\), holding every other free q at 1. Then \(w_{ab}(x)=A_{ab}+(x-1)D_{ab}\) because each C contains \(x\) at most once. Compute A at 1, D by subtracting A from w at 2. Equation (3) remains unchanged because no positive pair crosses j. The exact range is
\[
  1\le x\le 1+\min_{D_{ab}<0} A_{ab}/(-D_{ab}),
\]
where an empty minimum is infinity and x remains finite. Indeed a marginally feasible x remains feasible after raising all other free recoveries to 1. Conversely this slice is a construction. The same range bounds \(C_{jj}=xh_j\). Separate endpoints of these ranges need not be jointly feasible. The complete test gives the sharp joint set. For example, with two dates sharing a positive pair, \(w_{11}\) and \(w_{22}\) restrict each other's detection probabilities. With three dates and no crossing, \(w_{22}\) can constrain a sum of two reciprocals.
