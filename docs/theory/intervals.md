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

## 5. What the same data can mean

Here and below the log-void ratio is a *population* statement. Even exact satisfaction of (1)–(3) is consistent with the following alternatives.

* **Unknown interruptions.** Allow arbitrary subsets of dates instead of intervals. Independently marking a Poisson spell with the subset of its successful dates and then splitting by mark gives independent Poisson counts of those subsets. Treat each nonempty subset as perfectly recovered intermittent activity. This alternative has the same complete observable law at **every** m, yet recovery is one. Conversely the marked nonempty intensities themselves are identifiable if the independent Poisson subset model is maintained, by upper-set inversion of \(h_S=\sum_{R\supseteq S}v_R\). Their nonnegativity is necessary and sufficient in that larger model. Splitting one marked spell into independent singleton spells is generally invalid because it destroys overlap.
* **False positives.** Independent spurious hits with probability \(f_i<1\) at date i are exactly absorbed by adding \(-\log(1-f_i)/q_i\) to \(w_{ii}\). Independent clutter of this kind does not change a spanning ratio. It leaves bona fide singletons unidentified. Correlated clutter could itself look like multi-date occupancy.
* **Shared failure.** A single cell-wide gate for a visit can miss all spells together. For an extreme example, take one full-span source for sure and independent gates with probabilities \(g_i<1\). The resulting independent bits equal a model with only singleton intensities \(-\log(1-g_i)/q_i\), for *any* q vector in range. This example also drops the Poisson assumption about the source. Even with Poisson arrivals a common all-calendar outage of probability b changes the void to \(b+(1-b)V(A)\), so the log transform is generally no longer additive over sources. A gate shared across the entire survey can also destroy independence between replicated cells.
* **Heterogeneous recovery.** Suppose every spell spans three dates, their mean number is \(\lambda>0\), and each draws its own recovery U in \((0,1]\). Conditional on U its recoveries are independent. Put \(m_j=E U^j\). The unique common-probability fit on three dates has \(q_*=m_3/m_2\), full-span intensity \(\lambda m_2/q_*^2\) and a singleton intensity \(\lambda(m_1/q_*-m_2/q_*^2)\) at each date. The latter is nonnegative since \(m_1m_3\ge m_2^2\). Thus it passes **all** checks and creates spurious short spells whenever U varies. With four dates all spanned, (3) demands \(m_4m_2=m_3^2\), impossible for varying positive U. If only some spells span a particular triple, its ratio samples the corresponding recovery moments, weighted by their intensities.
* **Field variation alone.** There need be no common spell. Draw a cell intensity Z from the mean-one exponential distribution. Conditional on Z let the dates have **independent** singleton Poisson counts with mean \(tZ\) and perfect recovery. Then \(V(A)=1/(1+t|A|)\) and
  \[
   h_S=\int_0^\infty (1-e^{-tx})^{|S|}e^{-x}\,dx/x .
  \]
  This follows by differentiating the log integral with respect to t or by integrating \(1/(1+s)\). For three dates, the same moment argument, now for this positive measure, gives a compatible common-q model with full-span spells. The required moments are finite. At four dates strict Cauchy–Schwarz again violates (3). Comparing age estimates across physically different fields calls for replication within comparable strata or a specified heterogeneity model.
* **Censoring the record.** Following a cell only to first success retains just the prefix voids \(V([i])\) and their differences. An independent singleton model with \(q=1\), \(w_{ii}=B([i])-B([i-1])\) reproduces them. Retaining only whether three dates all yielded hits retains one probability P. For any \(0\le P<1\), independent singleton hits each of probability \(P^{1/3}\) work. The same caveat applies to a count of such confirmations across cells. These equivalences do not depend on the number of repeated cells.

**Another experimental design.** At one date use two channels A,B with the same eligibility set and independent recovery across channels and spells. If \(C_{ii}>0\), then \(q_A=h_{AB}/h_B\), \(q_B=h_{AB}/h_A\), and \(C_{ii}=h_Ah_B/h_{AB}\). Replications are still needed to learn the three bit probabilities. Equal detection performance is unnecessary. A shared veto, correlated propagation errors, selection on one channel, different beams or heterogeneous response can invalidate the ratios. With a valid common q one such paired date calibrates other dates under that assumption. Calendar spacing and paired channels carry different information.

## 6. Cost of reaching the identifiable regime

Take fixed w, finitely many dates, common recovery q tending to zero. Compare to the exact rival in §3 with fixed \(r>1\). Denote the two observable laws by P,Q. Write \(D^2=\sum_x(\sqrt{P_x}-\sqrt{Q_x})^2\) and \(\mathcal A=1-D^2/2\) for their affinity. For \(i<j<k\) set
\[
 a_{ijk}=C_{ii}C_{jj}C_{kk}
       +C_{ij}C_{kk}+C_{ik}C_{jj}+C_{jk}C_{ii}+C_{ik},\qquad
 b_{ijk}=a_{ijk}+(r-1)C_{ik}.
\]
Then
\[
 D^2=q^3\sum_{i<j<k}(\sqrt{a_{ijk}}-\sqrt{b_{ijk}})^2+O(q^4).    \tag{5}
\]
The coefficient is positive exactly when an interval spans at least three dates. Other terms in a describe chance superpositions. Treating every triple as due to a single emitter gives the wrong information cost.

**Proof.** Discard identically empty dates. For any positive set R the probability of exactly that word is analytic in q at zero. Its leading coefficient at degree \(|R|\) is the sum over partitions of R of the product of the C for each block's endpoints. This follows by conditioning on the counts \(N_i\) present, using \(1-(1-q)^{N_i}=qN_i+O(q^2N_i^2)\) for positives and \(1+O(qN_i)\) for negatives, and expanding \(E\prod_{i\in R}N_i\) by which dates use the same spell. Independent Poisson factorial moments give one intensity for each distinct spell. All required count moments exist. The coefficient is positive because the all-singletons partition contributes. For the rival, expressed in powers of the original q, each singleton and pair *block* keeps its coefficient, while larger blocks of size d get multiplier \(r^{d-2}\). This proves the expansions of exact triple words with respective leading terms \(q^3 a,q^3 b\). For zero, one and two positives the exact word probabilities differ by \(O(q^3)\), by equality of their marginals through order two and inclusion–exclusion over additional positives. Their squared-root differences squared are \(O(q^{6-|R|})\). Words with four or more positives have total probability \(O(q^4)\). This proves (5).

For n independent cells, \(\mathcal A_n=\mathcal A^n\), and for the total variation distance
\[
           1-\mathcal A_n\le {\rm TV}_n\le\sqrt{1-\mathcal A_n^2}.     \tag{6}
\]
The inequalities follow by comparing minima with geometric means and applying Cauchy–Schwarz to the difference of squares. Thus for a positive coefficient, \(nq^3\to0\) makes the rival indistinguishable, and \(nq^3\to\infty\) permits a consistent simple-hypothesis test. At \(nq^3\to\tau\in(0,\infty)\) the exact triple word counts converge jointly to independent Poisson variables of means \(\tau a\) or \(\tau b\), by their multinomial generating function. They also exhaust the limiting testing information. Larger words are absent with probability tending to one. Conditional on all triple and larger counts, the remaining observations have a normalized lower-order law. The difference of normalizers is \(O(q^3)\), so their n-fold squared Hellinger distance is \(O(nq^4)=o(1)\), uniformly in the counts. One can simulate these residual words under P in both experiments and shuffle. Convergence of the finite vector of counts is in total variation by convergence of its point masses to a probability law. This gives a limiting **testing experiment**, not a uniform estimation rate for all possible w.

For two independent simultaneous channels at an active mean c with common q compare \((c,q)\) to \((c/r,rq)\). Singles are unchanged. The same argument gives the coefficient \((\sqrt{c^2+c}-\sqrt{c^2+rc})^2\) at order \(q^2\), from the only double word. This comparison credits an extra measurement per paired date and assumes shared eligibility. The alternative matches fewer margins because there is no calendar turnover between the channels.

### Too little or too much activity

Take exactly three visits with \(C_{13}>0\), fix \(q\in(0,1/r]\) and multiply all intensities in both matched models by L. Write \(v=B(\{1,2,3\})>0\) in the unscaled first model. At small L all eight differences have magnitude
\(e^{-Lv}(1-e^{-L(r-1)q^3 C_{13}})\) by inclusion–exclusion, since lower marginals agree. Each nonempty word has probability \(O(L)\), so \(D^2\) has order L. At large L the same differences mean the **empty** word contributes \(\sim e^{-Lv}\) to \(D^2\). Every other P-word has probability asymptotic to the void probability on its zero positions, with strictly smaller exponent. Indeed any missing constraint can be violated by a spanning spell hitting that date only, since \(q<1\). Their squared-root contributions are \(o(e^{-Lv})\) by dividing the squared difference by the P probability. Thus \(D^2\sim e^{-Lv}\). A survey where almost every bit is positive can be even less informative than one with very few positives.

## 7. Estimation from replicated three-date records

Write \(A,D\) for nonempty subsets of three dates and \(J_{AD}=V(A\cup D)/(V(A)V(D))-1\). The empirical log voids have per-cell asymptotic covariance J by differentiating \(-\log\) on the vector of estimated zero probabilities. Define row vectors \(t_A=(-1)^{|A|+1}\) and \(u_A=t_A{\bf1}_{A\subseteq\{1,3\}}\). For a positive spanning intensity the variance of \(\sqrt n(\widehat q-q)\) converges in the delta-method sense to
\[
                   \sigma_q^2=(t-q u)J(t-q u)^T/h_{13}^2.        \tag{7}
\]
Here and below the delta method gives the variance of a *limiting normal law*, without any assumption that unclipped ratio estimates have convergent finite-n moments. Missing logarithms or a zero denominator need explicit treatment. At fixed interior w and q this is locally a saturated model. If some intensities vanish, empirical inverse intensities can be negative with nonvanishing probability even as their absolute errors vanish.

For small q at fixed w, (7) is \(\sim a_{123}/(q C_{13}^2)\). To see this, the unnormalized influence of a word with positive set R is \(-\sum_A(t_A-qu_A)({\bf1}_{A\cap R=\varnothing}/V(A)-1)\). Its value for the triple tends to 1. For a word with k positives, the t term is \(O(q^{3-k})\), and the q u term \(O(q^{1+2-|R\cap\{1,3\}|})\), by alternating over the missed positions. In detail, include the empty set in the sum. Expand \(1/V(A)=\exp B(A)\) at q=0. Every degree-j term is a sum of indicators of inclusion of subsets of size at most j in A, since each block in \(B(A)\) has this property. Alternation over the free positions kills those coefficients below their number. Thus lower words contribute only \(O(q^4)\) to the second moment before division by \(h_{13}^2\). This accounts for the relative-precision cost on the same scale as (5). It does not justify normal intervals when few triple words have been observed.

An analogous gradient for the survival ratio \(s=C_{13}/C_{11}=h_{13}^2/(h_{123}h_1)\) is \(s(2u/h_{13}-t/h_{123}-e_1/h_1)\) where \(e_1\) picks the first singleton. This ratio follows the expected intensity of those present on the **first** visit that remain eligible through the last. It differs from the survival probability of new starts over that interval whenever age selection matters.

## 8. A confidence set using the rare positive words

A naive simultaneous box for the seven log voids can waste the common fluctuation that cancels in their alternating sum. Use the following different coordinates. Let \(a,b,c,d,e,f,g\) be **inclusive** hit probabilities on \(1,2,3,12,13,23,123\) respectively. Set \(X=1-a,\ Y=1-b,\ Z=1-c,\ D=d-ab,\ E=e-ac,\ F=f-bc\) and \(U=1-a-b-c+d+e+f-g\), the full silence probability. Define
\[
 \kappa=g-af-be-cd+2abc,\qquad
 R=\kappa+DE/X+DF/Y+EF/Z+DEF/(XYZ).
\]
Then
\[
 h_{13}=\log(1+E/(XZ)),\quad
 h_{123}=\log(1+R/U),\quad h_1=-\log X .
\]
Indeed the two-date voids are \(XY+D,XZ+E,YZ+F\), and the full void is \(XYZ+ZD+YE+XF-\kappa\). Multiply the former three, divide by XYZ, and subtract the latter. Under the model U is positive and D,E,F,R are nonnegative.

Form simultaneous marginal Clopper–Pearson intervals for the seven probabilities by splitting total error \(\alpha\) equally. The counts are dependent. Each individual count is binomial across cells, so the union bound still gives coverage at least \(1-\alpha\). Equivalently invert each pair of binomial tails at \(\alpha/14\), including the boundary endpoints. Evaluate the expressions above by interval arithmetic with positive factors, intersecting with the necessary nonnegativity constraints. Negative terms use opposite endpoints. If a denominator can vanish allow an infinite upper ratio. If the box is incompatible with a necessary condition we may reject it. Intersect ranges for
\[
               q=h_{123}/h_{13},\qquad
               s=h_{13}^2/(h_{123}h_1)
\]
with \([0,1]\). Provided \(C_{13}>0\), **both** parameters are then covered with probability at least \(1-\alpha\). Discarding dependence between the bounds can make them conservative. If a positive spanning intensity is not assumed, the data may support only partial identification. The computational version uses floating beta quantiles and ordinary double operations, with no directed rounding claim.

For fixed w with \(C_{13}>0\), as \(q\to0,\ nq^3\to\infty\) these boxes have relative diameters \(O_p((nq^3)^{-1/2})\) for q and s. For each inclusive hit probability p of order \(q^j\), its binomial interval endpoints differ from p by \(O_p(\sqrt{p/n})\). This follows from Chebyshev applied to the count and to the candidate binomial tails being inverted. Specifically any retained parameter y has \(|y-\widehat p|\le\sqrt{14 y(1-y)/(\alpha n)}\), which gives the bound since \(np\to\infty\). Interval arithmetic for \(D,E,F\) gives errors of order \(O_p(q/\sqrt n)\), and for \(\kappa\) and R the errors are \(O_p(\sqrt{q^3/n})\), because each product there has total weight at least three in q. X,Y,Z,U all approach one. The denominators \(h_{13},h_1,h_{123}\) are of orders \(q^2,q,q^3\) with positive coefficients. This proves the claim, taking an empty set to have diameter zero. In contrast the uncombined log voids fluctuate on the larger scale \(\sqrt{q/n}\). The benefit here is preserving the small scale after cancellation even in an outer confidence bound.
