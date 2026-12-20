# The lifetime seen by a typical launch and by a random occupied time

[Model and balanced solution](conventions.md) · [Pilot and question](../../research/design/F-lifetimes.md) · [Integer certificate](../../experiments/convention_bound.py)

Consider a single law with capacity K and parameters
\[
 d=2,\quad p=19/20,\quad x=13/20,\quad R=4/5,\quad
 \gamma=19/20,\quad \lambda=3/5,\quad \mu=3/1000 .
\]
All K sites start active, facing fresh **random** marks with independent fair writing and reading signs. No further seeding. Write \(N_t\) for the number after t renewals, \(\tau=\min\{t:N_t=0\}\), and \(\rho\) for the dilute Perron root in (3) and its preceding definition in the [model](conventions.md). A single parameter set and a single unbiased launch law are used throughout.

**Theorem.** As K grows,
\[
 \frac{\tau}{\log K}\ \longrightarrow\ \frac{1}{|\log\rho|}
 \quad\text{in probability},\qquad
 \liminf_{K\to\infty}\frac{\log E\tau}{K}
 \ \ge\ 4\cdot10^{-8}-2\cdot10^{-12}>0 .
 \tag{1}
\]
Yet \(E\tau\le400^K\). Every fixed interior quantile of lifetime is asymptotic to \(\log K/|\log\rho|\), about \(506\log K\). By contrast, a sample drawn uniformly over **active rounds** of iid repeated launches assigns probability tending to one to histories of length above \(e^{cK}\), for any \(0<c<4\cdot10^{-8}-2\cdot10^{-12}\). Sampling active site-rounds gives the same conclusion. These statements concern the limit of the sampling distribution across launches first, then large K. They do not require sampling from an absorbing chain at stationarity. The rate bound is deliberately loose. No evidence that these asymptotic time scales are physically available is implied.

## Typical launches

In the symmetric trajectory, \(a=0.836,\ b=0.342,\ h=0.42579,\ j=0.136971,\ v=0.994\). Direct rational substitution into the **squared** critical formula shows \(.6073<\lambda_*<.6074\). Thus \(0<\rho<1\). The fluid density is positive at every fixed finite time and decays geometrically. Fixed-horizon concentration brings a typical system down to an arbitrarily small positive fraction of capacity. To justify the diverging time in (1), we need uniform control once sparse.

Let \(G\) be the mean matrix, rows indexed by initial type, for the branching process in which pooled tickets always find randomized marks and are never truncated. Its root is \(\rho\) as shown in the [binary reduction](conventions.md). Assign to each type i a positive weight \(b_i\) from \(G b=\rho b\), scaled so \(1\le b_i\le B\) for a constant B. Write \(Z\) for total weight in the actual population. The following estimates hold for **every** composition when \(0<N\le\delta K\). Take \(\delta<1/3\), so no ticket can be refused.

1. Couple the next round to the branching process, retaining the same tickets, reservations and copy changes. Before allowing nonblank pooled destinations the total \(Z'_0\) is a sum of N independent terms in \([0,2B]\), with expectation \(\rho Z\).
2. The number J of pooled tickets actually finding nonblanks is conditionally hypergeometric. Given tickets and reservations there are at most \(2N\) pooled draws, at least \(K-N\) available sites and at most N nonblank sites. Hence \(E[J\mid\text{tickets, reservations}]\le 2N\delta/(1-\delta)\). The actual weight satisfies \(|Z'-Z'_0|\le BJ\).
3. Given any \(0<\epsilon<\min(\rho,1-\rho)\), choose \(\delta\) small enough that \(2B\delta/(1-\delta)<\epsilon/4\). Then \(E[Z'\mid\text{state}]\le(\rho+\epsilon)Z\). Hoeffding bounds on the independent sum and the conditional hypergeometric draw also give
\[
 P(|Z'-\rho Z|>\epsilon Z\mid\text{state})\le C e^{-cN}.
 \tag{2}
\]
The constants in (2) can depend on \(\epsilon\). The two deviations need not be independent.

Fix this \(\delta\), and then choose a **fixed** fluid time \(t_0\) with \(0<n(t_0)<\delta/(4B)\). With probability tending to one the weight there is between \(b_0 K\) and \(\delta K/2\) for some \(b_0>0\). Stop if \(Z\) reaches \(\delta K\) again. Before the stop \(N\le Z<\delta K\). On a horizon of \(O(\log K)\) steps an upward crossing would require a step from at least \(\delta K/(2B)\) individuals, since at most two tickets per individual are possible. Its probability is exponentially small by (2) and a union bound. Weight killed on stopping has mean after t further rounds at most \((\rho+\epsilon)^t BK\). Since survival requires weight at least one, this proves the upper tail bound at \(t=(1+\eta)\log K/|\log(\rho+\epsilon)|\), for any \(\eta>0\), with times rounded up.

For the lower tail, as long as every step stays within (2)'s tolerance, weight stays below the stopping level and above \(b_0 K(\rho-\epsilon)^t\). Until \(t=(1-\eta)\log K/|\log(\rho-\epsilon)|\), rounded down, this is at least \(b_0 K^\eta\). Apply (2) successively with \(N\ge Z/B\) until the first error. The probability of any such error tends to zero. Sending \(\epsilon,\eta\) to zero proves the first part of (1). There is no exchange of a fixed-horizon fluid approximation and the extinction limit.

## A long-lived region at full capacity

Use offsets 0 and 1 for positive and negative signs, respectively. Within full states with **no blanks**, define a box by requiring the following upper bounds on fractions, in the order (writer, reader, last writer). The remainder is in 000.

| State | 001 | 010 | 011 | 100 | 101 | 110 | 111 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Bound | .0292 | .0133 | .0023 | .0137 | .0144 | .0086 | .0111 |

For any linear quantity \(d\cdot z\) in this box the upper value is
\(d_{000}+\sum_{i\ne000}(d_i-d_{000})_+ b_i^*\)
with the displayed bounds \(b_i^*\). The lower value follows by negation. Their sum as bounds on the seven fractions is below .1, so no further simplex restriction is needed. Use bars for upper values and underlines for lower ones. In the notation of (1) in [the census map](conventions.md), the following are rational checks:
\[
 \underline{H+S}=1.133198,\quad \underline S=.588380201,\qquad
 \overline B_{ijk}+\min(1,\overline P_{ij}/\underline S)\,\overline V_k
  < b_{ijk}^*-.0019\qquad(ijk\ne000). \tag{3}
\]
See [exact fractions](../../results/conventions/inward.csv). The map therefore returns to the interior in the seven error coordinates. This is a robust neighborhood. It does not require the absence of setting changes.

Preassign the copy outcomes to viable tickets. Let \(e=.0003\). With probability at least \(1-C\exp(-Ke^2/2)\), the realized H, S, B, P and V fractions are each within e of their deterministic expectations. Each is a sum across K independent operations divided by K, with range at most two before division. By (3) the realized system still has strictly more tickets than places, and the pooled size is positive. For a fixed target class, the pooled fraction computed from these realized totals differs from \(P_{ij}V_k/S\) by at most \(3e\). Indeed both the realized and expected ratios of P to S and V to S are at most one. First vary P and S holding the realized V fixed, then vary V. A conditional hypergeometric deviation exceeding e in any assigned cell has probability at most \(C'\exp(-2Ke^2)\) since at most K slots are drawn per class. Add at most e for reserved copies. The total error \(5e=.0015\) is below the slack. All sites have a mark because all were active. The probability of leaving this region in **one** round is uniformly bounded by
\[
 C'' e^{-4.5\cdot10^{-8}K}.
\]
Consequently from any census in the box the process stays fully active, with probability tending to one, for at least \(\lfloor e^{4\cdot10^{-8}K}\rfloor\) further renewals. This union bound does not posit independence across renewals.

## Reaching the box from the stated launch distribution

A **witness**, identified in the [pilot](../../research/design/F-lifetimes.md), uses a product initial frequency vector u with mean \(10^{-6}\) for *each* sign. All old marks are blank. The initial mass in state \(wr*\) is
\[
 u_{wr}=(1+(-1)^w 10^{-6})(1+(-1)^r 10^{-6})/4.
\]
The first 600 deterministic steps from u can be checked with only integer arithmetic.

1. For each of twelve states, enumerate the attempt number and its binomial delivery law. Compute coefficients for the reserved children, pooled children and available destinations, using exact rational probabilities. Use the least common multiple of the denominators for integer coefficients.
2. Initialize exact endpoints for each of the twelve fractions at scale \(10^{512}\). At each step compute lower and upper linear sums from these endpoints. If already full, the blank fraction among all free sites per unit capacity is zero, otherwise bound it by one minus total activity. The two cases of the denominator in (1) of the census map are distinguished by the total viable ticket bounds lying strictly on one side of one.
3. For each cell take the lower home mass plus the product of the two lower numerator endpoints divided by the upper denominator, rounding the result down to the stated scale. Reverse endpoints and round up for the upper bound. Mark the next census full exactly when the lower viable total exceeds one. Repeat the checks including the step-600 state.

The [certificate](../../results/conventions/certificate.csv) reports outward decimals at each step. Run the [integer verifier](../../experiments/convention_bound.py) to regenerate the proof with full internal precision. All tests are strict except containment identities. The minimum density through 600 is attained at step 467 and lies in \((.183917,.183918)\). Full occupancy resumes at 580. By step 600 every upper bound other than 000 on the eight nonblank cells is strictly inside the box, no blanks are present and the previous step is strictly oversupplied.

For each K choose integer founder counts with proportions within \(O(1/K)\) of u, summing to K. Under the original unbiased iid law the probability of this count event is
\(\exp[-K D(u\|\mathrm{unif}_4)+o(K)]\)
by Stirling's formula. The divergence is twice the binary divergence, hence at most \(2\cdot10^{-12}\) by \(\ln x\le x-1\). Conditional on these counts, the fixed-horizon concentration result ensures entry into the box with probability tending to one. Exact occupancy at step 600 and absence of blanks follow from strict surplus at both preceding assignments. This is an **asymptotic** consequence of strict deterministic inequalities. It does not require the finite system to remain within \(10^{-439}\) of the path.

Combining the launch cost, the fixed-horizon passage and the box exit bound proves (1). Conversely every active round ends all activity with conditional probability at least \((1/20)^{2K}\), giving the stated upper bound. Finally, under sampling proportional to lifetime, the probability of a length no greater than M is \(E[\tau\mathbf 1_{\tau\le M}]/E\tau\le M/E\tau\). For site-rounds it is bounded by \(KM/E\tau\), since an active round contains between one and K operations. Set \(M=e^{cK}\) to obtain the last claim. A long history is not necessarily one that reached the specific box exhibited here. There is no claim of uniqueness of the mechanism.

## Interpretation and limits

All claims use the same launch law, not a predeclared split into two kinds of world. The rare event was chosen to make a proof work. It need not be the most likely route to long duration. The constants give no useful crossover estimate at moderate K. A histogram of censored finite runs cannot confirm the asymptotic mean. Conversely (1) cannot predict the ranking of two finite capacities at an accessible time. Conditional observation of an active process, uniform sampling of launches, and selection of histories by a terminal event are distinct designs. The independent mark supplies, the one-unit external input, occupancy-dependent mixing and the restricted set of compatible offsets are all material assumptions.
