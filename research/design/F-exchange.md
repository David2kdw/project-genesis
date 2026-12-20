# F5c · Separating initial memory from regenerated imbalance

At 16:04 UTC on 20 Dec 2026. [F5a](F-time.md) is now scored. At .003 with \(K=2^{26}\) the excesses over the large-K scalar prediction are 3.04 (common sign) and .51 (fair settings), and the odd gap times \(\sqrt K\) is about .71. The new theory and comparisons against those draws must be treated as retrospective. For new samples use a separate stream, closed design and prediction table before looking at finite draws.

The [joint limit](../../docs/theory/joint-limit.md) suggests two sources of excess lifetime even without new behavior by agents. One is an imbalance decaying on the inverse exchange time. The other is imbalance generated repeatedly by conditional sampling. At high exchange \(\eta\) in the two-type SDE I obtain the candidate corrections
\[
 \eta(E T-u_\mathrm{balanced})\ \longrightarrow\
 \begin{cases}
 2\alpha\log 2 + \Delta,&\text{common launch},\\
 2\alpha\log 2,&\text{fair launch}.
 \end{cases}
\]
Here \(\Delta\) is the [deterministic delay](../../docs/theory/slow.md) for independent offers. Attempt a proof by applying the balanced one-type Poisson potential to the unbalanced total and integrating the squared imbalance against its derivative. Test with an independent numerical solver. Separate the **SDE's** approximation error at finite exchange from the finite census error and simulation error. Do not treat a first-order correction as a valid formula at vanishing exchange.

New finite conditions should vary \(\mu K^{1/4}\) at fixed target, rather than fixing \(\mu\). Report common, fair and sparse prepared starts, direct survival, concentration of the observed sign, and lifetime integrated across all paths. Challenge the raw two-type limit against the one-type law and a simple finite-coefficient substitution. Numerical design and sample sizes to follow after auditing computational cost.
