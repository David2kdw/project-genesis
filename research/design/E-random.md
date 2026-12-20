# E2c · Is auxiliary randomization necessary?

The E2b finite implementation uses an auxiliary lottery only at full stock. This raises a sharper engineering question. Could the simple two-setting quench itself implement the optimum by following a different sequence of stores?

Work with the same binary controls and all costs paid. Let \(a\) be the first contact stock of the concave envelope. Restrict to a deterministic response factor for each observed innovation, chosen by a possibly history-dependent controller. Randomizing over such admissible response pairs before the innovation adds no optimal value. Test the following sufficient conditions derived from marginal tie intervals, before evaluating any new grids.

* For \(n>k\), if \(K_{k+1}-K_k\ge a-1\), every stock from contact to full should allow deterministic continuation using only stocks in \([a,A]\cup\{1\}\). Only segment \(j=k\) can fall in a contact gap. Moving the higher payoff across its complete interval should bridge it.
* When \(n=k\) and \(1<(\lambda-1)A<a\), the optimal full action should have a strict immediate gap from every deterministic action even if future lotteries become available. Find its size analytically. Check similarly when \(n=0\).
* For \(n>k\) where the sufficient condition fails, do not interpret failure as a proof that an auxiliary is needed from full. Compare the lower distinct endpoint rule, identical controller with a finite menu of conditional lottery probabilities, and other admissible deterministic bounds if possible. Verify on the already declared total-capacity grid and points inside its smallest intervals. Derive size scaling for any finite-alphabet approximation, reporting whether an increase in the capacity demands an increase in the auxiliary alphabet merely to maintain a fixed fraction of lifetime.

This is about attainable work lotteries conditional on the same two innovations. The physical role of a large equilibrium auxiliary is distinct from choosing among deterministic controls at random before the current innovation.
