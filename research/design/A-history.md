# A · What can completed histories identify?

Dated before implementing the network simulator or examining its trajectories. Mathematical and numerical experiment. No observed extraterrestrial histories and no population prior.

## Competing accounts

S. A finite continuous-time process with a common start, alternate routes to a marked event, losses and terminal failure. A chronology is sampled only if it first reaches the mark before failure and any time cutoff. A path includes all intermediate states and waiting times, not only milestone ages.

R. Use a family of positive harmonic functions to alter **within-process** transition rates, leaving total exit rates unchanged. The odds of the two eventual outcomes change. The chronological sample is otherwise acquired identically. This is a standard Doob transform applied to retrospective sampling.

A second comparison pairs a rare equal-rate sequence, conditioned on completion, with ordered uniform opportunity times. This is deliberately **not** an exact match for finite rates. It tests the distinction between exact and practical indistinguishability.

## Predictions and attempted falsification

- A1. Conditional path laws in S and R coincide exactly for each fixed common start, even with a deadline. Compute cumulative first-passage probabilities and restricted means by matrix exponentiation and integrate directly as a cross-check. Log likelihood ratios on raw complete paths must telescope to a constant within floating-point error. Verify on success and failure. Report how common eventual and deadline-limited success actually are.
- A2. Conditional Monte Carlo must agree with exact probabilities and conditional means at the scale of sampling uncertainty. Validate with independently generated unselected runs, including failures. Use at least 50,000 unconditional worlds per scenario and at least 10,000 conditioned samples when comparing first-passage CDFs. Include path counts by route. Set fixed randomness and no tuning to make differences disappear. Large discrepancies trigger investigation, not deletion.
- A3. Deliberately remove assumptions. A uniform scaling of all event rates, preserving eventual success, should change timing. A fixed mixture of two initial states with different reach probabilities will generally be reweighted differently under conditioning. Independently sampled worlds with calibrated observations should distinguish the family. Unknown structural invisibility may erase this gain. Demonstrate at least one failure of each proposed remedy and specify what would be learned with known detection.
- A4. Equal-rate rare steps approach uniform order statistics as rate × lifetime tends to zero. Compute information distance and a bound on discrimination, including well-separated examples. Check the common reading of equal expected spacing against the dispersion of individual histories. Do not treat agreement with a limit as evidence of its relevance to Earth.
- A5. No inferred order of cognitive or social transitions is warranted unless it can be separated from the definition of the mark. Compare alternative marks and avoid counting a failed state as a censored successful event.

## Analysis choices

Model time is dimensionless unless explicitly stated. Use deterministic calculations before simulation. Report raw denominators. A fixed master seed and named independent streams will be stored with the example. Use exact identities and negative controls, not acceptance of a null by a nonsignificant test. Report residuals from identities and Monte Carlo errors independently of model uncertainty. Test boundary cases including unreachable states, terminal starts and malformed generators. Record any change or failed check in the journal.

Numerical details and rate values are design choices documented in code and configurations. No post-hoc fitting to one world. This file dates the questions and predictions, not a blinded or registered study.

## Extension A6 · uniform external closure (06:26 UTC)

Added after the pilot example. The first family changes the closure hazard by state. This may be inappropriate for an independently observed external cause. Construct a second family that keeps the closure rate **state-independent** within each model but varies its common value d. Start from the successful process K. If its time to hit is τ, a proposed inverse is obtained by weighting paths by exp(dτ) and restoring random exponential closure at rate d. Predict eventual success 1/E[exp(dτ)] in the absence of other permanent losses. Derive when this exists, when it identifies a unique model, and what a finite observation horizon or an unobserved permanently failing subpopulation does to it.

The baseline conditioned subgenerator was inspected at design time. Its slowest decay rate appears near 0.1226, putting d=0.08 above half that rate. Therefore the naive inverse estimator should have a finite mean for its denominator but infinite variance in this example. Examine convergence and compare a light-tail case, the default and a near-boundary case. The inverse itself is bounded, so do not attribute infinite variance to the bounded estimator. Use at least 500 independent repeated datasets per sample size and report quantiles and bias. Test one intentionally censored analysis and one alternative with additional model structure. No implication that any external hazard is in fact known.
