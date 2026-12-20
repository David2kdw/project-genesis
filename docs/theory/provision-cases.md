# Reciprocal rescue and failure of the converse

[Model and comparison theorem](provision.md) · [Integer verifier](../../experiments/provision_proof.py) · [Margins](../../results/provision/certificate.csv)

Use the one-visit, eight-symbol example. Both initial layers have the same proportions and density. The results concern the deterministic model. The finite populations can by chance depart far from these trajectories and eventually go extinct. The examples were selected by analysis and numerical exploration, including a grid search for conflict. They establish possibilities and do not sample possible civilizations.

## Bounds used throughout

At constant useful fraction h the deterministic map is \(n'=1-\exp[-n(a+bmh)]\). The cost \(\phi(v)=-\log(1-v)/v\) exceeds \(a+b h v\) throughout \(0<v<1\) for \(h\le.92\). A lower bound is the tangent at .256 to the power series of \(\phi\) truncated after degree 16. It is above the required line at both endpoints. Thus constant filters in this range lead to collapse by H1. Taking h at least .93 and starting both layers at or above .25 instead keeps them above .25, by a strict inward inequality there. At full access any two successive layers at most .13 suffice for collapse: \(\phi(v)-a-bv\) is positive up to that value by the derivative bound \(1/[2(1-v)^2]\) for \(\phi'\) and the strict inequality at .13. Analogous comparisons at .11 and .44 give the four-origin example.

## One filter can rescue a majority

Use two compatible origins with shares .94 and .06, density .32 at both dates. Keep only marks from the same origin. The shuffle supplies a fraction \(.94^2+.06^2=.8872\) in the deterministic limit and fails. The direct rule sustains density at least .30. Indeed consider the box where the two latest first-origin fractions are at least .30 and the two second-origin fractions are at most .02. For own-only access the first-origin output is increasing in its viable load and decreasing in the other load. To see this write it as the product of total coverage and its own load fraction for the increasing direction, and use decreasing acceptance for the other. The lower corner for the first label and upper corner for the second give a first-origin fraction above .30090. The other per-capita factor is at most \(a+.02b<1\). The starting pair lies inside this invariant box. The minority tends to zero.

## A different filter can rescue diversity

Use 20 compatible origins with one share .25 and 19 equal shares totaling .75, density .35. Keep only marks from a **different** origin. The shuffle supplies fraction \(1-.25^2-.75^2/19<.908\), which fails. The original assignment meanwhile moves the larger share down toward the others. By symmetry there are two masses to follow, and the effective access matrix on those two masses is
\[
                   \begin{pmatrix}0&1\\1&18/19\end{pmatrix}.
\]
At date 20 both recent densities exceed .337. The original 20-label effective exposure \(e_{20}\) and potential \(G_{20}\) of (2) exceed .94. For the potential the 1-norm change in all shares is twice the absolute change in the first share. Applying the forward bound with h = .93 keeps activity above .25 forever. The proportions converge to equal division on all 20 labels by the comparison theorem. This conclusion holds in a neighborhood of the given preparation, since the lower comparisons at date 20 are strict and finite iteration is continuous. The preceding majority rescue and this diversity rescue have different access policies and starting states.

Shuffling can make the difference between persistence and collapse in either example even though the first-step aggregate observations have precisely the same law under both interventions at any finite K given a common starting state. The different future supply is produced by a change in the assignment of the same initial opportunities.

## Access to incompatible marks can be harmful

Now give each of two labels a distinct aligned reading and writing offset, and use shares .66 and .34 at density .30. Allowing all readings gives diagonal coefficient 1 and off-diagonal coefficient −1/7 in (1). The first density falls to about .277, compared with .281 with only own marks. Yet at dates 59 and 60 both total densities are below .127 and convergence to zero follows even by comparison to fully compatible operation. With only own marks the initial density also declines. At dates 199 and 200 the first origin exceeds .18 while the other is below .001. The same invariant-box argument as above now works with lower corner .15 and upper corner .001. Thus one rule preserves activity, the other extinguishes it. A sufficiently short observation could misclassify both as heading toward extinction. This case uses different offsets, so the within-reader shuffle has no effect on these two monomorphic label classes.

## An arbitrarily small failure of reciprocity can reverse the comparison

Let h be the interior critical visibility from H1, with tangent density \(n_c\). For any sufficiently small positive ε set
\[
 B=\begin{pmatrix}
    h-\epsilon&h+2\epsilon\\
    h-2\epsilon&h+\epsilon
    \end{pmatrix}.
\]
These are transmission probabilities for mutually compatible labels. At equal starting compositions on both dates with a fraction 1/4 in the first label, \(e_0=h+\epsilon/2\). At initial densities \(n_c\) the shuffle therefore grows and persists. With the original assignment the first row has a strict advantage ε for **every** previous composition. If the system does not tend to zero its density is bounded below as in the symmetric proof. Hence the ratio of the first to second share increases by a factor bounded above one at every late step. The first label takes over, so e converges to \(h-\epsilon\). The density is then eventually bounded above by a scalar model with constant coefficient \(h-\epsilon/2\), forcing extinction, a contradiction.

All entries can be arbitrarily close to the same number. This is a counterexample to omitting the symmetry hypothesis uniformly near the threshold. It does **not** say that arbitrarily small perturbations can destroy persistence a fixed distance from every threshold. For the numerical example in the certificate take .92 in place of h, ε = .03 and density .25. The starting effective fraction is .935, the eventual single-label fraction .89. Using the .93 and .92 bounds gives the same reversal.

## Numerical certificates

Run `python -m experiments.provision_proof` to reproduce the 28 strictly positive comparison margins. All inputs are specified as fractions. Endpoint arithmetic uses integer multiples of \(10^{-170}\) rounded outward. For the coverage function evaluate positive terms of the exponential series by interval recurrence at each endpoint. At load at most two the even partial sum of \(1-e^{-z}\) through 180 is a lower bound and the odd sum through 181 an upper bound. Use monotonicity to combine the two evaluations. The reported margins are the enclosing endpoints on a coarser mesh \(10^{-14}\). An earlier choice .2566 for the tangent gave a **negative** lower margin at zero, so that line could not prove the claim. Moving it to .256 supplies both strict inequalities without changing any dynamic parameters.
