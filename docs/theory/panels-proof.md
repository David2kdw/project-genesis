# Local likelihood calculation for short replicated histories

[Statements, notation and statistical argument](panels.md). All dimensions, the operation and the number of dates are fixed. This is a proposed derivation. It uses small differences of nearly identical probabilities. In particular, a one-term central limit theorem on its own would miss the first two rows of (3) in the statements.

## 1. Labels in a one-date generating function

Write \(v_i=e_i-\mathbf1/k\) for the centered label basis vectors and \(M_j=k^{-1}\sum_i v_i^{\otimes j}\). Inner products of v's are the entries of the contrast projection \(P\). Thus \(M_2=P/k\), \(\|M_2\|^2=m_2\), \(\|M_3\|^2=M\). For a list of labels of length A denote by \(R_j\) the mean tensor product of j entries v in an **ordered sample without replacement**. Use \(R_j(A)\) when the labels are balanced, and \(R_j(\mathcal X)\) for a general list. Write \((x)_j\) for the falling factorial. When balanced,
\[
 R_1(A)=0,\quad R_2(A)=-M_2/(A-1),\quad
 R_3(A)=2M_3/[(A-1)(A-2)],\qquad R_j(A)=O(A^{-\lceil j/2\rceil}).
                                                                    \tag{4}
\]
Inclusion-exclusion of coincidences in an unrestricted tuple gives the formulas. Every singleton block sums to zero, so at most \(\lfloor j/2\rfloor\) free sums remain. More generally, with at most d of the j entries weighted by functions of their labels, the bound is \(O(A^{-\lceil(j-d)/2\rceil})\) for fixed bounded functions. This follows by allowing singleton blocks only among the d weighted entries. Bounds on tensors are in fixed dimension.

In this section A is the number of current users in list \(\mathcal X\), B the number of balanced old marks, both of order K. Let D(z) be the difference of the viable-ticket probability generating polynomials at a visible mark and at a blank. Then \(D(1)=0,\ D'(1)=b,\ D''(1)=b_2\). The neutral generating function of the sum is \(F_0(K,A,B;z)\), independent of the label list. At a current user i covering mark j the *additional* polynomial under δ is \(\delta\langle v_i,v_j\rangle D(z)\). Expand the product over positions where the additional term is used. After choosing l such current positions and matching all l to old marks, the untouched factors have the neutral law on the remaining sites. Hence the generating function at δ is exactly
\[
 \sum_{l=0}^{\min(A,B)} \frac{(A)_l(B)_l}{l!(K)_l}\ \delta^l
    \langle R_l(\mathcal X), R_l(B)\rangle D(z)^l
    F_0(K-l,A-l,B-l;z).                                         \tag{5}
\]
The zeroth tensor is one. This identity makes no assumption of independent old assignments.

### Use of moments in the local probabilities

The finite lattice expansion [(11) of the H2 proof](audience-proof.md) applies through arbitrary fixed order to ticket totals and the joint ticket vector, with old counts conditioned at their mean. Use independent label counts as coordinates, or use the total and the first k−1. The result is a Gaussian times polynomials in standardized centered coordinates, plus a remainder of the next order times a power of \(\log K\) **relative to the leading Gaussian** on central regions. Take the absolute expansion through sufficiently many further orders before dividing. All expansions used below can be taken at the actual aggregate fractions before rounding toward the limiting N. Replacing constants in a leading term by limiting values costs \(O(K^{-1/2}\operatorname{polylog}K)\) relatively to its scale. One can expand the lower-order polynomials in nearby proportions as well, since the coefficients are smooth.

The same assertion holds for the probability of a total weighted by any fixed polynomial in standardized label counts. To see this integrate the other label coordinates in the joint expansion. The tails are negligible by concentration. For the Gaussian polynomial terms the infinite lattice sum times the mesh volume differs from the integral by less than any inverse power uniformly in translations. This follows by periodizing the smooth functions and summing the Fourier coefficients at nonzero multiples of the inverse mesh, integrating by parts to sufficiently high fixed order. The same reasoning applies to moments of ticket totals. Thus through each fixed order the polynomials in a one-coordinate local expansion can be identified by sufficiently many standardized moments. Equivalently compare the Taylor coefficients at zero of the centered generating function with \(z=\exp(t/\sqrt K)\). Equality of coefficients of every fixed degree through an order identifies the Gaussian polynomial through that order by nonsingularity of the Gaussian moment matrix. Uniform estimates on each fixed coefficient suffice, even when the parameter values vary with K.

In (5) each fixed Taylor coefficient involves **only finitely many** l, since \(D(\exp(t/\sqrt K))=bt/\sqrt K+O(K^{-1})\). After centering by the neutral mean and scaling, for fixed l the remaining neutral factor has leading generating function \(\exp(V t^2/2)\) with coefficientwise error \(O(K^{-1/2}\operatorname{polylog}K)\), in the central region of aggregate states. Its unscaled mean differs by \(O(1)\) from the original center. Consequently a factor \(t^j\) times this leading Gaussian corresponds in local probabilities to \(V^{-j/2} h_j(X)\) times the leading Gaussian for the standardized residual X. No tail truncation of the random generating polynomial at K-dependent order is needed.

## 2. The first observation

Use balance on both sides. The l = 1 term vanishes. At l = 2 and 3 the differences in the factorial moments, comparing δ with zero for order two and +δ with −δ for order three, are respectively
\[
   \frac{\delta^2 b^2 m_2 AB}{(K)_2},\qquad
   \frac{8\delta^3 b^3 M AB}{(K)_3}.                            \tag{6}
\]
These also give the differences in variance and centered third moment for the indicated pairs because the lower moments match in each comparison. For higher l the standardized generating terms are \(O(K^{l/2-2\lceil l/2\rceil})\) by (4). Even l cancel in the sign contrast. It follows from (5) and the polynomial argument that the leading terms on the first date are exactly those in (3), using \(B_0\) and \(H_0\). The sign comparison involves a relative difference of order \(K^{-5/2}\). The next terms at orders \(K^{-3/2}\) and \(K^{-3}\), respectively, suffice for the errors stated there.

## 3. Pair and triple moments conditional on the first observations

For the second date write \(Z\) for the first viable total, S for the first count seated. Let \(\mathcal P\) be the list of first viable ticket labels, one entry per ticket. Given Z and S, every ordered sample of l distinct seated labels is distributed as l drawn without replacement from \(\mathcal P\) conditional on Z, by symmetry of seating. We use central Z and S, so that \(S\ge l\) for every fixed l eventually. Thus in the second use of (5) take \(A_{\rm new}=S,\ B_{\rm new}=A\), and replace the tensor of the current list by
\[
                    E_\delta[R_l(\mathcal P)\mid Z].
\]
There is no conditioning on any first-step label observation.

Let \(C=\sum_{\mathcal P}v_i\), and let \(U_2,U_3\) be the sums over ordered **distinct tickets** in the list of \(\langle v_i,v_j\rangle\) and \(M_3[v_i,v_j,v_h]\), respectively. Then
\[
 U_2=\|C\|^2-(1-1/k)Z,\quad
 U_3=k^{-1}\sum_i C_i^3-3(k-2)\|C\|^2/k^2+2M Z.                 \tag{7}
\]
The second identity follows by subtracting coincident tickets in the cube of a sum. It uses \(M_3[v,w,x]=\sum_i v_i w_i x_i/k\) on the contrast space. Put \(X=(Z-KP_0)/\sqrt{KV}\) at the starting counts. Conditional on Z, the leading law of \(C/\sqrt K\) is centered Gaussian on this space with covariance \(v_c P\), independent of X by (4)–(5) of the [H2 calculation](audience.md). In particular
\[
 E_\delta[U_2\mid Z]=K(k-1)(v_c-L/k)+O(\sqrt K\operatorname{polylog}K).   \tag{8}
\]

Two more conditional estimates carry the sign information. Write \(\Delta\) for the +δ conditional expectation minus the −δ one, and a bar for their mean. Then
\[
\begin{aligned}
 \Delta E[U_2\mid Z]
   &=-\frac{8\delta^3 b^3 N^3 M}{k\sqrt{K V}}X
                         +O(K^{-1}\operatorname{polylog}K),\\
 \overline E[U_3\mid Z]
   &=K N M G+O(\sqrt K\operatorname{polylog}K).                     \tag{9}
\end{aligned}
\]
We verify these constants next.

### The pair correction in (9)

Weight the generating polynomial by \(U_2\), use the same exponential centering, and difference the signs. Marking two **distinct** tickets means using one first derivative on two generating factors or a factorial second derivative on a single factor, restoring the appropriate powers of z. The weights are inner products of the parents' v's. In the lth term of (5) call the l parents contributing a D distinguished. Only odd \(l\ge3\) enter.

Suppose both marked tickets come from different distinguished parents. At l = 3 the required average over three distinct current users is
\[
 E\left[\langle v_i,v_j\rangle M_3[v_i,v_j,v_h]\right]
         =-2M(A-k+1)/[k(A-1)(A-2)].                                         \tag{10}
\]
Indeed the remaining mean after i,j is \(-(v_i+v_j)/(A-2)\), and the average of \(\langle v_i,v_j\rangle M_3[v_i,v_i,v_j]\) over two distinct users is \(M(A-k+1)/(k(A-1))\). The latter uses \(M_2=P/k\) and removes one coincidence. In (5) multiply (10) by \(2/[(B-1)(B-2)]\) from the old marks, by the prefactor \((A)_3(B)_3/(6(K)_3)\), by \(2\delta^3\) from the sign difference, and by \(6b^3 t/\sqrt K\) for the two marked D factors and the remaining D. This gives the first term in (9) after converting the first Gaussian derivative.

For fixed odd l, using two different distinguished parents gives prior to averaging current labels a power
\(K^{l-\lceil l/2\rceil-(l-2)/2}=K^{1/2}\).
The average of the label tensor with one pair weight is \(O(K^{-\lceil(l-2)/2\rceil})\) by (4), yielding at most \(O(K^{-3/2})\) for \(l\ge5\). If both tickets came from the same distinguished parent only one D was differentiated and the weight is constant. If only one came from the distinguished list, the sum of the remaining v's is minus the sum from the list, so the multiplier is of pair degree at most two with bounded coefficients. The power before averaging is now \(K^0\), the weighted average \(O(K^{-1})\) or smaller. With both tickets from outside, neutrality makes all ordered pairs of different remaining parents exchangeable, and similarly all single parents. Their weights sum to a constant of order K plus a bounded polynomial of pair degree in distinguished labels, by subtracting the distinguished sum from zero. The order-K constant multiplies the unweighted tensor \(O(K^{-\lceil l/2\rceil})\). Here the power before averaging is \(K^{-1/2}\). The centered coefficients of the marked neutral factors are bounded at each order by the moment estimates of section 1, since only bounded numbers of tickets are marked. This gives the indicated error, using local expansions weighted by \(U_2/K\). To pass to conditional means the difference in denominators contributes only \(O(K^{-3/2}\operatorname{polylog}K)\) to the unscaled \(U_2\) result by (6) and (8).

### The triple correction in (9)

The order K coefficient of the conditional expectation of \(U_3\) is the same as in its unconditional expectation, separately for either sign. Apply the joint Gaussian polynomial expansion in section 1 to \((Z,C)\). In (7) the quadratic term only needs its leading approximation. The cubic term is zero to leading order. In the first correction to the Gaussian the degree of each term is at most three. A term linear in a contrast direction times any function of X is absent by permutation symmetry. Terms of even contrast degree integrate to zero against the odd cubic. The remaining degree-three term has no factors of X. The denominator for conditioning cannot change the first nonvanishing term. The unconditional calculation therefore gives the conditional coefficient, with the uniform errors in (9).

To take the sign average write \(n=A/K,\ m=B/K\), using \(\mu,\nu\) at m. For two **distinct** parents i,j the correlation correction in the product of their outputs is
\[
 -\frac{b^2}{K-1}\left[\kappa^2 m(1-m)
                  +\frac{\delta^2 m}{k}\langle v_i,v_j\rangle\right].
\]
If the first factor is a factorial second moment use \(b b_2\) in place of \(b^2\). For the product of three distinct parents use the product of means plus all three such pair corrections times \(\mu\), and the joint third centered moment. The latter is \(O(K^{-2})\), as follows by excluding coincidences in three centered old draws. Before taking the sign average its coefficient is a constant, a sum of pair weights and an odd triple term. This follows by expanding the product of three centered conditional means \(b[\kappa({\bf1}_{\rm old}-m)+\delta{\bf1}_{\rm old}\langle v_i,v_{\rm old}\rangle]\) at one common old draw. Consequently its even part contributes only \(O(1)\) to the sum after (4) and (10).

* Three distinct parents give \(2 A M\mu^3\) from the mean product by (4). The label-independent covariance contributes \(O(1)\). The three pair weights give \(6\mu b^2\delta^2 m M A^2/(k^2 K)+O(1)\) by (10).
* Two different parents with one used twice give \(-3A M\nu\mu\) from mean products, since summing the other v excludes the repeated parent. The weighted covariance gives \(-3b_2 b\delta^2 m M A^2/(k^2 K)+O(1)\) by the two-entry identity just after (10).
* Three tickets from a single parent are impossible.

Combining and setting \(n,m=N+O(K^{-1})\) yields \(K N M G+O(1)\), as required.

## 4. Second transition and the third date

In (5) at the second date the tensor contractions for l = 2 and 3 are
\[
 -\frac{E_\delta[U_2\mid Z]}{k(A-1)(Z)_2},\qquad
 \frac{2 E_\delta[U_3\mid Z]}{(A-1)(A-2)(Z)_3}.
\]
Inserting (8) gives the leading second-observation variance term \(I B_1 h_2(X_1)/(2K)\) against zero. Inserting the first line of (9) in the l = 2 contribution gives \(H_{12} X h_2(X_1)/(2 V^{3/2} K^{5/2})\) for +δ against −δ, with X the first shock. The second line in l = 3 gives \(H_1 h_3(X_1)/(6 V^{3/2} K^{5/2})\) for that same contrast.

To justify coefficient identification in this conditional transition, first condition on the first viable vector and its total. The new users are a hypergeometric draw of size S from it, where S/Z stays strictly between zero and one in the central region. The joint law of the viable vector conditional on Z and of the seated label vector conditional on that vector and S admits the local expansions of section 1, using the conditional sampling calculation of the [H2 proof](audience-proof.md). For a central label vector, expand the second viable total law with that vector of users and the balanced old marks. Its conditional mean is exactly the neutral mean and its leading variance at balance is V. Taylor-expand smooth coefficients and the Gaussian exponent in the small changes of label proportions through the required order, with the same logarithmic margins. Summing over hidden central labels preserves the polynomial expansion as in section 1. The conditional omitted tails can be made arbitrarily small by widening the label regions after setting the radii for the observed coordinates. This follows from concentration and polynomial lower bounds for the observed central probabilities. Thus the moments from (5) identify the conditional expansion, with the stated uniform errors.

For completeness, inclusion-exclusion with the centered sum now of order \(\sqrt K\operatorname{polylog} K\) gives \(E_\delta[R_l(\mathcal P)\mid Z]=O(K^{-l/2}\operatorname{polylog}K)\). A singleton sum costs \(\sqrt K\operatorname{polylog}K\), a larger block at most order K. After the factors from (5) each term with \(l\ge5\) is therefore \(O(K^{-3}\operatorname{polylog}K)\), and l = 4 is \(O(K^{-2}\operatorname{polylog}K)\). For the sign contrast at l = 4 we need two further half orders of cancellation.

Specifically \(K^2 R_4(\mathcal P)\), given Z, expands as an even polynomial through degree four in \(C/\sqrt K\), plus \(K^{-1/2}\) times an odd polynomial and \(O(K^{-1}\operatorname{polylog}K)\). Coefficients can depend smoothly on Z/K. Indeed the singletons give C, and each larger sum of order j is \(Z M_j\) plus a linear form in C. These statements follow because the k empirical counts are \(Z/k+C_i\). In the partition expansion the leading terms have singles and pairs only. Replacing a pair by its C term or using one block of size three gives the odd correction. The leading conditional Gaussian is identical for the two signs, so the odd correction first contributes at relative order \(K^{-1}\). For the even polynomial, the possible difference at order \(K^{-1/2}\) comes from a conditional Gaussian correction of contrast degree at most three. Its even part is a constant plus a quadratic form. The conditional laws are normalized and permutation invariant. The quadratic form must be proportional to \(\|C/\sqrt K\|^2\) on the contrast space. Its coefficient in the difference vanishes by the first line of (9), since under this nondegenerate Gaussian the norm squared has positive variance. Thus l = 4 also has a sign difference of order at most \(K^{-3}\operatorname{polylog}K\). This check is necessary to identify all the coefficients of (3).

At T = 3 only a first correction is needed. The first two likelihood contributions are \(o(K^{-1/2})\). Apply the conditional ratio [(12)](audience-proof.md) before averaging hidden labels at the third update. Under the fixed-horizon Gaussian limit the two active contrasts in \(\sqrt K\) units are \(e_1\) and \(e_1+e_2\) because the preceding contrasts are zero. Their conditional mean inner product given the aggregate data tends to \((k-1)D\), the \(e_i\) being independent of the aggregate shocks. This uses the joint local estimate plus clipping as in the proof of (15) there. The resulting conditional ratio difference in central mean square has leading term \(b\delta(k-1)D X_2/\sqrt{K V}\) against zero, twice this against the opposite sign by evenness of D. The increments are uniformly small on central sets by the conditional estimate with enlarged hidden central regions. Products of smaller terms do not contribute at this order. This proves the proposed expansions. The [product calculation](panels.md) then gives (2).
