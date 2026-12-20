# When an otherwise small copying loss acts for many rounds

[Question](../../research/design/G-congestion.md) · [Competing offers](crowding.md) · [Loss under matching](recovery.md) · [Prediction code](../../experiments/congestion.py)

Let the independent-offer process start with every site occupied by a bare controller. During copying let each circuit already present be kept independently with probability \(w_K\to w>0\). Acquisitions still occur after the service, and never replace a circuit lost on this same operation. For initial pair establishment and timing take a **strictly positive limiting margin** \(\sigma=w^2\rho>1\). Let \(b=w^2\), \(\sigma_K=w_K^2\rho\). This section extends the scaled-mass result. It does not require the late-origin identification result in G3.

## The combined law

Apply these substitutions to [equations (1)–(5) for competing offers](crowding.md).

* The bare recurrence, \(c_j\), and \(k_j\) stay unchanged. In evolving the early single stocks and calculating completions from them, multiply \(g,A_j\) by w. This includes survival of the existing circuit on the operation giving the new complete pair. Joint acquisition is unchanged.
* The offspring generating function for a retained complete family becomes
\[
 f_i\big(1-b c_j+b c_j x,\,1-b+b y\big).
\]
Thus the mean matrix is \(bM\,{\rm diag}(c_j,1)\). Use \(\sigma\) instead of \(\rho\) in the limit-tree discounts. The proportions \(\pi\) and dual h are unchanged. The same (5) gives the limiting establishment rate with the modified founder list and survival probabilities. Denote the total amplitude by \(D_w\).

For the two thresholds m in G4 the **actual** calendar conversion uses \(\sigma_K\):
\[
 \sup_{k\ge0}\big|\Pr(\tau\le k)-\Pr(D_w\ge m/\sigma_K^k)\big|\ \longrightarrow 0 .
\]
On a hit the relative population masses of the surviving early origins give the limiting shares. Complete carriers descended from late acquisitions have negligible total share at the hit. Discontinuous tests for even one late origin cannot use this argument. The tilt at a fixed calendar horizon \(k=\lfloor\log_{\sigma_K} H\rfloor\) uses \(E\exp[-(\sigma_K^k/H)D_w/4]\). The forecasts evaluate the limit family at the known finite \(w_K\) as well. Neither the limit nor this substitution gives a rate or a direction of the remaining bias.

The two dependence paths are distinguishable mathematically. Replacing only the calendar root keeps the predicted long-run hit probability fixed. Replacing only the amplitude can change the hit rate but cannot change the leading coefficient of \(\log H\) in the conditional passage time. For constant w below one, and positive chance of establishment, the wrong-root and right-root transition windows eventually separate. At fixed \(w_K=1-\omega/H\) both adjustments shrink asymptotically. They can still be large under a small growth margin. Writing \(l=\log\rho>0\) and \(\delta=1-w_K\), for \(\delta/l\to0\) with bounded l,
\[
  \frac{\log H}{\log\sigma_K}-\frac{\log H}{l}
  =\frac{2\delta\log H}{l^2}\,[1+O(\delta+\delta/l)] .
\]
This only compares deterministic centering terms. It omits the amplitude distribution and the rounding to integer steps.

## Why this extension is allowed

The proof parallels G4 with the following changes.

1. On fixed rounds single stocks are \(O_p(H)\) and complete counts are tight. Any circuits shed from complete pairs make a negligible contribution to single stocks in units of H. The additional independent retention of the existing circuit in a single-to-pair event multiplies its Poisson rate. A complete child without both circuits retained exits that origin. Consequently the fixed-round tree limit has exactly the stated PGF.
2. The uniform moment estimates in G4 hold with \(\sigma_K\) and the weaker \(E X_j\le C(a^j+\sigma_K^j/H)\) of [G3, equation (7)](recovery.md). The factor \(1/H\) in place of \(1/K\) allows even a constant probability of shedding a circuit on any copy. The projected mean of the provisional complete output is bounded above by \(\sigma_K h_s+O(1/H)\) per parent because the retained part is thinned by \(w_K^2\). All higher provisional moment estimates use this same root, uniformly greater than one, and positive weights remain bounded. Conditional on their number, winners are still assigned by a uniform injection.
3. In the cut argument at \(n-L\), \(n=\lfloor\log_{\sigma_K}H\rfloor\), subsequent acquisitions between T and the cut have probability bounded by \(C(a^T+\sigma_K^{-L})\). Loss of a circuit now already occurs in the comparison tree. Couple an uninterrupted descendant only until its first loss. G4 equation (9) with the weaker estimate gives a summed upper bound \(O(a^{T/2}+\sigma_K^{-L/2}+H^{-1})\) for normalized deletion errors. All free continuation limits vary continuously with \(w_K\) by finite-tree coupling and the uniform martingale bounds in G3. For the service-thinned process first truncate service losses at a fixed late round, then use G4 equation (7) uniformly. Survival probabilities converge as well. For an upper bound use finite-horizon survival. For the lower bound, at a sufficiently large fixed round the probability of a surviving comparison having only a bounded number of individuals becomes small. Each individual has a uniform positive probability of eventual survival by the product lower bound and bounded second moments. Independence of future subtrees completes the lower bound. This also implies continuity of the amplitude and its zero atom when substituting \(w_K\) for w.
4. The expected bare fraction still tends to zero through a fixed window about n. Iterate \(E_j\widehat U_{j+1}\le\gamma\widehat U_j+C(S_j+J_j)\) using the single and complete bounds to obtain \(E\widehat U_j/K\le\gamma^j+O(1/H)\) there. Single counts are now tight in units of H and need not vanish. Nevertheless the fraction of dropped pooled proposals vanishes. Late acquisitions and contacts are tight in absolute count through a fixed-length window, and their descendants can change the normalized population only by \(o_p(1)\). Each established mass advances by \(bM\) in that limit. The buffer, no-late-establishment and lattice arguments of G4 prove the stated results. For the earlier threshold replace n throughout by its own center. No inference relies on all individual late copies being identical to the comparison.
5. Computationally one may propagate \(b(1-\psi)\) instead of \(1-\psi\), and similarly scale survival probabilities. This multiplies both \(r_i,t_i\) in the G4 transform recurrence by b. Multiply initial single-tree linear terms by b and divide the matched arrival intensities used to assemble the exponent by b. In raw second-moment propagation the diagonal part gets b and the cross term gets \(b^2\). The independent matching formulas give an implementation check in the absence of the congestion schedule. The G4 truncation budget still applies with free moments at retention w.

The sharper claim that the infinite-size formula gives a reliable approximation at a given capacity is the empirical subject of [the finite tests](../../results/congestion/README.md). In particular a vanishing margin as K grows is outside this argument.
