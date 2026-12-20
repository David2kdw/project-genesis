# C3a · Renewal control

Run `OPENBLAS_NUM_THREADS=1 python -m experiments.spatial_check`. [Plan](../../research/design/C-spatial-checks.md) and [renewal.csv](renewal.csv). There are 30,000 initially empty, independent sites. All are 25 light years away at one location, without transport. Exponential waits of rate a=0.04 per year, fixed occupancy and emission length L=10, relic R=7, no refractory period. An offer that encounters an active site fails without resetting its lifetime. By independent Poisson increments, the j-th accepted start at each site is \((j-1)L+\mathrm{Gamma}(j,a)\), with rate parametrization.

Let \(G_j(t)\) be the gamma CDF, extended to zero at nonpositive arguments. At source time t the active probability is
\[
 \sum_{j\ge1}\left[G_j(t-(j-1)L)-G_j(t-jL)\right].
\]
All sums terminate. For relics put \(z_j=t-jL\). The probability of a relic is \(\sum_j [G_j(z_j)-G_j(z_j-R)]\) because two endings are separated by at least L and \(R\le L\). To count relics at sites that are also empty **at source time**, integrate over endings with no new arrival. The exponential factor from this last condition cancels that in the gamma density up to a constant, giving
\[
 \sum_{j\ge1}e^{-a(z_j)_+}\,
 \frac{[a(z_j)_+]^j-[a(z_j-R)_+]^j}{j!}.
\]
Add this last probability to the active probability for distinct visible sites, at observation time minus 25. All received broadcasts here have ended by reception. This does not imply that the site is still empty.

The stationary active probability is \(aL/(1+aL)\) by renewal reward, and the fraction both empty and showing a relic is \((1-e^{-aR})/(1+aL)\). At t=100 in observer time, a fraction 0.4606 of sites were visible against the finite-time calculation of 0.46015. There were 119,519 offers and 86,614 accepted episodes in the complete run. The maximum absolute departure from the finite-time solution was 2.032 binomial standard errors. The 42 entries are correlated across times and fields. Early deterministic zeros are verified directly. Stationary numbers are references and were not used as finite-time targets.

[Spatial tests](../../tests/test_space.py) also check horizon extension, chronological blocking, coexisting relics, an impossible recorded flight, late activation after parental loss, observer-independent paths and mapped local histories. [Geometry tests](../../tests/test_geometry.py) compare indexed searches with all-pairs intercepts.
