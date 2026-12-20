# Precision loss in a deep coefficient, 20 Dec 2026 UTC

The first C3c PGF regression test attempted 240 terms with fixed 180-digit decimal arithmetic. At dimensionless useful width z=0.1 with the gate open the series division returned at least one negative coefficient. The range guard raised an ArithmeticError. Increasing precision gave the following check for coefficient 240.

| z | digits tested | outcome for P(G=240) |
|---:|---:|---:|
| 0.1 | 80, 180 | failure |
| 0.1 | 320, 400, 600 | \(6.63939598\times10^{-292}\) |
| 1 | 80 | failure |
| 1 | 180, 320, 400, 600 | \(5.06235103\times10^{-86}\) |
| 3 | 80, 180, 320, 400, 600 | \(3.23783089\times10^{-28}\) |

Small absolute roundoff in the intermediate series can overwhelm tiny masses. Automatic precision now uses the conditional lower scale \(e^{-z}\rho_1^j\sin\omega_1\) plus guard digits. Indeed a conditional history with j reversals exits on its next flight with probability at least \(e^{-z}\), and \(K^j1\ge\rho_1^j\sin(\omega_1 x)\). This motivates precision selection. It is **not** a directed-rounding error proof. The unit test reproduces the old guard failure under intentionally low precision and compares the corrected mass to the independent log-tail difference. Low-order tabulations were unchanged at reported precision. Other input scales may require a precision sweep. Do not estimate tiny tails as one minus a rounded sum near one.
