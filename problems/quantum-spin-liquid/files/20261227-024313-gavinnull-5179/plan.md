# Plan (written 2026-12-26, before any 4×8 crossing value was known)

At the time of writing, only the 4×8 ground-state energy at g=0.40 from the timing run was known
(−17.2021894939, 30 Lanczos steps, not converged). The symmetry survey had just started; no excited level had been read.

Goal: exact-diagonalization values Q_4 (F_2 = E_2 − E_0* = 0) and T_4 (F_1 = E_1 − E_0* = 0) on the
4×8 cylinder (y periodic, length 4; x open, length 8), using the same definitions as Qian–Qin (arXiv:2309.13630v3):
E_0* = lowest excited singlet over all symmetry sectors, E_1 = lowest triplet, E_2 = lowest quintet.

Predictions from straight lines through the Fig. 2(a) readout (L=6..14), from predict.py:

| training | power p | Q_4 | T_4 | d_4 |
|---|---|---|---|---|
| 6–14 | 1 | 0.27569 | 0.46637 | 0.19067 |
| 6–14 | 2 | 0.21122 | 0.44964 | 0.23842 |
| 6–10 | 1 | 0.28281 | 0.46670 | 0.18389 |
| 6–10 | 2 | 0.23794 | 0.45455 | 0.21661 |

Planned comparisons:
1. Prediction error of p=1 vs p=2 (training 6–14 as the main row) for Q_4, T_4 and d_4.
2. Monotonicity: Q_4 < Q_6, T_4 < T_6, d_4 > d_6 (assumed by the counterexample families of j1j2-cylinder-holdout).
3. Report which symmetry sector carries E_0*, E_1 and E_2, and the nearest competing levels at the crossings.

Interpretation limits written in advance: L=4 is the smallest width; large subleading corrections are expected, so
a miss by both forms is possible and will be reported as such. A held-out point at small L tests the forms over a
wider range of 1/L. It does not test the L→∞ limit directly.
