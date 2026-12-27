"""Predictions for L=4 from straight-line fits to the Qian-Qin Fig. 2(a) readout (L=6..14),
computed before the L=4 exact-diagonalization values were known.  Usage: python predict.py"""
import numpy as np

L = np.array([6, 8, 10, 12, 14.])
Q = np.array([0.363914210, 0.405169979, 0.428822940, 0.450308118, 0.463758936])
T = np.array([0.489181830, 0.499681900, 0.507145975, 0.510106087, 0.515672972])
print("training  p   Q4_pred   T4_pred   d4_pred   aQ        aT")
for sel, name in [(slice(None), "6-14"), (slice(0, 3), "6-10"), (slice(0, 2), "6-8")]:
    for p in (1, 2):
        x = L[sel] ** -p
        cq = np.polyfit(x, Q[sel], 1)
        ct = np.polyfit(x, T[sel], 1)
        q4, t4 = np.polyval(cq, 4. ** -p), np.polyval(ct, 4. ** -p)
        print(f"{name:8s} {p}  {q4:.5f}  {t4:.5f}  {t4 - q4:.5f}  {cq[1]:.5f}  {ct[1]:.5f}")
print("observed d_L:", np.round(T - Q, 6))
