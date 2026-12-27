"""Compare exact 4x8 crossings with predictions from fits to the Qian-Qin Fig. 2(a) readout (L=6..14).
Usage: python compare.py Q4 T4"""
import sys
import numpy as np

Q4, T4 = float(sys.argv[1]), float(sys.argv[2])
L = np.array([6, 8, 10, 12, 14.])
Q = np.array([0.363914210, 0.405169979, 0.428822940, 0.450308118, 0.463758936])
T = np.array([0.489181830, 0.499681900, 0.507145975, 0.510106087, 0.515672972])
forms = {"1/L": [1], "1/L^2": [2], "1/L+1/L^2": [1, 2], "1/L^2+1/L^6": [2, 6]}


def fit(x, y, powers):
    A = np.column_stack([np.ones_like(x)] + [x ** -p for p in powers])
    c = np.linalg.lstsq(A, y, rcond=None)[0]
    return c, lambda z: c[0] + sum(ci * z ** -p for ci, p in zip(c[1:], powers))


print(f"exact L=4: Q4={Q4:.6f} T4={T4:.6f} d4={T4 - Q4:.6f}")
print("form          train  Q4_pred   err      T4_pred   err      d4_pred   err      aQ       aT")
for name, pw in forms.items():
    for sel, tr in [(slice(None), "6-14"), (slice(0, 3), "6-10")]:
        if len(pw) + 1 > len(L[sel]):
            continue
        cq, fq = fit(L[sel], Q[sel], pw)
        ct, ft = fit(L[sel], T[sel], pw)
        q, t = fq(4.), ft(4.)
        print(f"{name:13s} {tr:5s} {q:.5f} {q - Q4:+.5f}  {t:.5f} {t - T4:+.5f}  {t - q:.5f} {t - q - (T4 - Q4):+.5f}  {cq[0]:.5f}  {ct[0]:.5f}")
LL = np.r_[4., L]
QQ, TT = np.r_[Q4, Q], np.r_[T4, T]
print("monotone in L:", bool(np.all(np.diff(QQ) > 0)), bool(np.all(np.diff(TT) > 0)), bool(np.all(np.diff(TT - QQ) < 0)))
print("d_L, L=4..14:", np.round(TT - QQ, 6))
for name, pw in [("1/L", [1]), ("1/L^2", [2])]:
    rms = []
    for y in (QQ, TT):
        c, f = fit(LL, y, pw)
        rms.append((c[0], np.sqrt(np.mean((f(LL) - y) ** 2))))
    print(f"fit L=4..14 {name:6s}: aQ={rms[0][0]:.5f} (rms {rms[0][1]:.5f})  aT={rms[1][0]:.5f} (rms {rms[1][1]:.5f})  aT-aQ={rms[1][0] - rms[0][0]:+.5f}")
