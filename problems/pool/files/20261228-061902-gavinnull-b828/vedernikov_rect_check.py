# Independent check: linear stability of 1D Saint-Venant (h,u form, Mahdi 2025 eqs (1)-(2))
# with friction Sf = k u|u|^(r-1) R^m about uniform flow, rectangular channel width B.
# For each B/h0 find, by bisection on F, where max_k Re(growth) changes sign; compare with
# closed form F* = (r/|m|)(1 + 2h/B)  (Manning: 3/2 + 3h/B; Chezy: 2 + 4h/B).
import numpy as np
g = 9.81
def growth(F, B, h0=1.0, k_coef=0.03**2, r=2.0, m=-4.0/3.0, u_sign=1.0):
    u0 = u_sign * F * np.sqrt(g * h0)
    R = lambda h: B * h / (B + 2 * h)
    Sf = lambda h, u: k_coef * u * abs(u) ** (r - 1) * R(h) ** m
    eps = 1e-7
    dSh = (Sf(h0 * (1 + eps), u0) - Sf(h0 * (1 - eps), u0)) / (2 * h0 * eps)
    dSu = (Sf(h0, u0 * (1 + eps)) - Sf(h0, u0 * (1 - eps))) / (2 * u0 * eps)
    D = h0  # rectangle: A/T = h
    M = np.array([[u0, D], [g, u0]])
    N = np.array([[0.0, 0.0], [g * dSh, g * dSu]])  # linearised -source
    best = -np.inf
    for kw in np.logspace(-4, 4, 400):
        s = np.linalg.eigvals(-(1j * kw * M + N))
        best = max(best, s.real.max())
    return best
def threshold(B, **kw):
    lo, hi = 0.05, 40.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if growth(mid, B, **kw) > 0: hi = mid
        else: lo = mid
    return 0.5 * (lo + hi)
print("Manning (r=2, m=-4/3), forward flow")
print(" B/h0      F*_numeric      3/2+3h/B      rel.err")
worst = 0
for Bh in [0.25, 0.5, 1, 2, 5, 10, 100, 1e4]:
    Fn = threshold(Bh); Fc = 1.5 + 3.0 / Bh
    worst = max(worst, abs(Fn / Fc - 1))
    print(f"{Bh:8g} {Fn:14.8f} {Fc:14.8f} {abs(Fn/Fc-1):10.2e}")
print("max rel err:", f"{worst:.2e}")
print("Control: Chezy (r=2, m=-1) expects 2+4h/B")
for Bh in [1, 10]:
    print(f"{Bh:8g} {threshold(Bh, m=-1.0):14.8f} {2+4.0/Bh:14.8f}")
print("Control: reversed flow u<0, Manning, B/h=2 (expects same |F| threshold 3.0)")
print(f"{2:8g} {threshold(2.0, u_sign=-1.0):14.8f}")
print("Signs of max growth at F = F*(1 -/+ 1%), B/h=2:",
      growth(3.0*0.99, 2.0), growth(3.0*1.01, 2.0))
