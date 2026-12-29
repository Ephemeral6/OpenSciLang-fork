"""2D dual LP: upper limit (ceiling) on any two-point LP lower bound for V(r) = r^-12 - 2 r^-6 (search, floats).

mu = delta_0 + nu - c 1_{|x|<R} dx,  nu = sum_i w_i sigma_{r_i} (circles) + sum_j a_j 1_{b_{j-1}<|x|<b_j} dx (annuli),
w, a, c >= 0.  F(k) = mu^(k) = 1 + sum w_i J0(k r_i) + sum_j a_j 2pi[b_j J1(k b_j) - b_{j-1} J1(k b_{j-1})]/k - c 2pi R J1(kR)/k.
If F >= 0 then for every positive definite H with H <= V off 0:  -H(0)/2 <= (1/2)[int V dnu + c int_{|x|>R} V dx].
Dilation: L <= -A6^2/(2 A12),  A_n = int |x|^-n dnu + c int_{|x|>R} |x|^-n dx.
usage: dual2d.py R h out.json [rounds]
"""
import sys, json, time
import numpy as np
from scipy.special import j0, j1
from scipy.optimize import linprog

R = float(sys.argv[1]); h = float(sys.argv[2]); out = sys.argv[3]
rounds = int(sys.argv[4]) if len(sys.argv) > 4 else 12
t0 = time.time()
rc = np.round(np.arange(0.90, 1.20 + 1e-9, 0.001), 6)            # circles
b = np.round(np.concatenate([np.arange(0.90, R - 1e-9, h), [R]]), 6)  # annulus edges
na = len(b) - 1

def rV(lo, hi):  # int_lo^hi r V(r) dr
    F = lambda r: -r ** -10 / 10 + r ** -4 / 2
    return F(hi) - F(lo)

def rmom(lo, hi, n):  # int_lo^hi r^(1-n) dr
    return (lo ** (2 - n) - hi ** (2 - n)) / (n - 2)

def cols(k):
    k = np.asarray(k, float)
    kk = np.where(k == 0, 1e-300, k)
    C = j0(np.outer(k, rc))
    BJ = 2 * np.pi * b[None, :] * j1(np.outer(kk, b)) / kk[:, None]
    BJ[k == 0] = np.pi * b ** 2
    A = BJ[:, 1:] - BJ[:, :-1]
    disk = -2 * np.pi * R * j1(kk * R) / kk
    disk[k == 0] = -np.pi * R ** 2
    return np.hstack([C, A, disk[:, None]])

cost = 0.5 * np.concatenate([rc ** -12 - 2 * rc ** -6, 2 * np.pi * rV(b[:-1], b[1:]), [2 * np.pi * (R ** -10 / 10 - R ** -4 / 2)]])
K = 60.0
kg = np.concatenate([np.linspace(0, 40, 16000), np.linspace(40, K, 2000)])
Ag = cols(kg)
kf = np.linspace(0, K, 120000)
nvar = Ag.shape[1]
for it in range(rounds):
    res = linprog(cost, A_ub=-Ag, b_ub=np.ones(len(kg)) - 1e-9, bounds=[(0, None)] * nvar, method="highs")
    if res.x is None:
        print("LP failed:", res.status, res.message); sys.exit(1)
    x = res.x
    Ff = 1 + np.concatenate([cols(kf[i:i + 20000]) @ x for i in range(0, len(kf), 20000)])
    print(f"round {it}: status {res.status}  E = {res.fun:.9f}  min F (fine grid) = {Ff.min():.3e} at k = {kf[Ff.argmin()]:.4f}  rows {len(kg)}  ({time.time() - t0:.0f}s)", flush=True)
    idx = np.where((Ff[1:-1] <= Ff[:-2]) & (Ff[1:-1] <= Ff[2:]) & (Ff[1:-1] < 1e-7))[0] + 1
    if len(idx) == 0:
        break
    kg = np.concatenate([kg, kf[idx]]); Ag = np.vstack([Ag, cols(kf[idx])])
w, a, c = x[:len(rc)], x[len(rc):-1], x[-1]
A6 = (w * rc ** -6).sum() + (a * 2 * np.pi * rmom(b[:-1], b[1:], 6)).sum() + c * 2 * np.pi * R ** -4 / 4
A12 = (w * rc ** -12).sum() + (a * 2 * np.pi * rmom(b[:-1], b[1:], 12)).sum() + c * 2 * np.pi * R ** -10 / 10
print(f"E = (A12 - 2 A6)/2 = {(A12 - 2 * A6) / 2:.9f};  after dilation -A6^2/(2 A12) = {-A6 ** 2 / (2 * A12):.9f};  c = {c:.6f}")
big = np.argsort(-w)[:6]
print("largest circles:", [(rc[i], round(w[i], 4)) for i in big if w[i] > 1e-6])
print("density profile (r, a):", [(round(b[j], 2), round(a[j], 3)) for j in range(0, na, max(1, na // 40))])
json.dump({"R": R, "h": h, "rc": rc.tolist(), "w": w.tolist(), "b": b.tolist(), "a": a.tolist(), "c": c, "E": res.fun}, open(out, "w"))
