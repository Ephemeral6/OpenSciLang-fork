"""2D two-point LP lower bound for V(r) = r^-12 - 2 r^-6, Laguerre basis (floating-point search only; cert2d.py is the proof).

w(k) = e^-k k q(k),  q = sum_{j=0..D} a_j L_j(k) + eps e_D(k)  (q >= 0 required),  H(r) = int_0^inf J0(k r) w(k) dk.
If q >= 0 on [0, inf) and H(r) <= V(s r) for r > 0, every finite configuration in R^2 has E/N >= -H(0)/2.
Constraint rows are scaled by x^-3, x = (1+r^2)^-1/2 (the natural decay of V - H), with a uniform margin m:
  near field r <= 8/s: H by Gauss-Legendre quadrature in k;
  far field 0 <= x <= x(8/s), including x = 0 (r = infinity): exact closed form
  H_j / x^3 = sum_n (-1)^n C(j,n) (n+1) x^(n-1) P_(n+1)(x)   (from int e^-k k^m J0(kr) dk = m! x^(m+1) P_m(x)).
usage: lpX.py D s out.json [rounds] [box] [margin]
"""
import sys, json, time
from math import comb, factorial
import numpy as np
from scipy.special import j0, roots_legendre
from scipy.optimize import linprog

D = int(sys.argv[1]); s = float(sys.argv[2]); out = sys.argv[3]
rounds = int(sys.argv[4]) if len(sys.argv) > 4 else 20
BOX = float(sys.argv[5]) if len(sys.argv) > 5 else 1000.0
m = float(sys.argv[6]) if len(sys.argv) > 6 else 1e-5
mq = 1e-9
t0 = time.time()


def lag(x):  # columns j = 0..D of L_j(x) e^{-x/2}
    L = np.empty((D + 1, len(x))); e = np.exp(-x / 2)
    L[0] = e; L[1] = (1 - x) * e
    for j in range(1, D):
        L[j + 1] = ((2 * j + 1 - x) * L[j] - j * L[j - 1]) / (j + 1)
    return L.T


KQ = 2.5 * D + 150
npan = int(KQ * 10); xg, wg = roots_legendre(20)
edges = np.linspace(0, KQ, npan + 1)
kk = ((edges[:-1, None] + edges[1:, None]) / 2 + (edges[1:, None] - edges[:-1, None]) / 2 * xg[None, :]).ravel()
wk = ((edges[1:, None] - edges[:-1, None]) / 2 * wg[None, :]).ravel()
basis_w = lag(kk).T * (np.exp(-kk / 2) * kk * wk)[None, :]


def eD_q(k):
    t = np.zeros_like(k); term = np.exp(-k / 2)
    for n in range(D + 1):
        if n: term = term * k / n
        t += term
    return t


SC = eD_q(np.linspace(0, 10 * D + 400, 20001)).max()   # column scale: variable = eps * SC


def legendre_upto(x, M):  # P_0..P_M at x
    P = [np.ones_like(x), x.copy()]
    for n in range(1, M):
        P.append(((2 * n + 1) * x * P[n] - n * P[n - 1]) / (n + 1))
    return P


def near_rows(r):  # scaled rows x^-3 [H_j(r)], plus eD column
    o = np.empty((len(r), D + 1))
    for i0 in range(0, len(r), 256):
        o[i0:i0 + 256] = j0(np.outer(r[i0:i0 + 256], kk)) @ basis_w.T
    x = 1 / np.sqrt(1 + r * r); P = legendre_upto(x, D + 2)
    eD = sum((n + 1) * x ** (n + 2) * P[n + 1] for n in range(D + 1))
    sc = (1 + r * r) ** 1.5
    return np.hstack([o, eD[:, None] / SC]) * sc[:, None]


def far_rows(x):  # closed form, already divided by x^3; valid down to x = 0
    P = legendre_upto(x, D + 2)
    T = [np.ones_like(x)] + [(n + 1) * x ** (n - 1) * P[n + 1] for n in range(1, D + 1)]  # T_0 = x^-1 P_1 = 1
    o = np.empty((len(x), D + 1))
    for j in range(D + 1):
        o[:, j] = sum((-1) ** n * comb(j, n) * T[n] for n in range(j + 1))
    eD = sum(T)  # e_D has c_n = 1/n!, and (n+1)!/n! = n+1 is already in T_n
    return np.hstack([o, eD[:, None] / SC])


def V_near(r): return ((s * r) ** -12 - 2 * (s * r) ** -6) * (1 + r * r) ** 1.5


def V_far(x):  # V(s r) / x^3 with r^2 = 1/x^2 - 1
    y = 1 - x * x  # r^-2 = x^2 / y
    return s ** -12 * x ** 9 / y ** 6 - 2 * s ** -6 * x ** 3 / y ** 3


rmin = 0.64 / s; r8 = 8 / s; x8 = 1 / np.sqrt(1 + r8 * r8)
rr = np.concatenate([np.linspace(rmin, 1.6 / s, 1500), np.linspace(1.6 / s, r8, 1600)])
xx = np.linspace(0, x8, 1200)
kq = np.concatenate([np.linspace(0, 1, 1000) ** 2, np.linspace(1, 150, 7500), np.linspace(150, 6 * D + 300, 1500)])
A_H = np.vstack([near_rows(rr), far_rows(xx)]); Vr = np.concatenate([V_near(rr), V_far(xx)])
A_q = np.hstack([lag(kq), eD_q(kq)[:, None] / SC])


def big_k_rows(k):  # q(k) >= 0 for large k without the e^{-k/2} factor, rows normalised; last row: leading coefficient
    L = np.empty((len(k), D + 1)); L[:, 0] = 1; L[:, 1] = 1 - k
    for j in range(1, D):
        L[:, j + 1] = ((2 * j + 1 - k) * L[:, j] - j * L[:, j - 1]) / (j + 1)
    e = np.zeros_like(k); term = np.ones_like(k)
    for n in range(D + 1):
        if n: term = term * k / n
        e += term
    o = np.hstack([L, e[:, None] / SC])
    o /= np.abs(o).max(axis=1)[:, None]
    lead = np.zeros((1, D + 2)); lead[0, D] = (-1) ** D; lead[0, -1] = 1 / SC   # (-1)^D a_D + eps >= 0
    return np.vstack([o, lead])


kb = np.geomspace(6 * D + 300, 200 * D, 400)
A_q = np.vstack([A_q, big_k_rows(kb)]); kq = np.concatenate([kq, kb, [np.inf]])
H0 = np.zeros(D + 2); H0[0] = 1; H0[1] = -1; H0[-1] = (D + 1) * (D + 2) / 2 / SC
rf = np.linspace(rmin, r8, 30000); xf = np.linspace(0, x8, 30000)
Hf = np.vstack([near_rows(rf), far_rows(xf)]); Vf = np.concatenate([V_near(rf), V_far(xf)])
pos = np.concatenate([rf * s, np.where(xf > 0, s * np.sqrt(1 / np.maximum(xf, 1e-300) ** 2 - 1), np.inf)])
kf = np.concatenate([np.linspace(0, 1, 5000) ** 2, np.linspace(1, 160, 60000), np.linspace(160, 10 * D + 400, 20000)])
Qf = np.vstack([np.hstack([lag(kf), eD_q(kf)[:, None] / SC]), big_k_rows(np.geomspace(10 * D + 400, 400 * D, 20000))])
kf = np.concatenate([kf, np.geomspace(10 * D + 400, 400 * D, 20000), [np.inf]])
tst = np.array([r8, 2.0 / s, 1.0 / s])
dif = np.abs(near_rows(tst) - far_rows(1 / np.sqrt(1 + tst * tst))).max(axis=1)
print(f"setup {time.time() - t0:.0f}s; quadrature vs closed form at s*r = 8, 2, 1: max column difference {dif}", flush=True)
best = None; best_f = np.inf
for it in range(rounds):
    A_ub = np.vstack([A_H, -A_q]); b_ub = np.concatenate([Vr - m, -mq * np.ones(len(kq))])
    for meth, opt in (("highs-ds", {}), ("highs-ipm", {}), ("highs-ds", {"presolve": False}), ("highs-ipm", {"presolve": False})):
        res = linprog(H0, A_ub=A_ub, b_ub=b_ub, bounds=[(-BOX, BOX)] * (D + 1) + [(0, None)], method=meth, options=opt)
        if res.x is not None and res.status == 0:
            break
    if res.x is None or res.status != 0:
        print("LP failed", res.status, res.message, flush=True)
        break
    a = res.x
    g = Hf @ a - Vf; q = Qf @ a
    print(f"round {it}: -H(0)/2 = {-res.fun / 2:.10f}  max scaled(H-V) = {g.max():.2e} at s*r={pos[g.argmax()]:.4f}"
          f"  min q e^-k/2 = {q.min():.2e}  rows {len(Vr)}+{len(kq)}  ({time.time() - t0:.0f}s)", flush=True)
    if g.max() < 0 and res.fun < best_f:
        best, best_f = a, res.fun
        json.dump({"D": D, "s": s, "a": list(map(float, a[:-1])), "eps_lp": float(a[-1] / SC), "value": float(-res.fun / 2), "round": it}, open(out, "w"))
    iH = np.where((g[1:-1] >= g[:-2]) & (g[1:-1] >= g[2:]) & (g[1:-1] > -m / 2))[0] + 1
    iq = np.where((q[1:-1] <= q[:-2]) & (q[1:-1] <= q[2:]) & (q[1:-1] < mq / 2))[0] + 1
    if len(iH) == 0 and len(iq) == 0:
        break
    A_H = np.vstack([A_H, Hf[iH]]); Vr = np.concatenate([Vr, Vf[iH]])
    kq = np.concatenate([kq, kf[iq]]); A_q = np.vstack([A_q, Qf[iq]])
print("saved" if best is not None else "no round met max scaled(H-V) < 0 on the check grid", flush=True)
