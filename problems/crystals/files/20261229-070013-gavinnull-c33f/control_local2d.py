"""Float controls (not proof) for the 2D local theorem.
 1. formula check: phi_X(s e) = s^2 [w'(q) + K(q,y)(2 r cos(theta) + s)^2] against direct V evaluation;
 2. direct lattice sums: E(Y) - E(R) versus c G(Y) for random and structured periodic configurations
    with |u| <= delta a (supercells of the reference lattice, pair cutoff Rc).
usage: python3 control_local2d.py DELTA C [seed]"""
import sys, math
import numpy as np
from common2d import A, S3, K, wp

delta = float(sys.argv[1]); cconst = float(sys.argv[2])
rng = np.random.default_rng(int(sys.argv[3]) if len(sys.argv) > 3 else 1)
V = lambda r: r ** -12 - 2 * r ** -6
dV = lambda r: -12 * r ** -13 + 12 * r ** -7

# 1. formula check
worst = 0
for N in (1, 3, 4, 7, 9, 12):
    r = A * math.sqrt(N); q = r * r
    for _ in range(2000):
        s = rng.uniform(1e-3, 2 * delta * A); th = rng.uniform(0, 2 * math.pi)
        v = s * np.array([math.cos(th), math.sin(th)]); X = np.array([r, 0.0])
        direct = V(np.linalg.norm(X + v)) - V(r) - dV(r) * v[0]
        y = q + 2 * s * r * math.cos(th) + s * s
        form = s * s * (wp(q) + K(q, y) * (2 * r * math.cos(th) + s) ** 2)
        worst = max(worst, abs(direct - form) / max(1e-300, abs(direct) + s * s))
print(f"phi formula vs direct evaluation: max relative deviation {worst:.2e}")

# 2. direct sums
Rc = 9.0
e1 = A * np.array([1.0, 0.0]); e2 = A * np.array([0.5, S3 / 2])

def energy_and_G(M, u):
    idx = [(i, j) for i in range(M) for j in range(M)]
    x = np.array([i * e1 + j * e2 for i, j in idx]); y = x + u
    L1, L2 = M * e1, M * e2
    K_ = int(Rc / (M * A * 0.8)) + 2
    shifts = np.array([a * L1 + b * L2 for a in range(-K_, K_ + 1) for b in range(-K_, K_ + 1)])
    E = 0.0; E0 = 0.0
    for p in range(len(x)):
        d = (y[None, :, :] + shifts[:, None, :] - y[p]).reshape(-1, 2)
        d0 = (x[None, :, :] + shifts[:, None, :] - x[p]).reshape(-1, 2)
        r0 = np.linalg.norm(d0, axis=1); r = np.linalg.norm(d, axis=1)
        mask = (r0 > 1e-9) & (r0 <= Rc)
        E += V(r[mask]).sum(); E0 += V(r0[mask]).sum()
    n = len(x)
    G = 0.0
    lab = {ij: k for k, ij in enumerate(idx)}
    for k, (i, j) in enumerate(idx):
        for di, dj in [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]:
            k2 = lab[((i + di) % M, (j + dj) % M)]
            G += np.sum((u[k2] - u[k]) ** 2)
    return (E - E0) / (2 * n), G / (2 * n)

def disc(n, rad):
    ang = rng.uniform(0, 2 * math.pi, n); rr = rad * np.sqrt(rng.uniform(0, 1, n))
    return np.stack([rr * np.cos(ang), rr * np.sin(ang)], 1)

rad = delta * A
rows = []
for M in (3, 4, 6):
    for t in range(6):
        u = disc(M * M, rad)
        rows.append((f"random M={M}", *energy_and_G(M, u)))
    u = np.array([[rad * (-1) ** (i + j), 0.0] for i in range(M) for j in range(M)])
    rows.append((f"alternating M={M}", *energy_and_G(M, u)))
for M in (8, 12):
    for kind in ("shear", "longitudinal", "rotation-like"):
        pts = [(i, j) for i in range(M) for j in range(M)]
        xs = np.array([i * e1 + j * e2 for i, j in pts])
        kv = 2 * math.pi / M * np.array([1.0, -1 / S3]) / A        # smallest reciprocal vector of the supercell
        ph = xs @ kv
        if kind == "shear":
            u = rad * np.outer(np.sin(ph), np.array([kv[1], -kv[0]]) / np.linalg.norm(kv))
        elif kind == "longitudinal":
            u = rad * np.outer(np.sin(ph), kv / np.linalg.norm(kv))
        else:
            u = rad * np.stack([np.cos(ph), np.sin(ph)], 1)
        rows.append((f"{kind} M={M}", *energy_and_G(M, u)))
mn = min(dE / G for _, dE, G in rows)
for name, dE, G in rows:
    print(f"{name:22s} E-E_R={dE: .6e}  G={G:.6e}  ratio={dE / G: .4f}")
print(f"min (E-E_R)/G over {len(rows)} configurations: {mn:.4f}  (theorem: >= {cconst})")
