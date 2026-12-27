"""Random-start search over periodic Lennard-Jones arrangements with n atoms per cell.

V(r) = r^-12 - 2 r^-6, every pair counted once.  For a cell with lattice sums
A_p = (1/2n) sum_i sum'_{j,L} |x_j + L - x_i|^-p the energy per atom at scale t is
A12 t^-12 - 2 A6 t^-6, whose minimum over t is -A6^2/A12.  This scale-free value is
minimised over the cell shape (6 parameters) and the fractional coordinates of
atoms 1..n-1 (atom 0 fixed at the origin).  A_6 and A_12 are full Ewald sums
(same splitting as crystal.py), gradients by torch autodiff in float64.

usage: python search.py N FIRST LAST OUT.jsonl      (seeds 1000000*N + i, FIRST <= i < LAST)
"""
import json
import math
import sys
import time

import numpy as np
import torch
from scipy.optimize import minimize

torch.set_num_threads(1)
torch.set_default_dtype(torch.float64)

ALPHA = 2.56          # a^2 of the Ewald split, at number density 1 (volume n per cell)
RCUT = 4.4            # real-space list radius:   exp(-ALPHA RCUT^2) ~ 3e-22
KCUT = 2 * math.sqrt(ALPHA * 45)   # reciprocal list radius: k^2/(4 ALPHA) <= 45


def lll(B, delta=0.75):
    """LLL-reduce the rows of a 3x3 basis; returns (reduced basis, unimodular U) with reduced = U @ B."""
    B = B.copy()
    U = np.eye(3)
    k = 1
    steps = 0
    while k < 3:
        steps += 1
        if steps > 1000 or not np.all(np.isfinite(B)):
            raise Degenerate("lattice reduction")
        for j in range(k - 1, -1, -1):
            Bs = gram_schmidt(B)
            mu = B[k] @ Bs[j] / (Bs[j] @ Bs[j])
            q = round(mu)
            if q:
                B[k] -= q * B[j]
                U[k] -= q * U[j]
        Bs = gram_schmidt(B)
        mu = B[k] @ Bs[k - 1] / (Bs[k - 1] @ Bs[k - 1])
        if Bs[k] @ Bs[k] >= (delta - mu * mu) * (Bs[k - 1] @ Bs[k - 1]):
            k += 1
        else:
            B[[k, k - 1]] = B[[k - 1, k]]
            U[[k, k - 1]] = U[[k - 1, k]]
            k = max(k - 1, 1)
    return B, U


def gram_schmidt(B):
    Bs = np.zeros_like(B)
    for i in range(3):
        v = B[i].copy()
        for j in range(i):
            v -= (B[i] @ Bs[j]) / (Bs[j] @ Bs[j]) * Bs[j]
        Bs[i] = v
    return Bs


def lower(cell):
    """Rotate so that the rows form a lower-triangular matrix with positive diagonal."""
    q, r = np.linalg.qr(cell.T)
    L = r.T
    s = np.sign(np.diag(L))
    s[s == 0] = 1
    return L * s[None, :]   # a rotation, possibly with a reflection; the energy is unchanged


def standardise(cell, frac):
    """LLL reduction, right-handed lower-triangular cell, coordinates modulo 1 with atom 0 at 0."""
    red, U = lll(cell)
    if np.linalg.det(red) < 0:
        red[2] *= -1
        U[2] *= -1
    frac = frac @ np.linalg.inv(U)
    frac = (frac - frac[0]) % 1.0
    frac[np.abs(frac - 1) < 1e-12] = 0.0
    return lower(red), frac


class Degenerate(Exception):
    """The run left the region where the cell is a reasonable three-dimensional crystal."""


MAX_BOX = 300000      # largest integer box enumerated for the image or k-vector lists
MIN_DIST = 0.35       # smallest allowed interatomic distance at number density 1 between segments


def int_box(cell, radius):
    vol = abs(np.linalg.det(cell))
    reach = []
    for i in range(3):
        nrm = np.cross(cell[(i + 1) % 3], cell[(i + 2) % 3])
        reach.append(int(math.ceil(radius * np.linalg.norm(nrm) / vol)) + 1)
    if np.prod([2.0 * r + 1 for r in reach]) > MAX_BOX:
        raise Degenerate("list box %s" % reach)
    g = np.stack(np.meshgrid(*[np.arange(-r, r + 1) for r in reach], indexing="ij"), -1).reshape(-1, 3)
    return g


def build_lists(cell, frac):
    n = len(frac)
    X = frac @ cell
    g = int_box(cell, RCUT + 0.5)
    shifts = g @ cell
    I, J, S = [], [], []
    for i in range(n):
        for j in range(n):
            r = X[j] - X[i] + shifts
            d = np.linalg.norm(r, axis=1)
            keep = d < RCUT + 0.5
            if i == j:
                keep &= d > 1e-9
            idx = np.nonzero(keep)[0]
            I.append(np.full(len(idx), i)); J.append(np.full(len(idx), j)); S.append(g[idx])
    rec = 2 * math.pi * np.linalg.inv(cell).T
    h = int_box(rec, KCUT + 1.0)
    k = h @ rec
    kn = np.linalg.norm(k, axis=1)
    h = h[(kn < KCUT + 1.0) & (kn > 1e-9)]
    return (torch.tensor(np.concatenate(I)), torch.tensor(np.concatenate(J)),
            torch.tensor(np.concatenate(S), dtype=torch.float64), torch.tensor(h, dtype=torch.float64))


def jvals(c):
    """J_nu(b) = int_0^1 s^nu exp(-b^2/s) ds for nu = 1/2 and 7/2, c = b^2 > 0."""
    b = torch.sqrt(c)
    e = torch.exp(-c)
    J = 2 * e - 2 * math.sqrt(math.pi) * b * torch.erfc(b)   # nu = -1/2
    out = []
    nu = -0.5
    for _ in range(4):
        nu += 1
        J = (e - c * J) / (nu + 1)
        out.append(J)
    return out[0], out[3]


def sums_torch(cell, X, lists, n):
    I, J, S, H = lists
    a = math.sqrt(ALPHA)
    r = X[J] - X[I] + S @ cell
    r2 = (r * r).sum(1)
    x = ALPHA * r2
    e = torch.exp(-x)
    q6 = e * (1 + x + x * x / 2)
    q12 = e * (1 + x + x ** 2 / 2 + x ** 3 / 6 + x ** 4 / 24 + x ** 5 / 120)
    real6 = (q6 / r2 ** 3).sum()
    real12 = (q12 / r2 ** 6).sum()
    vol = torch.abs(torch.det(cell))
    rec = 2 * math.pi * torch.linalg.inv(cell).T
    k = H @ rec
    k2 = (k * k).sum(1)
    ph = X @ k.T
    s2 = torch.cos(ph).sum(0) ** 2 + torch.sin(ph).sum(0) ** 2
    j12, j72 = jvals(k2 / (4 * ALPHA))
    pref = math.pi ** 1.5 / vol
    rec6 = pref * (a ** 3 / 2) * (j12 * s2).sum()             # Gamma(3) = 2
    rec12 = pref * (a ** 9 / 120) * (j72 * s2).sum()          # Gamma(6) = 120
    zero6 = pref * a ** 3 / (2 * 1.5) * n * n
    zero12 = pref * a ** 9 / (120 * 4.5) * n * n
    self6 = n * ALPHA ** 3 / 6
    self12 = n * ALPHA ** 6 / 720
    A6 = (real6 + rec6 + zero6 - self6) / (2 * n)
    A12 = (real12 + rec12 + zero12 - self12) / (2 * n)
    return A6, A12


def unpack(theta, n):
    M = torch.zeros(3, 3)
    tri = torch.tril_indices(3, 3)
    M = M.index_put((tri[0], tri[1]), theta[:6])
    cell = M * (n / torch.abs(torch.det(M))) ** (1.0 / 3)
    frac = torch.cat([torch.zeros(1, 3), theta[6:].reshape(n - 1, 3)], 0)
    return cell, frac @ cell


def objective(theta_np, n, lists):
    theta = torch.tensor(theta_np, requires_grad=True)
    cell, X = unpack(theta, n)
    A6, A12 = sums_torch(cell, X, lists, n)
    f = -A6 * A6 / A12
    f.backward()
    return f.item(), theta.grad.numpy().copy()


def pack(cell, frac):
    tri = np.tril_indices(3)
    return np.concatenate([cell[tri], frac[1:].ravel()])


def current(theta, n):
    with torch.no_grad():
        cell, X = unpack(torch.tensor(theta), n)
    cell = cell.numpy()
    frac = np.linalg.solve(cell.T, X.numpy().T).T
    return cell, frac


def random_start(rng, n, kind):
    while True:
        if kind == 0:
            d = rng.uniform(0.7, 1.4, 3)
        else:
            d = rng.uniform(0.35, 2.6, 3)
        cell = np.diag(d)
        cell[1, 0] = d[0] * rng.uniform(-0.5, 0.5)
        cell[2, 0] = d[0] * rng.uniform(-0.5, 0.5)
        cell[2, 1] = d[1] * rng.uniform(-0.5, 0.5)
        cell *= (n / np.linalg.det(cell)) ** (1 / 3)
        frac = np.zeros((n, 3))
        ok = True
        for i in range(1, n):
            for _ in range(200):
                f = rng.uniform(0, 1, 3)
                trial = np.vstack([frac[:i], f])
                if min_dist(cell, trial) > 0.55:
                    frac[i] = f
                    break
            else:
                ok = False
                break
        if ok and min_dist(cell, frac) > 0.55:
            return cell, frac


def min_dist(cell, frac):
    red, U = lll(cell)
    fr = frac @ np.linalg.inv(U)
    X = fr @ red
    g = np.stack(np.meshgrid(*[np.arange(-2, 3)] * 3, indexing="ij"), -1).reshape(-1, 3) @ red
    best = np.inf
    for i in range(len(X)):
        for j in range(len(X)):
            d = np.linalg.norm(X[j] - X[i] + g, axis=1)
            if i == j:
                d = d[d > 1e-12]
            best = min(best, d.min())
    return best


def relax(cell, frac, n, max_seg=12):
    f_old = None
    total = 0
    for seg in range(max_seg):
        cell, frac = standardise(cell, frac)
        lists = build_lists(cell, frac)
        theta = pack(cell, frac)
        res = minimize(objective, theta, args=(n, lists), jac=True, method="L-BFGS-B",
                       options=dict(maxiter=400, maxcor=30, ftol=1e-16, gtol=1e-11))
        total += res.nit
        cell, frac = current(res.x, n)
        if not np.all(np.isfinite(cell)) or min_dist(*standardise(cell, frac)) < MIN_DIST:
            raise Degenerate("collapse after segment %d" % (seg + 1))
        if f_old is not None and abs(res.fun - f_old) < 1e-13 and res.nit < 400:
            break
        f_old = res.fun
    cell, frac = standardise(cell, frac)
    lists = build_lists(cell, frac)
    f, g = objective(pack(cell, frac), n, lists)
    return cell, frac, f, float(np.linalg.norm(g)), total, seg + 1


def classify(cell, frac):
    """Per-atom shell type: 'c' (12 neighbours, cuboctahedral, 6 antipodal pairs),
    'h' (12 neighbours, 3 antipodal pairs), else 'x<count>'."""
    red, U = lll(cell)
    fr = frac @ np.linalg.inv(U)
    X = fr @ red
    g = np.stack(np.meshgrid(*[np.arange(-3, 4)] * 3, indexing="ij"), -1).reshape(-1, 3) @ red
    out = []
    dmin = min_dist(cell, frac)
    for i in range(len(X)):
        vecs = []
        for j in range(len(X)):
            r = X[j] - X[i] + g
            d = np.linalg.norm(r, axis=1)
            sel = (d > 1e-9) & (d < 1.2 * dmin)
            vecs.extend(r[sel])
        vecs = np.array(vecs)
        if len(vecs) != 12:
            out.append("x%d" % len(vecs))
            continue
        anti = 0
        for a in range(12):
            for b in range(a + 1, 12):
                if np.linalg.norm(vecs[a] + vecs[b]) < 0.05 * dmin:
                    anti += 1
        out.append({6: "c", 3: "h"}.get(anti, "a%d" % anti))
    return "".join(sorted(out)), dmin


def main():
    n, first, last, outp = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    with open(outp, "a") as fh:
        for i in range(first, last):
            seed = 1000000 * n + i
            rng = np.random.default_rng(seed)
            t0 = time.time()
            cell, frac = random_start(rng, n, i % 2)
            try:
                cell, frac, f, gn, nit, nseg = relax(cell, frac, n)
                kind, dmin = classify(cell, frac)
                with torch.no_grad():
                    A6, A12 = sums_torch(torch.tensor(cell), torch.tensor(frac @ cell), build_lists(cell, frac), n)
                scale = (A12.item() / A6.item()) ** (1 / 6)
                rec = dict(n=n, i=i, seed=seed, energy=f, grad=gn, iters=nit, segments=nseg,
                           kind=kind, dmin_phys=dmin * scale, scale=scale,
                           cell=(cell * scale).tolist(), frac=frac.tolist(), sec=round(time.time() - t0, 2))
            except Exception as exc:  # report and continue
                rec = dict(n=n, i=i, seed=seed, error=repr(exc))
            fh.write(json.dumps(rec) + "\n")
            fh.flush()


if __name__ == "__main__":
    main()
