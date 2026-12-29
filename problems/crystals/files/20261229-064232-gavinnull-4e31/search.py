"""Max-min search on the exact-contact two-star manifold (numerical only).

x = 0, y = e3.  k common neighbours on the circle |c| = |c - y| = 1,
n = 11 - k private neighbours A of x on |a| = 1, n private neighbours B of y
on |b - y| = 1.  Maximise s = min squared distance over all pairs except the
23 prescribed unit contacts.  A_k := max sqrt(s).

usage: python search.py K NSTARTS SEED [HOPFILE SIGMA]
Without HOPFILE every start is random (penalty relaxation, then SLSQP max-min).
With HOPFILE each start perturbs the best k-configuration seen so far
(basin hopping, Gaussian noise of size sigma*U(0.2,1) on the parameters).
Output: one JSON line per start with the local optimum.
"""
import sys, json, math
import numpy as np
from scipy.optimize import minimize

R3 = math.sqrt(3) / 2


def setup(k):
    n = 11 - k
    M = 2 + k + 2 * n
    X, Y = 0, 1
    C = list(range(2, 2 + k))
    A = list(range(2 + k, 2 + k + n))
    B = list(range(2 + k + n, M))
    presc = {(X, Y)}
    for c in C:
        presc |= {(X, c), (Y, c)}
    for a in A:
        presc.add((X, a))
    for b in B:
        presc.add((Y, b))
    pairs = [(i, j) for i in range(M) for j in range(i + 1, M) if (i, j) not in presc]
    return n, M, C, A, B, np.array(pairs)


def unpack(z, k, n):
    t = z[:k]
    va = z[k:k + 3 * n].reshape(n, 3)
    vb = z[k + 3 * n:k + 6 * n].reshape(n, 3)
    return t, va, vb


def points(z, k, n):
    t, va, vb = unpack(z, k, n)
    P = np.zeros((2 + k + 2 * n, 3))
    P[1] = (0, 0, 1)
    P[2:2 + k, 0] = R3 * np.cos(t)
    P[2:2 + k, 1] = R3 * np.sin(t)
    P[2:2 + k, 2] = 0.5
    na = np.linalg.norm(va, axis=1)[:, None]
    nb = np.linalg.norm(vb, axis=1)[:, None]
    P[2 + k:2 + k + n] = va / na
    P[2 + k + n:] = vb / nb + np.array([0, 0, 1.0])
    return P


def jac_points(z, k, n):
    """d P / d z as a list of (point index, param slice, 3xq matrix)."""
    t, va, vb = unpack(z, k, n)
    out = []
    for i in range(k):
        out.append((2 + i, slice(i, i + 1),
                    np.array([[-R3 * math.sin(t[i])], [R3 * math.cos(t[i])], [0.0]])))
    for i in range(n):
        v = va[i]; r = np.linalg.norm(v); u = v / r
        out.append((2 + k + i, slice(k + 3 * i, k + 3 * i + 3), (np.eye(3) - np.outer(u, u)) / r))
    for i in range(n):
        v = vb[i]; r = np.linalg.norm(v); u = v / r
        o = k + 3 * n + 3 * i
        out.append((2 + k + n + i, slice(o, o + 3), (np.eye(3) - np.outer(u, u)) / r))
    return out


def solve(k, rng, maxiter=400, zstart=None, sigma=0.0):
    n, M, C, A, B, pairs = setup(k)
    nz = k + 6 * n
    # random start: private points away from the bond
    def rand_cap(m, sign):
        out = []
        while len(out) < m:
            v = rng.normal(size=3); v /= np.linalg.norm(v)
            if sign * v[2] < 0.45:
                out.append(v)
        return np.array(out)
    if zstart is None:
        z0 = np.concatenate([rng.uniform(0, 2 * np.pi, k),
                             rand_cap(n, 1).ravel(), rand_cap(n, -1).ravel()])
    else:  # basin hopping: perturb a previous optimum
        z0 = np.array(zstart) + sigma * rng.normal(size=nz)
    I, J = pairs[:, 0], pairs[:, 1]

    # stage 1: penalty relaxation
    def pen(z):
        P = points(z, k, n)
        D = P[I] - P[J]
        d2 = (D * D).sum(1)
        viol = np.maximum(0.0, 1.0 - d2)
        f = (viol ** 2).sum()
        gP = np.zeros_like(P)
        coef = (-4.0 * viol)[:, None] * D
        np.add.at(gP, I, coef)
        np.add.at(gP, J, -coef)
        g = np.zeros(nz)
        for (p, sl, Jm) in jac_points(z, k, n):
            g[sl] += gP[p] @ Jm
        return f, g
    r = minimize(pen, z0, jac=True, method="L-BFGS-B", options={"maxiter": 3000})
    z = r.x

    # stage 2: max-min with SLSQP on (z, s)
    def cons(w):
        P = points(w[:-1], k, n)
        D = P[I] - P[J]
        return (D * D).sum(1) - w[-1]

    def cons_jac(w):
        z = w[:-1]
        P = points(z, k, n)
        D = P[I] - P[J]
        Jc = np.zeros((len(I), nz + 1))
        Jc[:, -1] = -1.0
        for (p, sl, Jm) in jac_points(z, k, n):
            rowsI = np.where(I == p)[0]
            rowsJ = np.where(J == p)[0]
            if len(rowsI):
                Jc[rowsI, sl] += 2.0 * D[rowsI] @ Jm
            if len(rowsJ):
                Jc[rowsJ, sl] -= 2.0 * D[rowsJ] @ Jm
        return Jc

    P = points(z, k, n)
    D = P[I] - P[J]
    s0 = float((D * D).sum(1).min())
    w0 = np.concatenate([z, [s0]])
    best = (s0, z)
    for _ in range(3):
        rr = minimize(lambda w: -w[-1], w0, jac=lambda w: np.r_[np.zeros(nz), -1.0],
                      constraints=[{"type": "ineq", "fun": cons, "jac": cons_jac}],
                      method="SLSQP", options={"maxiter": maxiter, "ftol": 1e-15})
        zz = rr.x[:-1]
        # renormalise raw vectors so the scale of va, vb stays O(1)
        t, va, vb = unpack(zz, k, n)
        va = va / np.linalg.norm(va, axis=1)[:, None]
        vb = vb / np.linalg.norm(vb, axis=1)[:, None]
        zz = np.concatenate([t, va.ravel(), vb.ravel()])
        P = points(zz, k, n)
        D = P[I] - P[J]
        strue = float((D * D).sum(1).min())
        if strue > best[0] + 1e-13:
            best = (strue, zz)
            w0 = np.concatenate([zz, [strue]])
        else:
            break
    return best, n, pairs


def describe(z, k, n, pairs):
    P = points(z, k, n)
    I, J = pairs[:, 0], pairs[:, 1]
    d = np.sqrt(((P[I] - P[J]) ** 2).sum(1))
    m = d.min()
    # exact-unit neighbour sets recomputed from all points (sanity: degrees, commons)
    allD = np.sqrt(((P[:, None] - P[None]) ** 2).sum(-1))
    nx = int((np.abs(allD[0] - 1) < 1e-9).sum())
    ny = int((np.abs(allD[1] - 1) < 1e-9).sum())
    ncom = int(((np.abs(allD[0] - 1) < 1e-9) & (np.abs(allD[1] - 1) < 1e-9)).sum())
    active = int((d < m + 1e-7).sum())
    return dict(m=float(m), active=active, deg_x=nx, deg_y=ny, common=ncom,
                min_A_to_y=float(allD[1, 2 + k:2 + k + n].min()) if n else None)


if __name__ == "__main__":
    k = int(sys.argv[1]); ns = int(sys.argv[2]); seed = int(sys.argv[3])
    rng = np.random.default_rng(seed)
    # optional basin hopping: HOPFILE SIGMA -> each start perturbs the current best
    hop = sys.argv[4] if len(sys.argv) > 4 else None
    sigma = float(sys.argv[5]) if len(sys.argv) > 5 else 0.0
    cur = None
    if hop:
        for line in open(hop):
            d = json.loads(line)
            if d["k"] == k and (cur is None or d["m"] > cur["m"]):
                cur = d
    for it in range(ns):
        if cur is None:
            (s, z), n, pairs = solve(k, rng)
        else:
            sg = sigma * rng.uniform(0.2, 1.0)
            (s, z), n, pairs = solve(k, rng, zstart=cur["z"], sigma=sg)
        info = describe(z, k, n, pairs)
        info.update(k=k, seed=seed, it=it, z=[float(v) for v in z])
        if cur is not None and info["m"] > cur["m"] and info["common"] == k:
            cur = info
        print(json.dumps(info), flush=True)
