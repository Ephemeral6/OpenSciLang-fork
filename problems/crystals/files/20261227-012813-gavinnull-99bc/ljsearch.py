#!/usr/bin/env python3
"""Search for periodic Lennard-Jones arrangements, V(r) = r^-12 - 2 r^-6, every pair counted once.

The energy per atom at the best scale is E* = -A6^2 / A12 (scale-free), where
A_p = (1 / 2N) * sum over ordered pairs (i, j, lattice shift), excluding i = j at shift 0, of r^-p.
A6 and A12 use the real-space part of the Ewald sum for r^-p with Gaussian parameter ALPHA,
the self term and the G = 0 term; reciprocal terms with G != 0 are omitted (they shift the energy by
about 1e-9 for the dense structures found here, not always below 1e-9; only selected final structures
were recomputed by crystal.py with the full Ewald sum, see validate.py).
The cell is rescaled to volume N / sqrt(2) per evaluation, so the cutoff is fixed in units of the
nearest-neighbour distance (about 1). Analytic gradients with respect to the cell and positions.

  python ljsearch.py random N STARTS SEED        random cells with N atoms, full relaxation
  python ljsearch.py polytype LMIN LMAX REPEATS SEED [PART PARTS]  all close-packed stackings with
      LMIN <= period <= LMAX (optionally only every PARTS-th stacking from index PART, with seed SEED + PART)
      (repeat 0 starts from the ideal stacking; repeats >= 1 add random strain and displacements)
Output: one JSON line per relaxation on stdout.
"""
import itertools, json, math, sys, time
import numpy as np
from scipy.optimize import minimize

V0 = 1 / math.sqrt(2)
ALPHA = 0.6
XCUT = 40.0
RC2 = XCUT / ALPHA
E_HCP, E_FCC = -8.611070459, -8.610200157


def shifts(H, rc):
    Hinv = np.linalg.inv(H)
    reach = np.ceil(rc * np.linalg.norm(Hinv, axis=0)).astype(int) + 1
    g = [np.arange(-k, k + 1) for k in reach]
    return np.array(np.meshgrid(*g, indexing="ij")).reshape(3, -1).T.astype(float)


def sums(H, F, grad=True):
    """Return S6, S12 (ordered-pair sums) and their gradients w.r.t. H (3x3, rows) and F (N x 3)."""
    N = len(F)
    V = abs(np.linalg.det(H))
    n = shifts(H, math.sqrt(RC2))
    D = F[None, :, None, :] - F[:, None, None, :] + n[None, None, :, :]  # d = F_j - F_i + n
    R = D @ H
    s = np.einsum("ijmk,ijmk->ijm", R, R)
    mask = (s < RC2) & (s > 1e-12)
    ii, jj, mm = np.nonzero(mask)
    s = s[mask]
    d = D[mask]
    r = R[mask]
    x = ALPHA * s
    e = np.exp(-x)
    p6 = 1 + x + x * x / 2
    p12 = p6 + x ** 3 / 6 + x ** 4 / 24 + x ** 5 / 120
    s3 = s ** 3
    s6 = s3 * s3
    phi6 = e * p6 / s3
    phi12 = e * p12 / s6
    c6 = math.pi ** 1.5 * N * N * ALPHA ** 1.5 / 3
    c12 = math.pi ** 1.5 * N * N * ALPHA ** 4.5 / 540
    S6 = phi6.sum() - N * ALPHA ** 3 / 6 + c6 / V
    S12 = phi12.sum() - N * ALPHA ** 6 / 720 + c12 / V
    if not grad:
        return S6, S12
    d6 = -ALPHA * e * x * x / 2 / s3 - 3 * phi6 / s
    d12 = -ALPHA * e * x ** 5 / 120 / s6 - 6 * phi12 / s
    HinvT = np.linalg.inv(H).T
    out = []
    for w, c in ((d6, c6), (d12, c12)):
        gH = 2 * (d * w[:, None]).T @ r - (c / V) * HinvT
        gr = 2 * w[:, None] * (r @ H.T)
        gF = np.zeros_like(F)
        np.add.at(gF, jj, gr)
        np.add.at(gF, ii, -gr)
        out.append((gH, gF))
    return S6, S12, out


def energy(H, F, grad=True):
    """E* = -A6^2/A12 after rescaling H to volume N * V0, with gradient w.r.t. unscaled H and F."""
    N = len(F)
    V = abs(np.linalg.det(H))
    lam = (N * V0 / V) ** (1 / 3)
    He = lam * H
    if len(shifts(He, math.sqrt(RC2))) * N * N > 2e7:  # nearly flat cell: reject the trial step
        return 1.0 if not grad else (1.0, np.zeros((3, 3)), np.zeros_like(F))
    if not grad:
        S6, S12 = sums(He, F, False)
        return -(S6 / (2 * N)) ** 2 / (S12 / (2 * N))
    S6, S12, ((gH6, gF6), (gH12, gF12)) = sums(He, F)
    A6, A12 = S6 / (2 * N), S12 / (2 * N)
    E = -A6 * A6 / A12
    a, b = -2 * A6 / A12 / (2 * N), A6 * A6 / A12 ** 2 / (2 * N)
    gHe = a * gH6 + b * gH12
    gF = a * gF6 + b * gF12
    gH = lam * gHe - (lam / 3) * np.sum(gHe * H) * np.linalg.inv(H).T
    return E, gH, gF


def reduce_cell(H, F):
    """Greedy lattice reduction of the rows of H; positions re-expressed and wrapped into [0, 1)."""
    T = np.eye(3)
    B = H.copy()
    for _ in range(100):
        changed = False
        order = np.argsort(np.einsum("ij,ij->i", B, B))
        B, T = B[order], T[order]
        for i in range(3):
            for j in range(3):
                if i == j:
                    continue
                k = round(float(B[i] @ B[j] / (B[j] @ B[j])))
                if k:
                    B[i] -= k * B[j]
                    T[i] -= k * T[j]
                    changed = True
        for sgn in itertools.product((-1, 1), repeat=2):
            c = B[2] + sgn[0] * B[0] + sgn[1] * B[1]
            if c @ c < B[2] @ B[2] - 1e-12:
                B[2] = c
                T[2] += sgn[0] * T[0] + sgn[1] * T[1]
                changed = True
        if not changed:
            break
    if np.linalg.det(B) < 0:
        B[2] *= -1
        T[2] *= -1
    F2 = F @ np.linalg.inv(T)
    F2 = F2 - F2[0]
    return B, F2 - np.floor(F2 + 1e-12)


def relax(H, F, rounds=40, gtol=1e-11):
    """L-BFGS-B rounds; in each round the cell entries stay within 0.25 * (N V0)^(1/3) of the reduced
    starting cell and fractional positions within 0.5, so that trial steps cannot flatten the cell."""
    N = len(F)
    box = 0.25 * (N * V0) ** (1 / 3)

    def fun(x):
        Hx = x[:9].reshape(3, 3)
        Fx = np.vstack([np.zeros(3), x[9:].reshape(N - 1, 3)])
        E, gH, gF = energy(Hx, Fx)
        return E, np.concatenate([gH.ravel(), gF[1:].ravel()])

    E_old, nev = None, 0
    for _ in range(rounds):
        H, F = reduce_cell(H, F)
        V = abs(np.linalg.det(H))
        H = H * (N * V0 / V) ** (1 / 3)
        x0 = np.concatenate([H.ravel(), F[1:].ravel()])
        width = np.concatenate([np.full(9, box), np.full(3 * N - 3, 0.5)])
        res = minimize(fun, x0, jac=True, method="L-BFGS-B", bounds=list(zip(x0 - width, x0 + width)),
                       options={"maxiter": 3000, "gtol": gtol, "ftol": 1e-15, "maxcor": 30})
        nev += res.nfev
        H = res.x[:9].reshape(3, 3)
        F = np.vstack([np.zeros(3), res.x[9:].reshape(N - 1, 3)])
        active = np.any(np.abs(res.x - x0) > width - 1e-9)
        if not active and E_old is not None and abs(E_old - res.fun) < 1e-13:
            break
        E_old = res.fun
    H, F = reduce_cell(H, F)
    H = H * (N * V0 / abs(np.linalg.det(H))) ** (1 / 3)
    E, gH, gF = energy(H, F)
    return E, H, F, nev, float(np.abs(np.concatenate([gH.ravel(), gF[1:].ravel()])).max())


def min_dist(H, F):
    n = shifts(H, 1.5)
    D = F[None, :, None, :] - F[:, None, None, :] + n[None, None, :, :]
    s = np.einsum("ijmk,ijmk->ijm", D @ H, D @ H)
    return math.sqrt(s[s > 1e-12].min())


def random_start(N, rng):
    """Random cell (lengths and angles) of volume 1.3 * N * V0 and uniform random positions with
    minimum distance at least 0.75 (up to 1000 tries per atom), as in random structure searching."""
    while True:
        ang = np.radians(rng.uniform(60, 120, 3))
        ca, cb, cg = np.cos(ang)
        vol_factor = 1 - ca ** 2 - cb ** 2 - cg ** 2 + 2 * ca * cb * cg
        if vol_factor > 0.2:
            break
    lens = rng.uniform(0.6, 1.4, 3)
    a, b, c = lens
    al, be, ga = ang
    H = np.array([[a, 0, 0], [b * math.cos(ga), b * math.sin(ga), 0],
                  [c * math.cos(be), c * (math.cos(al) - math.cos(be) * math.cos(ga)) / math.sin(ga), 0]])
    H[2, 2] = math.sqrt(max(c * c - H[2, 0] ** 2 - H[2, 1] ** 2, 1e-6))
    H *= (1.3 * N * V0 / abs(np.linalg.det(H))) ** (1 / 3)
    n = shifts(H, 1.0)
    F = [np.zeros(3)]
    for _ in range(N - 1):
        for _ in range(1000):
            f = rng.random(3)
            D = np.array(F)[:, None, :] - f[None, None, :] + n[None, :, :]
            if np.einsum("ijk,ijk->ij", D @ H, D @ H).min() > 0.75 ** 2:
                break
        F.append(f)
    return H, np.array(F)


def polytypes(L):
    """Hagg sequences (+1/-1 layer shifts) of exact period L, one per class under cyclic shift,
    reversal-with-negation and negation."""
    seen, out = set(), []
    for seq in itertools.product((1, -1), repeat=L):
        if any(L % p == 0 and seq == seq[p:] + seq[:p] for p in range(1, L)):
            continue
        orbit = set()
        for t in (seq, tuple(-x for x in reversed(seq))):
            for u in (t, tuple(-x for x in t)):
                for k in range(L):
                    orbit.add(u[k:] + u[:k])
        key = min(orbit)
        if key not in seen:
            seen.add(key)
            out.append(key)
    return out


def polytype_cell(seq):
    """Primitive cell with one atom per layer: a1, a2 in-plane (a = 1), a3 = L h z + t * (a1 + a2) / 3."""
    L = len(seq)
    h = math.sqrt(2 / 3)
    a1, a2 = np.array([1.0, 0, 0]), np.array([0.5, math.sqrt(3) / 2, 0])
    delta = (a1 + a2) / 3
    pos, p = [], 0
    for k in range(L):
        pos.append(p * delta + np.array([0, 0, k * h]))
        p += seq[k]
    a3 = np.array([0, 0, L * h]) + (p % 3) * delta
    H = np.array([a1, a2, a3])
    F = np.array(pos) @ np.linalg.inv(H)
    return H, F - np.floor(F + 1e-12)


def record(tag, E, H, F, nev, g, t0, **kw):
    out = dict(tag=tag, N=len(F), E=E, gmax=g, nfev=nev, sec=round(time.time() - t0, 2),
               dmin=min_dist(H, F), H=H.round(12).tolist(), F=F.round(12).tolist())
    out.update(kw)
    print(json.dumps(out), flush=True)


def main():
    mode = sys.argv[1]
    if mode == "random":
        N, starts, seed = map(int, sys.argv[2:5])
        rng = np.random.default_rng(seed)
        for k in range(starts):
            t0 = time.time()
            H, F = random_start(N, rng)
            E, H, F, nev, g = relax(H, F)
            record("random", E, H, F, nev, g, t0, seed=seed, start=k)
    elif mode == "polytype":
        Lmin, Lmax, reps, seed = map(int, sys.argv[2:6])
        part, parts = map(int, sys.argv[6:8]) if len(sys.argv) > 7 else (0, 1)
        rng = np.random.default_rng(seed + part)
        for L in range(Lmin, Lmax + 1):
            for seq in polytypes(L)[part::parts]:
                for rep in range(reps):
                    t0 = time.time()
                    H, F = polytype_cell(seq)
                    if rep:  # random strain and displacements to allow symmetry breaking
                        H = H @ (np.eye(3) + rng.normal(0, 0.01, (3, 3)))
                        F = F + rng.normal(0, 0.02, F.shape) / np.linalg.norm(H, axis=1)
                    E, H, F, nev, g = relax(H, F)
                    record("polytype", E, H, F, nev, g, t0, seq="".join("+" if x > 0 else "-" for x in seq), rep=rep, seed=seed)
    elif mode == "count":
        print([len(polytypes(L)) for L in range(1, int(sys.argv[2]) + 1)])


if __name__ == "__main__":
    main()
