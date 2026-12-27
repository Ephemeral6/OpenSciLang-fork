#!/usr/bin/env python3
"""Independent check: lower TIP4P water-cluster energy by changing only hydrogen orientations.

Written from scratch for this verification (numpy + scipy). The O frame is kept: every trial move
re-orients molecules (no O is moved by the move itself); afterwards all molecules relax rigidly
(L-BFGS over translations + rotation vectors). Basin-hopping Metropolis over relaxed minima.

usage: hreorient.py START.xyz OUTPREFIX --seed S --minutes M [--kt 1.0] [--want ice|noice|any]
"""
import argparse, math, sys, time
import numpy as np
from scipy.optimize import minimize

OH, ANG, KC = 0.9572, math.radians(104.52), 1389.3526
Q, D, A12, C6 = 0.52, 0.15, 2510400.0, 2552.24          # TIP4P (Jorgensen 1983)
CZ, SX = OH * math.cos(ANG / 2), OH * math.sin(ANG / 2)
BODY = np.array([[SX, 0, CZ], [-SX, 0, CZ], [0, 0, D]])  # H1, H2, M in body frame (x in plane, z bisector)
QS = np.array([Q, Q, -2 * Q])


def read_xyz(path):
    L = open(path, encoding="utf-8").read().split("\n")
    n = int(L[0]); a = np.array([[float(v) for v in r.split()[1:4]] for r in L[2:2 + n]])
    return a.reshape(-1, 3, 3)


def write_xyz(path, mols, comment):
    rows = [f"{s} {p[0]:.10f} {p[1]:.10f} {p[2]:.10f}" for m in mols for s, p in zip("OHH", m)]
    open(path, "w", encoding="utf-8").write("\n".join([str(3 * len(mols)), comment] + rows) + "\n")


def frame_from_h(o, h1, h2):
    u, v = h1 - o, h2 - o
    u /= np.linalg.norm(u); v /= np.linalg.norm(v)
    z = u + v; z /= np.linalg.norm(z)
    x = u - v; x -= z * (x @ z); x /= np.linalg.norm(x)
    return np.stack([x, np.cross(z, x), z], axis=1)       # columns = body axes


def to_rigid(mols):
    O = mols[:, 0].copy()
    R = np.stack([frame_from_h(m[0], m[1], m[2]) for m in mols])
    return O, R


def atoms(O, R):
    s = O[:, None, :] + np.einsum("nij,kj->nki", R, BODY)  # (N,3,3): H1,H2,M
    return s


def mols_of(O, R):
    s = atoms(O, R)
    return np.concatenate([O[:, None], s[:, :2]], axis=1)


def energy_forces(O, R):
    N = len(O)
    S = atoms(O, R).reshape(-1, 3)
    qq = np.tile(QS, N)
    mol = np.repeat(np.arange(N), 3)
    d = S[:, None, :] - S[None, :, :]
    r2 = (d * d).sum(-1)
    mask = mol[:, None] != mol[None, :]
    r2s = np.where(mask, r2, 1.0)
    inv = np.where(mask, 1 / np.sqrt(r2s), 0.0)
    e = KC * qq[:, None] * qq[None, :] * inv
    E = 0.5 * e.sum()
    fs = ((e * inv * inv)[:, :, None] * d).sum(1)          # force on each site
    do = O[:, None] - O[None]
    ro2 = (do * do).sum(-1); np.fill_diagonal(ro2, 1.0)
    r6 = 1 / ro2 ** 3; np.fill_diagonal(r6, 0.0)
    E += 0.5 * (A12 * r6 * r6 - C6 * r6).sum()
    g = (12 * A12 * r6 * r6 - 6 * C6 * r6) / ro2
    fo = (g[:, :, None] * do).sum(1)
    fs = fs.reshape(N, 3, 3)
    F = fo + fs.sum(1)
    T = np.cross(S.reshape(N, 3, 3) - O[:, None], fs).sum(1)
    return E, F, T


def expmap(w):
    th = np.linalg.norm(w, axis=1)[:, None, None]
    K = np.zeros((len(w), 3, 3))
    K[:, 0, 1], K[:, 0, 2], K[:, 1, 2] = -w[:, 2], w[:, 1], -w[:, 0]
    K = K - K.transpose(0, 2, 1)
    ths = np.where(th < 1e-8, 1.0, th)
    a = np.where(th < 1e-8, 1.0, np.sin(ths) / ths)
    b = np.where(th < 1e-8, 0.5, (1 - np.cos(ths)) / ths ** 2)
    c = np.where(th < 1e-8, 1 / 6, (ths - np.sin(ths)) / ths ** 3)
    I = np.eye(3)[None]
    return I + a * K + b * K @ K, I + b * K + c * K @ K, K   # exp, left Jacobian


def relax(O, R, gtol=1e-3, maxiter=5000):
    N = len(O)

    def f(x):
        t, w = x[:3 * N].reshape(N, 3), x[3 * N:].reshape(N, 3)
        Ew, J, _ = expmap(w)
        E, F, T = energy_forces(O + t, Ew @ R)
        gw = -np.einsum("nji,nj->ni", J, T)
        return E, np.concatenate([-F.ravel(), gw.ravel()])
    for _ in range(20):
        r = minimize(f, np.zeros(6 * N), jac=True, method="L-BFGS-B",
                     options={"maxiter": maxiter, "gtol": gtol, "ftol": 1e-15, "maxcor": 20})
        t, w = r.x[:3 * N].reshape(N, 3), r.x[3 * N:].reshape(N, 3)
        O, R = O + t, expmap(w)[0] @ R
        E, F, T = energy_forces(O, R)
        if max(np.abs(F).max(), np.abs(T).max()) < gtol:
            break
    return O, R, E, max(np.abs(F).max(), np.abs(T).max())


# ---------- hydrogen-bond graph and moves ----------

def hbonds(O, R):
    """(donor, h index, acceptor) with O-O < 3.5 and O-H...O > 150 deg (water.py criterion)."""
    H = atoms(O, R)[:, :2]
    out = []
    dOO = np.linalg.norm(O[:, None] - O[None], axis=-1)
    for i in range(len(O)):
        for k in range(2):
            a = O[i] - H[i, k]; a /= np.linalg.norm(a)
            b = O - H[i, k]; b /= np.linalg.norm(b, axis=1)[:, None]
            ok = np.where((dOO[i] < 3.5) & (b @ a < -math.cos(math.radians(30))))[0]
            for j in ok:
                if j != i:
                    out.append((i, k, j))
    return out


def unit(v):
    return v / np.linalg.norm(v)


def dangling_dir(O, i, fixed, nbr):
    """A free H direction for molecule i, ~104.5 deg from the fixed H direction, pointing away from neighbours."""
    best, bv = None, 1e9
    p = unit(np.cross(fixed, [0.3, 0.5, 0.8]))
    q = np.cross(fixed, p)
    for ang in np.linspace(0, 2 * math.pi, 36, endpoint=False):
        v = math.cos(ANG) * fixed + math.sin(ANG) * (math.cos(ang) * p + math.sin(ang) * q)
        score = sum(v @ unit(O[j] - O[i]) for j in nbr)
        if score < bv:
            best, bv = v, score
    return best


def orient(O, i, d1, d2):
    return frame_from_h(np.zeros(3), d1, d2)


def hdirs(O, R, i):
    s = atoms(O[i:i + 1], R[i:i + 1])[0]
    return [unit(s[0] - O[i]), unit(s[1] - O[i])]


def move(O, R, rng, nbrs, only_loop=False):
    """Return a new R (O unchanged) and the move name, or None."""
    N = len(O)
    B = hbonds(O, R)
    out = {}
    for i, k, j in B:
        out.setdefault(i, {})[k] = j
    ins = {}
    for i, k, j in B:
        ins.setdefault(j, []).append((i, k))
    R2 = R.copy()
    u = 0.0 if only_loop else rng.random()
    if u < 0.4:                                     # reverse a directed hydrogen-bond loop
        v = int(rng.integers(N)); path, seen = [], {}
        while v not in seen:
            if v not in out:
                return None
            seen[v] = len(path); path.append(v)
            k = rng.choice(list(out[v].keys())); v = out[v][k]
        cyc = path[seen[v]:]
        if len(cyc) < 3:
            return None
        L = len(cyc)
        for idx, a in enumerate(cyc):
            nxt, prv = cyc[(idx + 1) % L], cyc[idx - 1]
            ks = [k for k, j in out[a].items() if j == nxt]
            if not ks:
                return None
            k = ks[0]
            dirs = hdirs(O, R, a)
            dirs[k] = unit(O[prv] - O[a])
            R2[a] = orient(O, a, dirs[0], dirs[1])
        return R2, f"loop{L}"
    if u < 0.8:                                      # reverse an open chain ending at a dangling H
        cand = [i for i in range(N) if len(out.get(i, {})) < 2 and i in ins]
        if not cand:
            return None
        a = int(rng.choice(cand)); kfree = [k for k in (0, 1) if k not in out.get(a, {})][0]
        chain, cur = [a], a
        length = int(rng.integers(1, 9))
        for _ in range(length):
            dn = [(i, k) for i, k in ins.get(cur, []) if i not in chain]
            if not dn:
                break
            cur = dn[int(rng.integers(len(dn)))][0]
            chain.append(cur)
        if len(chain) < 2:
            return None
        # a now donates to chain[1] with its free H; chain[m] donates to chain[m+1] instead of chain[m-1];
        # the last one loses its donation to chain[-2] and gets a dangling H.
        dirs = hdirs(O, R, a); dirs[kfree] = unit(O[chain[1]] - O[a]); R2[a] = orient(O, a, *dirs)
        for m in range(1, len(chain)):
            c = chain[m]
            k = [k for k, j in out[c].items() if j == chain[m - 1]][0]
            dirs = hdirs(O, R, c)
            if m + 1 < len(chain):
                dirs[k] = unit(O[chain[m + 1]] - O[c])
            else:
                dirs[k] = dangling_dir(O, c, dirs[1 - k], nbrs[c])
            R2[c] = orient(O, c, *dirs)
        return R2, f"chain{len(chain)}"
    # re-orient one molecule towards two random targets among its neighbours / a dangling direction
    i = int(rng.integers(N))
    targets = [unit(O[j] - O[i]) for j in nbrs[i]]
    if not targets:
        return None
    rng.shuffle(targets)
    d1 = targets[0]
    if len(targets) > 1 and rng.random() < 0.6:
        d2 = targets[1]
    else:
        d2 = dangling_dir(O, i, d1, nbrs[i])
    if d1 @ d2 > 0.2 or d1 @ d2 < -0.9:
        return None
    R2[i] = orient(O, i, d1, d2)
    return R2, "single"


def core_size(mols):
    sys.path.insert(0, ARGS_DIR)
    import water
    return len(water.ice([[list(map(float, p)) for p in m] for m in mols])[1])


def main():
    global ARGS_DIR
    ap = argparse.ArgumentParser()
    ap.add_argument("start"); ap.add_argument("out")
    ap.add_argument("--seed", type=int, default=0); ap.add_argument("--minutes", type=float, default=10)
    ap.add_argument("--kt", type=float, default=1.0); ap.add_argument("--want", default="any")
    ap.add_argument("--waterdir", default=".")
    a = ap.parse_args(); ARGS_DIR = a.waterdir
    rng = np.random.default_rng(a.seed)
    O0, R0 = to_rigid(read_xyz(a.start))
    O, R, E, fmax = relax(O0, R0, gtol=1e-4)
    E0 = E
    dOO = np.linalg.norm(O[:, None] - O[None], axis=-1)
    nbrs = [list(np.where((dOO[i] < 3.3) & (np.arange(len(O)) != i))[0]) for i in range(len(O))]
    best = (E, O, R)
    print(f"start relaxed E={E:.4f} fmax={fmax:.2e} core={core_size(mols_of(O, R))}", flush=True)
    t0, step, acc = time.time(), 0, 0
    while time.time() - t0 < 60 * a.minutes:
        step += 1
        mv = move(O, R, rng, nbrs)
        if mv is None:
            continue
        R2, name = mv
        O2, R2, E2, f2 = relax(O.copy(), R2, gtol=1e-2)
        if E2 < E or rng.random() < math.exp(-(E2 - E) / a.kt):
            O, R, E = O2, R2, E2; acc += 1
            dOO = np.linalg.norm(O[:, None] - O[None], axis=-1)
            nbrs = [list(np.where((dOO[i] < 3.3) & (np.arange(len(O)) != i))[0]) for i in range(len(O))]
        if E2 < best[0] - 1e-3:
            Ot, Rt, Et, ft = relax(O2.copy(), R2.copy(), gtol=1e-4)
            c = core_size(mols_of(Ot, Rt))
            okc = a.want == "any" or (a.want == "ice") == (c >= 10)
            rms = float(np.sqrt(((Ot - O0) ** 2).sum(1).mean()))
            print(f"t={time.time()-t0:7.1f}s step {step} {name} E={Et:.4f} core={c} ORMSD={rms:.3f} {'BEST' if okc and Et < best[0] else 'skip'}", flush=True)
            if okc and Et < best[0]:
                best = (Et, Ot, Rt)
                write_xyz(a.out + ".xyz", mols_of(Ot, Rt), f"model=tip4p E={Et:.6f} start={a.start.split('/')[-1]} seed={a.seed}")
    print(f"done steps={step} accepted={acc} start={E0:.4f} best={best[0]:.4f} lowering={E0-best[0]:.4f}", flush=True)


if __name__ == "__main__":
    main()
