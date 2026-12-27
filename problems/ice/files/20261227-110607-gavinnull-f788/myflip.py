"""Independent hydrogen-bond reorientation search for rigid TIP4P water clusters (written for this verification).

Oxygen network fixed (only relaxation moves the O atoms). Moves: reverse a directed H-bond cycle, or reverse a
directed H-bond path that starts at a molecule with a free OH and ends by leaving a free OH. Greedy: a move is kept
if the relaxed energy is lower by more than 1e-3 kJ/mol; for the ice class it must also keep a CHILL+ core >= 10.

usage: myflip.py START.xyz OUT_PREFIX SEED SECONDS ice|noice
       myflip.py --test START.xyz
"""
import json, sys, time
import numpy as np
from scipy.optimize import minimize

Q, DM, A12, C6, KC = 0.52, 0.15, 2510400.0, 2552.24, 1389.3526
OH, ANG = 0.9572, np.radians(104.52)
LOCAL = np.array([[OH * np.sin(ANG / 2), 0, OH * np.cos(ANG / 2)],
                  [-OH * np.sin(ANG / 2), 0, OH * np.cos(ANG / 2)],
                  [0, 0, DM]])
CHG = np.array([Q, Q, -2 * Q])


def load(path):
    rows = open(path, encoding="utf-8").read().splitlines()
    n = int(rows[0])
    return np.array([[float(v) for v in r.split()[1:4]] for r in rows[2:2 + n]]).reshape(-1, 3, 3)


def frame(o, h1, h2):
    u, v = (h1 - o) / np.linalg.norm(h1 - o), (h2 - o) / np.linalg.norm(h2 - o)
    z = (u + v) / np.linalg.norm(u + v)
    x = u - v
    x -= (x @ z) * z
    x /= np.linalg.norm(x)
    return np.column_stack([x, np.cross(z, x), z])


def from_atoms(m):
    return m[:, 0].copy(), np.array([frame(*mol) for mol in m])


def atoms(O, R):
    hs = np.einsum('nij,sj->nsi', R, LOCAL[:2])
    return np.concatenate([O[:, None], O[:, None] + hs], axis=1)


def energy_forces(O, R):
    n = len(O)
    S = O[:, None] + np.einsum('nij,sj->nsi', R, LOCAL)  # (n,3,3) H1 H2 M
    s = S.reshape(-1, 3)
    q = np.tile(CHG, n)
    mol = np.repeat(np.arange(n), 3)
    d = s[:, None] - s[None]
    r2 = (d ** 2).sum(-1)
    same = mol[:, None] == mol[None]
    r2[same] = 1.0
    inv = 1 / np.sqrt(r2)
    qq = KC * q[:, None] * q[None] * inv
    qq[same] = 0
    e = 0.5 * qq.sum()
    fs = ((qq * inv * inv)[:, :, None] * d).sum(1).reshape(n, 3, 3)
    do = O[:, None] - O[None]
    ro2 = (do ** 2).sum(-1)
    np.fill_diagonal(ro2, 1.0)
    i6 = 1 / ro2 ** 3
    lj = A12 * i6 * i6 - C6 * i6
    np.fill_diagonal(lj, 0)
    e += 0.5 * lj.sum()
    g = (12 * A12 * i6 * i6 - 6 * C6 * i6) / ro2
    np.fill_diagonal(g, 0)
    fo = (g[:, :, None] * do).sum(1)
    ftot = fo + fs.sum(1)
    torque = np.cross(S - O[:, None], fs).sum(1)
    return e, ftot, torque


def skew(w):
    W = np.zeros(w.shape[:-1] + (3, 3))
    W[..., 0, 1], W[..., 0, 2], W[..., 1, 2] = -w[..., 2], w[..., 1], -w[..., 0]
    W[..., 1, 0], W[..., 2, 0], W[..., 2, 1] = w[..., 2], -w[..., 1], w[..., 0]
    return W


def expmap(w):
    th = np.linalg.norm(w, axis=-1)[..., None, None]
    W = skew(w)
    small = th < 1e-8
    ths = np.where(small, 1.0, th)
    a = np.where(small, 1.0, np.sin(ths) / ths)
    b = np.where(small, 0.5, (1 - np.cos(ths)) / ths ** 2)
    return np.eye(3) + a * W + b * W @ W


def jleft(w):
    th = np.linalg.norm(w, axis=-1)[..., None, None]
    W = skew(w)
    small = th < 1e-8
    ths = np.where(small, 1.0, th)
    b = np.where(small, 0.5, (1 - np.cos(ths)) / ths ** 2)
    c = np.where(small, 1 / 6, (ths - np.sin(ths)) / ths ** 3)
    return np.eye(3) + b * W + c * W @ W


def relax(O0, R0, tol=1e-4, rounds=6):
    n = len(O0)
    O, R = O0.copy(), R0.copy()
    for _ in range(rounds):
        def f(x):
            t, w = x[:3 * n].reshape(n, 3), x[3 * n:].reshape(n, 3)
            Rn = expmap(w) @ R
            e, F, T = energy_forces(O + t, Rn)
            gw = -np.einsum('nji,nj->ni', jleft(w), T)
            return e, np.concatenate([-F.ravel(), gw.ravel()])
        res = minimize(f, np.zeros(6 * n), jac=True, method='L-BFGS-B',
                       options={'maxiter': 3000, 'gtol': tol * 0.5, 'ftol': 1e-15, 'maxcor': 30})
        t, w = res.x[:3 * n].reshape(n, 3), res.x[3 * n:].reshape(n, 3)
        O, R = O + t, expmap(w) @ R
        e, F, T = energy_forces(O, R)
        gmax = max(np.abs(F).max(), np.abs(T).max())
        if gmax < tol:
            break
    return O, R, e, gmax


def hbond_targets(O, R):
    """For each molecule a list of two targets: acceptor index or -1 (free OH)."""
    at = atoms(O, R)
    tg = []
    for i in range(len(O)):
        row = []
        for h in (1, 2):
            hp = at[i, h]
            dh = np.linalg.norm(O - hp, axis=1)
            dh[i] = 9
            j = int(np.argmin(dh))
            a, b = O[i] - hp, O[j] - hp
            cos = a @ b / np.linalg.norm(a) / np.linalg.norm(b)
            row.append(j if dh[j] < 2.6 and cos < -np.cos(np.radians(40)) else -1)
        tg.append(row)
    return tg


def free_direction(O, i, t1, nb, rng):
    """Unit vector at the H-O-H angle from t1, as far as possible from neighbouring O atoms."""
    t1 = t1 / np.linalg.norm(t1)
    p = np.cross(t1, [1.0, 0, 0])
    if np.linalg.norm(p) < 0.1:
        p = np.cross(t1, [0, 1.0, 0])
    p /= np.linalg.norm(p)
    q = np.cross(t1, p)
    dirs = [(O[j] - O[i]) / np.linalg.norm(O[j] - O[i]) for j in nb[i]]
    best, bd = None, -9
    for phi in np.linspace(0, 2 * np.pi, 72, endpoint=False):
        v = np.cos(ANG) * t1 + np.sin(ANG) * (np.cos(phi) * p + np.sin(phi) * q)
        score = min([np.arccos(np.clip(v @ d, -1, 1)) for d in dirs] or [np.pi])
        if score > bd:
            best, bd = v, score
    return best


def orient(O, i, targets, nb, rng, Rold):
    vs = [O[j] - O[i] for j in targets if j >= 0]
    if len(vs) == 2:
        u, v = vs[0] / np.linalg.norm(vs[0]), vs[1] / np.linalg.norm(vs[1])
    elif len(vs) == 1:
        u = vs[0] / np.linalg.norm(vs[0])
        v = free_direction(O, i, u, nb, rng)
    else:
        return Rold
    return frame(np.zeros(3), u, v)


def propose(O, R, tg, nb, rng):
    n = len(O)
    out = {i: list(t) for i, t in enumerate(tg)}
    changed = set()
    if rng.random() < 0.5:  # directed cycle
        a = int(rng.integers(n))
        path, pos = [a], {a: 0}
        while len(path) < 40:
            outs = [j for j in tg[path[-1]] if j >= 0]
            if not outs:
                return None
            j = int(rng.choice(outs))
            if j in pos:
                cyc = path[pos[j]:]
                break
            pos[j] = len(path)
            path.append(j)
        else:
            return None
        if len(cyc) < 3:
            return None
        m = len(cyc)
        for k, u in enumerate(cyc):
            nxt, prv = cyc[(k + 1) % m], cyc[k - 1]
            if prv in out[u]:
                return None
            out[u][out[u].index(nxt)] = prv
            changed.add(u)
        kind = f"cycle{m}"
    else:  # path from a free OH
        free = [i for i in range(n) if -1 in tg[i] and tg[i].count(-1) == 1]
        if not free:
            return None
        s = int(rng.choice(free))
        donors_to = {i: [j for j in range(n) if i in tg[j]] for i in range(n)}
        path = [s]
        while True:
            cand = [j for j in donors_to[path[-1]] if j not in path]
            if not cand or len(path) > 30:
                break
            path.append(int(rng.choice(cand)))
            if rng.random() < 0.35:
                break
        if len(path) < 2:
            return None
        for k, u in enumerate(path):
            new = path[k + 1] if k + 1 < len(path) else -1
            old = path[k - 1] if k > 0 else -1
            if new >= 0 and new in out[u]:
                return None
            out[u][out[u].index(old)] = new
            changed.add(u)
        if out[path[-1]].count(-1) == 2:
            return None
        kind = f"path{len(path)}"
    Rn = R.copy()
    for i in changed:
        Rn[i] = orient(O, i, out[i], nb, rng, R[i])
    return Rn, kind


def write_xyz(path, O, R, comment):
    at = atoms(O, R)
    rows = [f"{nm} {p[0]:.10f} {p[1]:.10f} {p[2]:.10f}" for m in at for nm, p in zip("OHH", m)]
    open(path, "w", encoding="utf-8").write("\n".join([str(3 * len(O)), comment] + rows) + "\n")


def core_size(O, R):
    sys.path.insert(0, __import__("os").path.dirname(__file__))
    import water
    return len(water.ice([[list(p) for p in m] for m in atoms(O, R)])[1])


def main():
    if sys.argv[1] == "--test":
        O, R = from_atoms(load(sys.argv[2]))
        e, F, T = energy_forces(O, R)
        print("energy", e)
        rng = np.random.default_rng(0)
        n = len(O)
        x0 = rng.normal(scale=0.01, size=6 * n)
        def f(x):
            t, w = x[:3 * n].reshape(n, 3), x[3 * n:].reshape(n, 3)
            e, F, T = energy_forces(O + t, expmap(w) @ R)
            return e, np.concatenate([-F.ravel(), -np.einsum('nji,nj->ni', jleft(w), T).ravel()])
        e0, g0 = f(x0)
        for k in [5, 400, 455, 700, 899]:
            h = np.zeros(6 * n); h[k] = 1e-6
            print("grad check", k, g0[k], (f(x0 + h)[0] - f(x0 - h)[0]) / 2e-6)
        t = time.time(); Or, Rr, er, gm = relax(O, R); print("relax", er, gm, time.time() - t, "s")
        return
    start, prefix, seed, seconds, cls = sys.argv[1], sys.argv[2], int(sys.argv[3]), float(sys.argv[4]), sys.argv[5]
    rng = np.random.default_rng(seed)
    O0, R0 = from_atoms(load(start))
    O, R, e, gm = relax(O0, R0)
    log = {"start": start, "seed": seed, "class": cls, "e_start_relaxed": e, "steps": []}
    t0, step = time.time(), 0
    while time.time() - t0 < seconds:
        step += 1
        tg = hbond_targets(O, R)
        d = np.linalg.norm(O[:, None] - O[None], axis=2)
        nb = [[j for j in np.argsort(d[i])[1:6] if d[i, j] < 3.4] for i in range(len(O))]
        p = propose(O, R, tg, nb, rng)
        if p is None:
            continue
        Rn, kind = p
        On, Rn, en, gmn = relax(O, Rn, tol=1e-3)
        ok = en < e - 1e-3 and np.linalg.norm(On - O0, axis=1).max() < 1.0
        if ok and cls == "ice" and core_size(On, Rn) < 10:
            ok = False
        if ok:
            On, Rn, en, gmn = relax(On, Rn, tol=1e-5)
            ok = en < e - 1e-3
        if ok:
            O, R, e = On, Rn, en
            log["steps"].append({"step": step, "t": round(time.time() - t0, 1), "kind": kind, "e": e})
            print(f"step {step} t {time.time() - t0:.0f}s accepted {kind} E {e:.4f}", flush=True)
    O, R, e, gm = relax(O, R, tol=1e-5)
    log.update(e_final=e, gmax=gm, tries=step, o_shift_max=float(np.linalg.norm(O - O0, axis=1).max()), core=core_size(O, R))
    write_xyz(prefix + ".xyz", O, R, f"model=tip4p n={len(O)} E={e:.6f} kJ/mol myflip seed={seed}")
    json.dump(log, open(prefix + ".json", "w"), indent=1)
    print("final", e, gm, "tries", step, flush=True)


if __name__ == "__main__":
    main()
