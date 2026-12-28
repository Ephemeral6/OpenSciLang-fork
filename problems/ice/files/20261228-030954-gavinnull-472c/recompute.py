"""Independent recomputation of rigid TIP4P-family energies, rigid-body forces and CHILL+ ice cores.

Usage: python recompute.py DATA_DIR  -> prints one JSON line per structure, then control results.
Own implementation (numpy, scipy.special for complex Y_lm); does not import water.py.
"""
import json, sys, math
from pathlib import Path
import numpy as np
from scipy.special import sph_harm_y

KE = 1389.3526          # kJ/mol * A / e^2, as in the topic model table
KB = 0.00831446262      # kJ/mol/K
OH, HOH = 0.9572, math.radians(104.52)


def lj_from(eps_k, sigma):
    e = eps_k * KB
    return 4 * e * sigma ** 12, 4 * e * sigma ** 6


MODELS = {
    "tip4p": (0.52, 0.15, 600000 * 4.184, 610 * 4.184),
    "tip4p-2005": (0.5564, 0.1546) + lj_from(93.2, 3.1589),
    "tip4p-ice": (0.5897, 0.1577) + lj_from(106.1, 3.1668),
}


def read_xyz(path):
    lines = Path(path).read_text(encoding="utf-8").splitlines()
    n = int(lines[0]); comment = lines[1]
    xyz = np.array([[float(v) for v in l.split()[1:4]] for l in lines[2:2 + n]])
    names = [l.split()[0] for l in lines[2:2 + n]]
    assert names == ["O", "H", "H"] * (n // 3), path
    model = "tip4p"
    for w in comment.split():
        if w.startswith("model="):
            model = w[6:]
    return model, xyz.reshape(-1, 3, 3)


def rigidify(m):
    o = m[:, 0]
    u = m[:, 1] - o; u /= np.linalg.norm(u, axis=1)[:, None]
    v = m[:, 2] - o; v /= np.linalg.norm(v, axis=1)[:, None]
    z = u + v; z /= np.linalg.norm(z, axis=1)[:, None]
    x = u - v; x /= np.linalg.norm(x, axis=1)[:, None]
    c, s = OH * math.cos(HOH / 2), OH * math.sin(HOH / 2)
    new = np.stack([o, o + c * z + s * x, o + c * z - s * x], axis=1)
    return new, np.abs(np.linalg.norm(new - m, axis=2)).max()


def energy_forces(m, model):
    q, d, A, C = MODELS[model]
    o = m[:, 0]
    z = m[:, 1] + m[:, 2] - 2 * o; z /= np.linalg.norm(z, axis=1)[:, None]
    M = o + d * z
    n = len(m)
    # LJ between O
    r = o[:, None, :] - o[None, :, :]
    r2 = (r ** 2).sum(-1); np.fill_diagonal(r2, np.inf)
    inv6 = r2 ** -3
    elj = 0.5 * (A * inv6 ** 2 - C * inv6).sum()
    g = (12 * A * inv6 ** 2 - 6 * C * inv6) / r2
    fO = (g[:, :, None] * r).sum(1)
    # charges: sites H1, H2, M
    S = np.stack([m[:, 1], m[:, 2], M], axis=1)         # n,3,3
    Q = np.array([q, q, -2 * q])
    P = S.reshape(-1, 3); QQ = np.tile(Q, n); mol = np.repeat(np.arange(n), 3)
    rr = P[:, None, :] - P[None, :, :]
    d2 = (rr ** 2).sum(-1)
    same = mol[:, None] == mol[None, :]
    d2[same] = np.inf
    dist = np.sqrt(d2)
    pe = KE * QQ[:, None] * QQ[None, :] / dist
    ec = 0.5 * pe.sum()
    fs = ((pe / d2)[:, :, None] * rr).sum(1).reshape(n, 3, 3)
    # rigid-body force and torque about O
    F = fO + fs.sum(1)
    T = np.cross(S - o[:, None, :], fs).sum(1)
    return elj + ec, F, T


def ylm3(vecs):
    v = vecs / np.linalg.norm(vecs, axis=1)[:, None]
    theta = np.arccos(np.clip(v[:, 2], -1, 1))
    phi = np.arctan2(v[:, 1], v[:, 0])
    return np.stack([sph_harm_y(3, mm, theta, phi) for mm in range(-3, 4)], axis=1)  # k,7


def chill(o, strict):
    n = len(o)
    D = np.linalg.norm(o[:, None] - o[None], axis=-1); np.fill_diagonal(D, np.inf)
    near = []
    for i in range(n):
        idx = [j for j in np.argsort(D[i], kind="stable") if D[i, j] < 3.5]
        near.append(idx if strict else idx[:4])
    q3 = np.zeros((n, 7), complex)
    for i in range(n):
        if near[i]:
            q3[i] = ylm3(o[near[i]] - o[i]).sum(0)
    kind = []
    for i in range(n):
        if len(near[i]) != 4 if strict else len(near[i]) < 4:
            kind.append(""); continue
        st = ec = 0
        for j in near[i]:
            a, b = q3[i], q3[j]
            den = math.sqrt((abs(a) ** 2).sum() * (abs(b) ** 2).sum())
            c = (a * b.conj()).sum().real / den if den > 1e-12 else 0.0
            st += c <= -0.8; ec += -0.35 <= c <= 0.25
        kind.append("Ic" if st == 4 else "Ih" if (st, ec) == (3, 1) else "")
    ice = [i for i in range(n) if kind[i]]
    adj = {i: set() for i in ice}
    for i in ice:
        for j in near[i]:
            if kind[j]:
                adj[i].add(j); adj[j].add(i)
    best, seen = 0, set()
    for i in ice:
        if i in seen:
            continue
        stack, size = [i], 0; seen.add(i)
        while stack:
            a = stack.pop(); size += 1
            for b in adj[a]:
                if b not in seen:
                    seen.add(b); stack.append(b)
        best = max(best, size)
    return best, kind.count("Ih"), kind.count("Ic")


def analyse(path, root):
    model, m = read_xyz(path)
    m, shift = rigidify(m)
    e, F, T = energy_forces(m, model)
    cd, ih, ic = chill(m[:, 0], False)
    cs, _, _ = chill(m[:, 0], True)
    return {"file": path.relative_to(root).as_posix(), "model": model, "n": len(m), "E": e,
            "Fmax": float(np.abs(F).max()), "Tmax": float(np.abs(T).max()), "shift": float(shift),
            "core_default": cd, "Ih": ih, "Ic": ic, "core_strict": cs}


def lattice(kind, reps):
    if kind == "Ic":
        a0 = 2.76 * 4 / math.sqrt(3)  # cubic diamond lattice constant for O-O 2.76
        base = np.array([[0, 0, 0], [0, .5, .5], [.5, 0, .5], [.5, .5, 0]])
        basis = np.vstack([base, base + .25]) * a0
        cell = np.eye(3) * a0
    else:
        aa = 2.76 * math.sqrt(8 / 3); cc = aa * math.sqrt(8 / 3)
        cell = np.array([[aa, 0, 0], [aa / 2, aa * math.sqrt(3) / 2, 0], [0, 0, cc]])
        frac = np.array([[1/3, 1/3, 0.0], [2/3, 2/3, 0.5], [1/3, 1/3, 0.375], [2/3, 2/3, 0.875]])  # wurtzite, u = 3/8
        basis = frac @ cell
    pts = [basis + i * cell[0] + j * cell[1] + k * cell[2] for i in range(reps) for j in range(reps) for k in range(reps)]
    return np.vstack(pts)


def controls():
    out = {}
    rng = np.random.default_rng(1)
    a, b = rng.normal(size=(2, 3)); a /= np.linalg.norm(a); b /= np.linalg.norm(b)
    lhs = (ylm3(a[None])[0] * ylm3(b[None])[0].conj()).sum().real
    x = a @ b
    out["C1_addition_theorem_err"] = abs(lhs - 7 / (4 * math.pi) * (5 * x ** 3 - 3 * x) / 2)
    for kind in ("Ih", "Ic"):
        o = lattice(kind, 4)
        dmin = np.sort(np.linalg.norm(o[:, None] - o[None], axis=-1), axis=1)[:, 1].min()
        core, ih, ic = chill(o, False)
        out[f"C3_{kind}_lattice"] = {"N": len(o), "min_OO": round(float(dmin), 4), "core": core, "Ih": ih, "Ic": ic}
        rng = np.random.default_rng(2)
        core2, ih2, ic2 = chill(o + rng.normal(scale=0.4, size=o.shape), False)
        out[f"N_{kind}_lattice_noise0.4"] = {"core": core2, "Ih": ih2, "Ic": ic2}
    return out


def fd_check(path):
    model, m = read_xyz(path)
    m, _ = rigidify(m)
    e0, F, T = energy_forces(m, model)
    h = 1e-5; res = []
    for k in range(3):
        mp = m.copy(); mp[5] += h * np.eye(3)[k]
        mm = m.copy(); mm[5] -= h * np.eye(3)[k]
        res.append((-(energy_forces(mp, model)[0] - energy_forces(mm, model)[0]) / (2 * h), F[5, k]))
    ms = m.copy(); ms[5] += 0.1 * np.array([1.0, 0, 0])
    e1, F1, _ = energy_forces(ms, model)
    return {"fd_vs_analytic_mol5": res, "neg_shift0.1_dE": e1 - e0, "neg_shift0.1_Fmax": float(np.abs(F1).max())}


if __name__ == "__main__":
    root = Path(sys.argv[1])
    files = sorted(root.glob("*.xyz")) + sorted((root / "r2").glob("*.xyz"))
    for f in files:
        print(json.dumps(analyse(f, root)))
    print("CONTROLS", json.dumps(controls(), default=float))
    print("FD", json.dumps(fd_check(root / "tip4p-n150-noice.xyz"), default=float))
