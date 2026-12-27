"""Independent re-evaluation of the structures attached to 20261226-115759-gavinnull-f546.

Own numpy implementation (does not import water.py, recheck.py or analyze.py):
rigid 4-site TIP4P-type energies and rigid-body forces, and CHILL+ with explicit real l=3 harmonics.
Usage: python icecheck.py DATA_DIR controls|all
"""
import math, re, sys, json
from pathlib import Path
import numpy as np
from scipy.optimize import minimize

COUL = 1389.3526          # kJ/mol * Angstrom / e^2, as defined in the topic's model table
KB = 0.00831446262        # kJ/mol/K
OH, HOH = 0.9572, math.radians(104.52)


def lj(sig, eps_k):
    e = 4 * eps_k * KB
    return e * sig ** 12, e * sig ** 6

MODELS = {"tip4p": (0.52, 0.15, 600000 * 4.184, 610 * 4.184),
          "tip4p-2005": (0.5564, 0.1546) + lj(3.1589, 93.2),
          "tip4p-ice": (0.5897, 0.1577) + lj(3.1668, 106.1)}


def read_xyz(path):
    lines = Path(path).read_text(encoding="utf-8").splitlines()
    n = int(lines[0]); xyz = []; el = []
    for l in lines[2:2 + n]:
        w = l.split(); el.append(w[0]); xyz.append([float(x) for x in w[1:4]])
    assert el == ["O", "H", "H"] * (n // 3)
    return lines[1], np.array(xyz).reshape(-1, 3, 3)


def geometry_error(m):
    d1 = np.linalg.norm(m[:, 1] - m[:, 0], axis=1); d2 = np.linalg.norm(m[:, 2] - m[:, 0], axis=1)
    cosang = np.einsum("ij,ij->i", m[:, 1] - m[:, 0], m[:, 2] - m[:, 0]) / d1 / d2
    return max(np.abs(d1 - OH).max(), np.abs(d2 - OH).max()), np.abs(np.degrees(np.arccos(cosang)) - 104.52).max()


def charge_sites(m, model, flip_m=False):
    q, d = MODELS[model][:2]
    bis = m[:, 1] + m[:, 2] - 2 * m[:, 0]
    bis /= np.linalg.norm(bis, axis=1)[:, None]
    M = m[:, 0] + (-d if flip_m else d) * bis
    pos = np.stack([m[:, 1], m[:, 2], M], axis=1)           # n,3,3
    qs = np.array([q, q, -2 * q])
    return pos, qs


def energy_forces(m, model="tip4p", flip_m=False):
    """Total energy, and rigid-body net force (n,3) and torque about O (n,3)."""
    n = len(m)
    A, C = MODELS[model][2:]
    O = m[:, 0]
    dO = O[:, None] - O[None]
    r2 = (dO ** 2).sum(-1); np.fill_diagonal(r2, np.inf)
    ir6 = r2 ** -3
    E = 0.5 * (A * ir6 ** 2 - C * ir6).sum()
    gLJ = (12 * A * ir6 ** 2 - 6 * C * ir6) / r2           # force factor along dO
    FO = (gLJ[:, :, None] * dO).sum(1)
    pos, qs = charge_sites(m, model, flip_m)
    P = pos.reshape(-1, 3); Q = np.tile(qs, n); mol = np.repeat(np.arange(n), 3)
    dP = P[:, None] - P[None]
    rr = np.sqrt((dP ** 2).sum(-1))
    same = mol[:, None] == mol[None]
    rr[same] = np.inf
    qq = COUL * Q[:, None] * Q[None]
    E += 0.5 * (qq / rr).sum()
    fs = ((qq / rr ** 3)[:, :, None] * dP).sum(1).reshape(n, 3, 3)
    F = FO + fs.sum(1)
    tau = np.cross(pos - O[:, None], fs).sum(1)
    return E, F, tau


# ---------- rigid-body parametrisation for small relaxations ----------
def body(m):
    O = m[:, 0]
    return m - O[:, None], O


def rotvec(R, w):
    th = np.linalg.norm(w)
    if th < 1e-14:
        return R
    k = w / th
    return R * math.cos(th) + np.cross(k, R) * math.sin(th) + k * (R @ k)[..., None] * (1 - math.cos(th)) if R.ndim == 2 else None


def build(m0, x):
    rel, O = body(m0)
    x = x.reshape(-1, 6)
    out = np.empty_like(m0)
    for i in range(len(m0)):
        out[i] = O[i] + x[i, :3] + rotvec(rel[i], x[i, 3:])
    return out


def relax(m0, model="tip4p"):
    f = lambda x: energy_forces(build(m0, x), model)[0]
    res = minimize(f, np.zeros(6 * len(m0)), method="BFGS", options=dict(gtol=1e-7, maxiter=5000))
    return build(m0, res.x), res.fun


# ---------- CHILL+ ----------
def Y3(v):
    """Real orthonormal l=3 spherical harmonics of unit vectors v (k,3) -> (k,7). Explicit Cartesian forms."""
    x, y, z = v[:, 0], v[:, 1], v[:, 2]
    p = math.pi
    return np.stack([
        0.25 * math.sqrt(35 / (2 * p)) * y * (3 * x * x - y * y),
        0.5 * math.sqrt(105 / p) * x * y * z,
        0.25 * math.sqrt(21 / (2 * p)) * y * (5 * z * z - 1),
        0.25 * math.sqrt(7 / p) * z * (5 * z * z - 3),
        0.25 * math.sqrt(21 / (2 * p)) * x * (5 * z * z - 1),
        0.25 * math.sqrt(105 / p) * z * (x * x - y * y),
        0.25 * math.sqrt(35 / (2 * p)) * x * (x * x - 3 * y * y)], axis=1)


def chill(O, strict, rc=3.5, stag=-0.8, ecl=(-0.35, 0.25)):
    n = len(O)
    D = np.linalg.norm(O[:, None] - O[None], axis=-1); np.fill_diagonal(D, np.inf)
    nb = []
    for i in range(n):
        js = np.where(D[i] < rc)[0]
        js = js[np.argsort(D[i, js], kind="stable")]
        nb.append(js if strict else js[:4])
    q = np.zeros((n, 7))
    for i in range(n):
        if len(nb[i]):
            v = O[nb[i]] - O[i]; v /= np.linalg.norm(v, axis=1)[:, None]
            q[i] = Y3(v).sum(0)
    nq = np.linalg.norm(q, axis=1)
    kind = []
    for i in range(n):
        if len(nb[i]) != 4:
            kind.append(""); continue
        c = np.array([q[i] @ q[j] / (nq[i] * nq[j]) if nq[i] * nq[j] > 1e-12 else 0.0 for j in nb[i]])
        s = int((c <= stag).sum()); e = int(((c >= ecl[0]) & (c <= ecl[1])).sum())
        kind.append("Ic" if s == 4 else "Ih" if (s, e) == (3, 1) else "")
    adj = [set(map(int, x)) for x in nb]
    for i in range(n):
        for j in nb[i]:
            adj[int(j)].add(i)
    seen, best = set(), 0
    for s0 in range(n):
        if not kind[s0] or s0 in seen:
            continue
        st, size = [s0], 0; seen.add(s0)
        while st:
            a = st.pop(); size += 1
            for b in adj[a]:
                if kind[b] and b not in seen:
                    seen.add(b); st.append(b)
        best = max(best, size)
    return best, kind


# ---------- ideal lattices for controls ----------
def lattice(kind, dOO=2.76, reps=4):
    if kind == "Ic":
        a = 4 * dOO / math.sqrt(3)
        fcc = np.array([[0, 0, 0], [0, .5, .5], [.5, 0, .5], [.5, .5, 0]])
        basis = np.vstack([fcc, fcc + 0.25])
        cell = np.eye(3) * a
    else:
        a = math.sqrt(8 / 3) * dOO; c = math.sqrt(8 / 3) * a; u = 3 / 8
        basis = np.array([[1 / 3, 2 / 3, 0], [2 / 3, 1 / 3, .5], [1 / 3, 2 / 3, u], [2 / 3, 1 / 3, .5 + u]])
        cell = np.array([[a, 0, 0], [-a / 2, a * math.sqrt(3) / 2, 0], [0, 0, c]])
    pts = []
    for i in range(reps):
        for j in range(reps):
            for k in range(reps):
                for b in basis:
                    pts.append((np.array([i, j, k]) + b) @ cell)
    return np.array(pts)


def controls():
    rng = np.random.default_rng(1)
    a = rng.normal(size=(5, 3)); a /= np.linalg.norm(a, axis=1)[:, None]
    b = rng.normal(size=(5, 3)); b /= np.linalg.norm(b, axis=1)[:, None]
    lhs = np.einsum("ij,ij->i", Y3(a), Y3(b)); x = np.einsum("ij,ij->i", a, b)
    rhs = 7 / (4 * math.pi) * (5 * x ** 3 - 3 * x) / 2
    print("P1 addition theorem max error: %.2e" % np.abs(lhs - rhs).max())
    # P2 dimer
    def mol(O, z, xdir):
        z = z / np.linalg.norm(z); xdir = xdir - z * (xdir @ z); xdir /= np.linalg.norm(xdir)
        c, s = OH * math.cos(HOH / 2), OH * math.sin(HOH / 2)
        return np.array([O, O + c * z + s * xdir, O + c * z - s * xdir])
    m0 = np.array([mol(np.zeros(3), np.array([1., 0.3, 0]), np.array([0, 1., 0])),
                   mol(np.array([2.9, 0.1, 0.2]), np.array([1., 0, 0.8]), np.array([0, 0, 1.]))])
    for model in MODELS:
        mr, e = relax(m0, model)
        E, F, T = energy_forces(mr, model)
        print("P2 dimer %-10s E = %.4f kJ/mol = %.4f kcal/mol  R_OO = %.4f A  max|F| = %.1e" % (
            model, E, E / 4.184, np.linalg.norm(mr[0, 0] - mr[1, 0]), np.abs(F).max()))
    # P4 forces vs finite differences on an attached-size structure (built from dimer copies is fine)
    m = m0.copy(); h = 1e-5
    E, F, T = energy_forces(m)
    for k in range(3):
        mp = m.copy(); mp[0] += np.eye(3)[k] * h; mm = m.copy(); mm[0] -= np.eye(3)[k] * h
        fd = -(energy_forces(mp)[0] - energy_forces(mm)[0]) / (2 * h)
        print("P4 force comp %d analytic %.8f finite-diff %.8f" % (k, F[0, k], fd))
    w = np.array([0, 0, h])
    rel = m[0] - m[0, 0]
    mp = m.copy(); mp[0] = m[0, 0] + rotvec(rel, w); mm = m.copy(); mm[0] = m[0, 0] + rotvec(rel, -w)
    print("P4 torque_z analytic %.8f finite-diff %.8f" % (T[0, 2], -(energy_forces(mp)[0] - energy_forces(mm)[0]) / (2 * h)))
    # P3 / N3 CHILL+
    for kind in ("Ih", "Ic"):
        O = lattice(kind)
        for strict in (False, True):
            core, k = chill(O, strict)
            print("P3 ideal %s, %d O, strict=%s: Ih=%d Ic=%d core=%d" % (kind, len(O), strict, k.count("Ih"), k.count("Ic"), core))
        Oj = O + rng.normal(scale=0.4, size=O.shape)
        core, k = chill(Oj, False)
        print("N3 jittered %s sigma=0.4: Ih=%d Ic=%d core=%d" % (kind, k.count("Ih"), k.count("Ic"), core))
        core, k = chill(O, False, stag=-0.2)
        print("N3 wrong staggered threshold -0.2 on ideal %s: Ih=%d Ic=%d core=%d" % (kind, k.count("Ih"), k.count("Ic"), core))


def classify_file(p):
    m = re.match(r"(?:tip4p-)?n(\d+)-(noice|ice)(?:-strict|-(\w)-s2)?$", p.stem)
    return int(m[1]), m[2], m[3]


if __name__ == "__main__":
    d = Path(sys.argv[1])
    if sys.argv[2] == "controls":
        controls()
        # N1, N2 on one attached structure
        head, m = read_xyz(d / "tip4p-n150-noice.xyz")
        E, F, T = energy_forces(m)
        E1 = energy_forces(m, flip_m=True)[0]
        m2 = m.copy(); m2[0] += np.array([0.1, 0, 0])
        E2, F2, T2 = energy_forces(m2)
        print("N1 M on wrong side: E %.4f -> %.4f (diff %.1f kJ/mol)" % (E, E1, E1 - E))
        print("N2 shift one molecule 0.1 A: E %.4f -> %.4f, max|F| %.1e -> %.1e" % (E, E2, np.abs(F).max(), np.abs(F2).max()))
        sys.exit()
    rows = []
    files = [(p, "r1") for p in sorted(d.glob("tip4p-n*.xyz"))] + [(p, "r2") for p in sorted((d / "r2").glob("n*-s2.xyz"))]
    for p, run in files:
        head, m = read_xyz(p)
        n, search, chain = classify_file(p)
        E, F, T = energy_forces(m)
        ge = geometry_error(m)
        c4, _ = chill(m[:, 0], False); cs, _ = chill(m[:, 0], True)
        rows.append(dict(file=p.relative_to(d).as_posix(), run=run, n=n, search=search, chain=chain or "-", E=E,
                         core4=c4, strict=cs, maxF=float(np.abs(F).max()), maxT=float(np.abs(T).max()),
                         geom=[float(ge[0]), float(ge[1])], head=head))
        print("%d %s %-5s %s E=%.4f core4=%d strict=%d maxF=%.1e maxT=%.1e geomdev=%.1e/%.1e %s" % (
            n, run, search, chain or "-", E, c4, cs, np.abs(F).max(), np.abs(T).max(), ge[0], ge[1], rows[-1]["file"]), flush=True)
    other = []
    for p in sorted(list(d.glob("tip4p-2005-*.xyz")) + list(d.glob("tip4p-ice-*.xyz"))):
        model = "tip4p-2005" if p.name.startswith("tip4p-2005") else "tip4p-ice"
        head, m = read_xyz(p)
        E, F, T = energy_forces(m, model)
        c4, _ = chill(m[:, 0], False)
        n = int(re.search(r"n(\d+)", p.name)[1]); kind = "ice" if "-ice-from" in p.name else "noice"
        other.append(dict(file=p.name, model=model, n=n, search=kind, E=E, core4=c4, maxF=float(np.abs(F).max())))
        print("%s %d %s E=%.4f core4=%d maxF=%.1e %s" % (model, n, kind, E, c4, np.abs(F).max(), p.name))
    json.dump(dict(tip4p=rows, other=other), open("icecheck_rows.json", "w"), indent=1)
