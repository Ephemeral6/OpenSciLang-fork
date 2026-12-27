"""Independent recheck of the flat equal-volume A15 (Weaire-Phelan) power diagram.

Usage: python a15_recheck.py exact | hess | margin
  exact : exact rational evaluation of V12(w) and face area^2 at many rational w,
          polynomial fit + extra-point check, closed-form comparison, S to 40 digits,
          tiling checks, Kelvin positive control and negative controls.
  hess  : finite-difference Hessian of S over the power-diagram parameter space
          (site positions, volume-preserving lattice; weights re-solved for equal volume),
          plus random feasible perturbations.
"""
import sys, itertools
from fractions import Fraction as Fr
import numpy as np
from scipy.spatial import HalfspaceIntersection, ConvexHull
from scipy.optimize import linprog

A = 4
SITES_2A = [(0, 0, 0), (2, 2, 2)]
SITES_6C = [(1, 0, 2), (3, 0, 2), (2, 1, 0), (2, 3, 0), (0, 2, 1), (0, 2, 3)]
A15 = SITES_2A + SITES_6C
CUBE = [[A, 0, 0], [0, A, 0], [0, 0, A]]


def cells(X, W, L, R=1, tol=1e-9):
    """Periodic power diagram. Returns per-cell dict: volume, faces {(j,s): (area, ordered vertex array)}."""
    X = np.asarray(X, float); W = np.asarray(W, float); L = np.asarray(L, float)
    n = len(X)
    shifts = [s for s in itertools.product(range(-R, R + 1), repeat=3)]
    out = []
    for i in range(n):
        hs, meta = [], []
        for j in range(n):
            for s in shifts:
                if j == i and not any(s):
                    continue
                y = X[j] + np.array(s) @ L
                a = 2 * (y - X[i])
                b = -(y @ y - X[i] @ X[i] - W[j] + W[i])
                hs.append(np.r_[a, b]); meta.append((j, s))
        hs = np.array(hs)
        nrm = np.linalg.norm(hs[:, :3], axis=1)
        res = linprog(np.r_[0, 0, 0, -1], A_ub=np.c_[hs[:, :3], nrm], b_ub=-hs[:, 3],
                      bounds=[(None, None)] * 3 + [(0, None)], method="highs")
        hi = HalfspaceIntersection(hs, res.x[:3])
        V = hi.intersections
        # dedupe
        U = []
        for v in V:
            if not any(np.linalg.norm(v - u) < 1e-8 for u in U):
                U.append(v)
        U = np.array(U)
        vol = ConvexHull(U).volume
        faces = {}
        for k, (j, s) in enumerate(meta):
            r = (U @ hs[k, :3] + hs[k, 3]) / nrm[k]
            on = np.where(np.abs(r) < tol)[0]
            if len(on) < 3:
                continue
            P = U[on]; c = P.mean(0); nn = hs[k, :3] / nrm[k]
            e1 = P[0] - c; e1 /= np.linalg.norm(e1); e2 = np.cross(nn, e1)
            ang = np.arctan2((P - c) @ e2, (P - c) @ e1)
            order = on[np.argsort(ang)]
            P = U[order]
            av = 0.5 * sum(np.cross(P[m], P[(m + 1) % len(P)]) for m in range(len(P)))
            ar = np.linalg.norm(av)
            if ar > 1e-10:
                faces[(j, s)] = (ar, order)
        out.append(dict(vol=vol, faces=faces, verts=U, hs=hs, meta=meta))
    return out


def S_of(cl, n=None):
    n = len(cl)
    V = np.array([c["vol"] for c in cl])
    Atot = sum(sum(f[0] for f in c["faces"].values()) for c in cl)
    return Atot / n / V.mean() ** (2 / 3), V


def exact_cell_data(X, w_frac, L, cl):
    """Exact rational volume and face area^2 using float combinatorics in cl; weights 2a = w, 6c = 0."""
    W = [w_frac, w_frac] + [Fr(0)] * 6
    X = [tuple(Fr(c) for c in x) for x in X]
    Lf = [[Fr(c) for c in r] for r in L]
    res = []
    for i, c in enumerate(cl):
        planes = {}
        for (j, s) in c["faces"]:
            y = tuple(X[j][d] + sum(s[e] * Lf[e][d] for e in range(3)) for d in range(3))
            a = tuple(2 * (y[d] - X[i][d]) for d in range(3))
            rhs = sum(y[d] ** 2 for d in range(3)) - sum(X[i][d] ** 2 for d in range(3)) - W[j] + W[i]
            planes[(j, s)] = (a, rhs)  # a.p <= rhs
        # vertex -> active planes
        U = c["verts"]
        act = {}
        for key, (ar, order) in c["faces"].items():
            for v in order:
                act.setdefault(v, []).append(key)
        exv = {}
        for v, keys in act.items():
            assert len(keys) >= 3
            sol = None
            for trip in itertools.combinations(keys, 3):
                M = [list(planes[k][0]) for k in trip]; r = [planes[k][1] for k in trip]
                det = (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
                       + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]))
                if det == 0:
                    continue
                p = []
                for col in range(3):
                    Mc = [row[:] for row in M]
                    for rr in range(3):
                        Mc[rr][col] = r[rr]
                    dc = (Mc[0][0] * (Mc[1][1] * Mc[2][2] - Mc[1][2] * Mc[2][1]) - Mc[0][1] * (Mc[1][0] * Mc[2][2] - Mc[1][2] * Mc[2][0])
                          + Mc[0][2] * (Mc[1][0] * Mc[2][1] - Mc[1][1] * Mc[2][0]))
                    p.append(dc / det)
                sol = tuple(p); break
            assert sol is not None
            for k in keys:  # all active planes satisfied exactly
                a, rhs = planes[k]
                assert sum(a[d] * sol[d] for d in range(3)) == rhs, "degenerate vertex not exact"
            exv[v] = sol
        vol = Fr(0); fa = {}
        for key, (ar, order) in c["faces"].items():
            P = [exv[v] for v in order]
            av = [Fr(0)] * 3
            for m in range(len(P)):
                p, q = P[m], P[(m + 1) % len(P)]
                cr = (p[1] * q[2] - p[2] * q[1], p[2] * q[0] - p[0] * q[2], p[0] * q[1] - p[1] * q[0])
                av = [av[d] + cr[d] / 2 for d in range(3)]
            a = planes[key][0]
            if sum(av[d] * a[d] for d in range(3)) < 0:
                av = [-x for x in av]
            vol += sum(P[0][d] * av[d] for d in range(3)) / 3
            fa[key] = (sum(x * x for x in av), len(P))
        res.append((vol, fa))
    return res


def lagrange_fit(xs, ys):
    """Exact polynomial coefficients (low->high) through points."""
    import sympy as sp
    w = sp.Symbol("w")
    poly = sp.interpolate(list(zip([sp.Rational(x.numerator, x.denominator) for x in xs],
                                   [sp.Rational(y.numerator, y.denominator) for y in ys])), w)
    return sp.Poly(sp.expand(poly), w)


def full_type(cl):
    """Full combinatorial type: per cell, per face (j,s), the cyclic sequence of the active-plane
    sets of its vertices, canonical up to rotation and reversal."""
    typ = []
    for cc in cl:
        act = {}
        for key, (ar, order) in cc["faces"].items():
            for v in order:
                act.setdefault(v, set()).add(key)
        ft = {}
        for key, (ar, order) in cc["faces"].items():
            seq = [tuple(sorted(act[v])) for v in order]
            rots = [tuple(sq[m:] + sq[:m]) for sq in (seq, seq[::-1]) for m in range(len(sq))]
            ft[key] = min(rots)
        typ.append(tuple(sorted(ft.items())))
    return typ


def run_exact():
    import sympy as sp, mpmath as mp
    mp.mp.dps = 50
    w = sp.Symbol("w"); c = sp.Symbol("c")
    # --- failing first attempt of the positive control: images only -1..1
    clk1 = cells([(0, 0, 0)], [0], [[4, 0, 0], [0, 4, 0], [2, 2, 2]], R=1)
    Sk1, Vk1 = S_of(clk1)
    print("Kelvin control with R=1 (insufficient): faces", len(clk1[0]["faces"]), "V", Vk1, "S", repr(Sk1),
          " area/32^(2/3) =", repr(Sk1 * Vk1.mean() ** (2 / 3) / 32 ** (2 / 3)))
    # --- positive control: flat Kelvin (BCC Voronoi)
    clk = cells([(0, 0, 0)], [0], [[4, 0, 0], [0, 4, 0], [2, 2, 2]], R=2)  # (0,0,4) needs coefficient 2
    Sk, Vk = S_of(clk)
    Sk_ex = 3 * 2 ** (2 / 3) * (1 + 2 * 3 ** 0.5) / 4
    print("Kelvin control: faces", len(clk[0]["faces"]), "V", Vk, "S", repr(Sk), "expected", repr(Sk_ex), "diff", Sk - Sk_ex)
    # --- negative control: A15 Voronoi
    cl0 = cells(A15, [0] * 8, CUBE)
    S0, V0 = S_of(cl0)
    print("A15 Voronoi (w=0): volumes", np.round(V0, 12), "S(mean-V)", S0)
    # --- exact sampling
    ws = [Fr(k, 100) for k in range(-10, 13, 2)] + [Fr(1, 25) + Fr(1, 1000)]
    ws = sorted(set(ws))
    data = {}
    ref_type = None
    for wf in ws:
        cl = cells(A15, [float(wf)] * 2 + [0] * 6, CUBE)
        typ = full_type(cl)
        if ref_type is None:
            ref_type = typ
        same = typ == ref_type
        ex = exact_cell_data(A15, wf, CUBE, cl)
        data[wf] = (ex, same)
        print("w =", wf, "same full combinatorics (face cycles of active-plane sets) as w=-1/10:", same, " V12 exact =", ex[0][0], " V14 exact =", ex[2][0],
              " sum V =", sum(e[0] for e in ex))
    assert all(d[1] for d in data.values())
    xs = ws
    # volume polynomial of site 0 (2a)
    fitpts, checkpts = xs[:4], xs[4:]
    P12 = lagrange_fit(fitpts, [data[x][0][0][0] for x in fitpts])
    ok = all(P12.eval(sp.Rational(x.numerator, x.denominator)) == sp.Rational(data[x][0][0][0].numerator, data[x][0][0][0].denominator) for x in checkpts)
    print("V12(w) cubic fit from 4 points:", sp.factor(P12.as_expr() - 8), " verified at", len(checkpts), "further points:", ok)
    print("claimed ((w+5)^3-128)/16 equal:", sp.expand(P12.as_expr() - 8 - ((w + 5) ** 3 - 128) / 16) == 0)
    wstar = sp.Rational(4) * sp.cbrt(2) - 5
    print("w* = 4*2^(1/3)-5 =", sp.N(wstar, 30), " V12(w*) =", sp.nsimplify(sp.expand(P12.as_expr().subs(w, wstar))))
    # face area^2 polynomials: unique faces (each counted once)
    uniq = []
    for i in range(8):
        for (j, s) in data[xs[0]][0][i][1]:
            uniq.append(min((i, j, s), (j, i, tuple(-x for x in s))))
    uniq = sorted(set(uniq))
    print("unique faces per period:", len(uniq))
    # pairing check (each face in both cells, same exact area^2, same vertex count)
    pair_ok = True
    for (i, j, s) in uniq:
        for x in xs:
            fi = data[x][0][i][1][(j, s)]
            fj = data[x][0][j][1][(i, tuple(-t for t in s))]
            pair_ok &= fi == fj
    print("face pairing (exact area^2 and vertex count equal on both sides, all w):", pair_ok)
    classes = {}
    Ftot = 0
    mp_c = mp.cbrt(2)
    for (i, j, s) in uniq:
        fit = xs[:5]; chk = xs[5:]
        P = lagrange_fit(fit, [data[x][0][i][1][(j, s)][0] for x in fit])
        ok = all(P.eval(sp.Rational(x.numerator, x.denominator)) == sp.Rational(data[x][0][i][1][(j, s)][0].numerator, data[x][0][i][1][(j, s)][0].denominator) for x in chk)
        assert ok, "area^2 not quartic?"
        red = sp.rem(sp.expand(P.as_expr().subs(w, 4 * c - 5)), c ** 3 - 2, c)
        nv = data[xs[0]][0][i][1][(j, s)][1]
        kind = ("2a" if i < 2 else "6c") + "-" + ("2a" if j < 2 else "6c")
        kk = (kind, nv, sp.expand(red))
        classes[kk] = classes.get(kk, 0) + 1
    S = mp.mpf(0)
    for (kind, nv, red), cnt in sorted(classes.items(), key=lambda t: str(t)):
        val = mp.sqrt(sp.lambdify(c, red, "mpmath")(mp_c))
        S += cnt * val
        print(f"class {kind} {nv}-gon x{cnt}: area^2 = {red}  area = {mp.nstr(val, 15)}")
    S = S / 16
    print("S exact-form evaluation (50 dps):", mp.nstr(S, 40))
    claimed = {"hex": 16 + 2 * c - 8 * c ** 2, "p1": sp.Rational(5, 2) * c, "p2": 6 + sp.Rational(4, 3) * c - 4 * c ** 2}
    reds = [k[2] for k in classes]
    for nm, e in claimed.items():
        print("claimed", nm, e, "found among classes:", any(sp.expand(e - r) == 0 for r in reds))
    Scl = (mp.mpf(3) / 8 * mp.sqrt(16 + 2 * mp_c - 8 * mp_c ** 2) + mp.mpf(3) / 2 * mp.sqrt(mp.mpf(5) / 2 * mp_c)
           + mp.mpf(3) / 2 * mp.sqrt(6 + mp.mpf(4) / 3 * mp_c - 4 * mp_c ** 2))
    print("claimed closed form S =", mp.nstr(Scl, 40), " diff =", mp.nstr(S - Scl, 5))
    # float power diagram at w*
    wf = float(4 * 2 ** (1 / 3) - 5)
    cl = cells(A15, [wf] * 2 + [0] * 6, CUBE)
    Sf, Vf = S_of(cl)
    print("same at w* with periodic images up to +-2:", repr(S_of(cells(A15, [wf] * 2 + [0] * 6, CUBE, R=2))[0]))
    print("float power diagram at w*: volumes", Vf, "max rel dev", np.max(np.abs(Vf / 8 - 1)), "S", repr(Sf))
    nf = [len(cc["faces"]) for cc in cl]
    print("faces per cell", nf, "polygon sizes per cell", [sorted(len(f[1]) for f in cc["faces"].values()) for cc in cl])
    # point coverage check
    rng = np.random.default_rng(20261227)
    pts = rng.uniform(0, 4, (20000, 3))
    cnt = np.zeros(len(pts), int)
    W = np.array([wf] * 2 + [0] * 6); X = np.array(A15, float)
    # power-diagram membership through hull halfspaces of each cell (incl. periodic images)
    for i, cc in enumerate(cl):
        hull = ConvexHull(cc["verts"])
        eq = hull.equations
        for s in itertools.product(range(-1, 2), repeat=3):
            q = pts - np.array(s) * 4
            inside = np.all(q @ eq[:, :3].T + eq[:, 3] <= 1e-12, axis=1)
            cnt += inside
    print("coverage: points in exactly one cell:", np.sum(cnt == 1), "of", len(pts), " zero:", np.sum(cnt == 0), " >1:", np.sum(cnt > 1))
    # negative control: w = w*+0.01
    cl = cells(A15, [wf + 0.01] * 2 + [0] * 6, CUBE)
    print("negative control w*+0.01 volumes:", np.round([cc["vol"] for cc in cl], 6))


# ---------------- Hessian part -----------------
X0 = np.array(A15, float)


def lattice(p):
    # lower-triangular, rescaled to det 64
    Lm = np.array([[4 + p[0], 0, 0], [p[1], 4 + p[2], 0], [p[3], p[4], 4 + p[5]]])
    return Lm * (64 / abs(np.linalg.det(Lm))) ** (1 / 3)


def solve_weights(X, L, W0):
    W = W0.copy()
    Vt = abs(np.linalg.det(L)) / len(X)
    for it in range(30):
        cl = cells(X, W, L)
        V = np.array([c["vol"] for c in cl])
        r = V - Vt
        if np.max(np.abs(r)) < 1e-13 * Vt:
            break
        J = np.zeros((len(X), len(X)))
        for i, c in enumerate(cl):
            for (j, s), (ar, order) in c["faces"].items():
                y = X[j] + np.array(s) @ L
                d = np.linalg.norm(y - X[i])
                J[i, j] -= ar / (2 * d)  # growing w_j shrinks cell i
                J[i, i] += ar / (2 * d)
        # fix W[0] (gauge): solve for W[1:] in least squares
        dW = np.linalg.lstsq(J[:, 1:], -r, rcond=None)[0]
        W[1:] += dW
    return W, cl, np.max(np.abs(r)) / Vt


def S_param(q, W0):
    # q: 21 site coords (sites 1..7) + 6 lattice params
    X = X0.copy(); X[1:] += q[:21].reshape(7, 3)
    L = lattice(q[21:])
    W, cl, rel = solve_weights(X, L, W0)
    S, V = S_of(cl)
    return S, W, rel


def run_hess():
    wf = float(4 * 2 ** (1 / 3) - 5)
    W0 = np.array([wf] * 2 + [0] * 6)
    q0 = np.zeros(27)
    S0, _, rel = S_param(q0, W0)
    print("S0", repr(S0), "rel vol res", rel)
    # lattice: the 6 params with det renormalization have 1 redundant (isotropic scale) direction; drop p[5]
    idx = list(range(26))
    h = 2e-3
    n = len(idx)
    f0 = S0
    E = np.eye(27)
    def f(v):
        return S_param(v, W0)[0]
    g = np.array([(f(h * E[k]) - f(-h * E[k])) / (2 * h) for k in idx])
    print("max |gradient| (central diff, h=2e-3):", np.max(np.abs(g)))
    H = np.zeros((n, n))
    fp = {k: f(h * E[k]) for k in idx}; fm = {k: f(-h * E[k]) for k in idx}
    for a in range(n):
        H[a, a] = (fp[idx[a]] - 2 * f0 + fm[idx[a]]) / h ** 2
        for b in range(a + 1, n):
            ka, kb = idx[a], idx[b]
            v = (f(h * (E[ka] + E[kb])) - f(h * (E[ka] - E[kb])) - f(h * (-E[ka] + E[kb])) + f(-h * (E[ka] + E[kb]))) / (4 * h * h)
            H[a, b] = H[b, a] = v
        print("row", a, "done", flush=True)
    ev = np.linalg.eigvalsh(H)
    print("Hessian eigenvalues (26 dof: 21 site coords, 5 lattice shears/strains):")
    print(np.array2string(ev, precision=6, max_line_width=120))
    rng = np.random.default_rng(7)
    print("random feasible directions (|d|=1 in 27-dim param space, steps 0.01, 0.04):")
    for t in range(30):
        d = rng.normal(size=27); d /= np.linalg.norm(d)
        out = []
        for eps in (0.01, 0.04):
            S, W, rel = S_param(eps * d, W0)
            out.append((S - S0, rel))
        print(f"dir {t:2d}: dS(0.01)={out[0][0]:.3e} dS(0.04)={out[1][0]:.3e} ratio={out[1][0]/out[0][0]:.2f} relres={max(out[0][1],out[1][1]):.1e}")


def run_margin():
    """Float margin of the combinatorial type at w*: active planes per vertex, min distance to non-active bisectors."""
    wf = float(4 * 2 ** (1 / 3) - 5)
    cl = cells(A15, [wf] * 2 + [0] * 6, CUBE, R=2)
    nact, gap = [], np.inf
    for cc in cl:
        hs = cc["hs"]; nrm = np.linalg.norm(hs[:, :3], axis=1)
        for v in cc["verts"]:
            dist = -(hs[:, :3] @ v + hs[:, 3]) / nrm
            act = dist < 1e-9
            nact.append(int(act.sum()))
            gap = min(gap, dist[~act].min())
    print("cell-vertex incidences:", len(nact))
    allv = np.vstack([cc["verts"] for cc in cl])
    keys = [tuple(np.round(np.mod(np.round(v, 7), 4), 7) % 4) for v in allv]
    mult = {}
    for k in keys:
        mult[k] = mult.get(k, 0) + 1
    print("distinct vertices modulo the period:", len(mult), " cells per vertex (counts):",
          {m: list(mult.values()).count(m) for m in set(mult.values())})
    print("active bisectors per vertex, relative to each cell (counts over incidences):", {k: nact.count(k) for k in set(nact)})
    print("min distance from a vertex to a non-incident bisector plane:", gap)


if __name__ == "__main__":
    {"exact": run_exact, "hess": run_hess, "margin": run_margin}[sys.argv[1]]()
