"""Independent tangent-space check of the single-cell inequalities of kelvin-a15-local.

Parametrisation (different from the record's vertex+multiplier formulation):
each face f of a cell is the plane a_f . x = 1 (site at the origin), so every
nearby polyhedron with the same combinatorics has planar faces automatically;
vertices are triple-plane intersections. On this manifold the only constraint
is the cell volume. With L = area/2 + J + p V, we
  1. solve grad L = 0 for the 6 linear allocation coefficients b and p_D, p_T
     (taken from no file of the record), and check every equation;
  2. form the Hessian of L exactly (second-order Taylor jets + polarisation) and
     certify with ball arithmetic (python-flint arb) that
        d^T H d >= g * |(I-P_rigid) u(d)|^2   on {grad V . d = 0},
     u(d) = first-order vertex velocities, g = 0.04 (record: Q_k >= Sum d_P^2/25).
Only the product coefficients q (21 rationals) and the seed faces are taken
from the record. Usage: python -I cellcheck.py [control]
control in {none, allcells, noproduct, flip0314, zeroJ}.
"""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from flint import arb, arb_mat, ctx

import a15geom as G

ctx.prec = 256

PRODUCT = {  # record's PRODUCT table (certificate.py), units 1/10000, key "eh" = R_e R_h
    "A": {"0104": 127, "0114": 275, "0202": -125, "0203": 53, "0204": 96, "0213": 42,
          "0304": -44, "0314": -181, "0404": -284, "0424": -162, "0434": -24,
          "1212": -101, "1414": -82, "1424": -15},
    "B": {"0103": 91, "0114": -21, "0123": 83, "0124": 175, "0303": 54, "0313": -19, "0314": 902},
}
LINEAR = {"A": ("03", "12", "14"), "B": ("01", "03", "04")}
BNAMES = ["A03", "A12", "A14", "B01", "B03", "B04"]


class Jet:
    """Truncated Taylor series a + b t + c t^2."""
    __slots__ = ("a", "b", "c")

    def __init__(self, a, b, c):
        self.a, self.b, self.c = a, b, c

    def __add__(s, o):
        return Jet(s.a + o.a, s.b + o.b, s.c + o.c)

    def __sub__(s, o):
        return Jet(s.a - o.a, s.b - o.b, s.c - o.c)

    def __mul__(s, o):
        return Jet(s.a * o.a, s.a * o.b + s.b * o.a, s.a * o.c + s.b * o.b + s.c * o.a)

    def scale(s, k):
        return Jet(s.a * k, s.b * k, s.c * k)

    def __truediv__(s, o):
        q0 = s.a / o.a
        q1 = (s.b - q0 * o.b) / o.a
        q2 = (s.c - q0 * o.c - q1 * o.b) / o.a
        return Jet(q0, q1, q2)

    def sqrt(s):
        r0 = s.a.sqrt() if hasattr(s.a, "sqrt") else s.a ** 0.5
        r1 = s.b / (2 * r0)
        r2 = (s.c - r1 * r1) / (2 * r0)
        return Jet(r0, r1, r2)


def jcross(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def jdot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


class CellModel:
    def __init__(self, cell, cps, num):
        self.cell, self.num = cell, num
        c = num(2) ** (num(1) / 3) if num is float else arb(2).root(3)
        self.c = c
        w = lambda s: 4 * c - 5 if G.TYPE[s] == "D" else c * 0
        self.a0 = []
        for r, t in zip(cell.r, cell.nbr):
            h = (num(G.dot(r, r)) + w(cell.s) - w(t)) / 2
            self.a0.append([num(x) / h for x in r])
        self.nf = len(cell.faces)
        self.n = 3 * self.nf
        self.faceverts = [set(f) for f in cell.faces]
        self.cps = cps
        pairs = set()
        for name, sign, idx in cps:
            for e in LINEAR[name] + tuple(k[i:i + 2] for k in PRODUCT[name] for i in (0, 2)):
                i, j = idx[int(e[0])], idx[int(e[1])]
                pairs.add((min(i, j), max(i, j)))
        self.pairs = sorted(pairs)

    def evaluate(self, d):
        """d: dict param index -> coefficient. Returns jets of area, volume, pairs, vertices."""
        cell, num = self.cell, self.num
        z = num(0)
        planes = []
        for f in range(self.nf):
            planes.append([Jet(self.a0[f][k], num(d.get(3 * f + k, 0)), z) for k in range(3)])
        moved = {i // 3 for i in d}
        X = {}

        def vert(v):
            if v not in X:
                A = [planes[f] for f in cell.tri[v]]
                c0 = jcross(A[1], A[2])
                c1 = jcross(A[2], A[0])
                c2 = jcross(A[0], A[1])
                det = jdot(A[0], c0)
                X[v] = [(c0[k] + c1[k] + c2[k]) / det for k in range(3)]
            return X[v]

        hit = [f for f in range(self.nf) if any(m in cell.tri[v] for v in cell.faces[f] for m in moved)]
        area = Jet(z, z, z)
        vol = Jet(z, z, z)
        for f in hit:
            cyc = cell.faces[f]
            B = [Jet(z, z, z)] * 3
            for j in range(len(cyc)):
                cr = jcross(vert(cyc[j]), vert(cyc[(j + 1) % len(cyc)]))
                B = [B[k] + cr[k] for k in range(3)]
            B = [x.scale(num(1) / 2) for x in B]
            area = area + jdot(B, B).sqrt()
            m = len(cyc)
            bar = [sum((vert(v)[k] for v in cyc[1:]), vert(cyc[0])[k]).scale(num(1) / m) for k in range(3)]
            vol = vol + jdot(B, bar).scale(num(1) / 3)
        R = {}
        for (i, j) in self.pairs:
            if any(m in cell.tri[i] or m in cell.tri[j] for m in moved):
                Yi, Yj = vert(i), vert(j)
                dif = [Yi[k] - Yj[k] for k in range(3)]
                q = jdot(dif, dif)
                R[(i, j)] = Jet(z, q.b / 2, q.c / 2)
        return area, vol, R, X

    def derivatives(self):
        n, num = self.n, self.num
        z = num(0)
        gA = [z] * n
        gV = [z] * n
        HA = [[z] * n for _ in range(n)]
        HV = [[z] * n for _ in range(n)]
        gR = {p: [z] * n for p in self.pairs}
        HR = {p: [[z] * n for _ in range(n)] for p in self.pairs}
        M = [[z] * n for _ in range(3 * len(self.cell.X))]
        c2 = {}
        for i in range(n):
            a, v, R, X = self.evaluate({i: 1})
            gA[i], gV[i] = a.b, v.b
            c2[i] = (a.c, v.c, {p: r.c for p, r in R.items()})
            HA[i][i], HV[i][i] = 2 * a.c, 2 * v.c
            for p, r in R.items():
                gR[p][i] = r.b
                HR[p][i][i] = 2 * r.c
            for vv, x in X.items():
                for k in range(3):
                    M[3 * vv + k][i] = x[k].b
        for i in range(n):
            for j in range(i + 1, n):
                if not self.faceverts[i // 3] & self.faceverts[j // 3] and i // 3 != j // 3:
                    # faces with no common vertex: every quantity here is a sum of
                    # per-face / per-vertex terms or a pair term; check below.
                    if not any((p[0] in self.faceverts[i // 3] or p[1] in self.faceverts[i // 3]) and
                               (p[0] in self.faceverts[j // 3] or p[1] in self.faceverts[j // 3])
                               for p in self.pairs) and not self._share_face(i // 3, j // 3):
                        continue
                a, v, R, _ = self.evaluate({i: 1, j: 1})
                ai, vi, Ri = c2[i]
                aj, vj, Rj = c2[j]
                HA[i][j] = HA[j][i] = a.c - ai - aj
                HV[i][j] = HV[j][i] = v.c - vi - vj
                for p, r in R.items():
                    HR[p][i][j] = HR[p][j][i] = r.c - Ri.get(p, z) - Rj.get(p, z)
        return gA, gV, HA, HV, gR, HR, M

    def _share_face(self, f1, f2):
        """Is there a face touching a vertex of plane f1 and a vertex of plane f2?"""
        V1, V2 = self.faceverts[f1], self.faceverts[f2]
        return any(F & V1 and F & V2 for F in self.faceverts)


def copy_terms(model, gR, HR, q_table):
    """Gradient blocks of J per linear name, and Hessian of J (product + linear parts)."""
    n = model.n
    z = model.num(0)
    lin_g = {b: [z] * n for b in BNAMES}
    lin_H = {b: [[z] * n for _ in range(n)] for b in BNAMES}
    prodH = [[z] * n for _ in range(n)]
    half = model.num(1) / 2
    for name, sign, idx in model.cps:
        s = half * sign

        def key(e):
            i, j = idx[int(e[0])], idx[int(e[1])]
            return (min(i, j), max(i, j))
        for e in LINEAR[name]:
            b = name + e
            g, H = gR[key(e)], HR[key(e)]
            for i in range(n):
                lin_g[b][i] += s * g[i]
                for j in range(n):
                    lin_H[b][i][j] += s * H[i][j]
        for k, val in q_table[name].items():
            ge, gh = gR[key(k[:2])], gR[key(k[2:])]
            qv = s * model.num(val) / 10000
            for i in range(n):
                for j in range(n):
                    prodH[i][j] += qv * (ge[i] * gh[j] + gh[i] * ge[j])
    return lin_g, lin_H, prodH


def rigid_basis(model):
    """Plane-parameter velocities of the 6 rigid motions, and the vertex rigid velocities."""
    num = model.num
    a0 = model.a0
    dirs = []
    for k in range(3):  # translation t = e_k: delta a = -a (a . t)
        dirs.append([-a0[f][m] * a0[f][k] for f in range(model.nf) for m in range(3)])
    for k in range(3):  # rotation omega = e_k: delta a = omega x a
        om = [num(0)] * 3
        om[k] = num(1)
        dirs.append([x for f in range(model.nf) for x in jcross(om, a0[f])])
    return dirs


def to_mat(L):
    return arb_mat([[x for x in row] for row in L])


def ldl_positive(K):
    """Interval LDL^T: True if every pivot has positive lower bound (then every
    symmetric matrix in the enclosure is positive definite). Returns min pivot."""
    n = len(K)
    A = [row[:] for row in K]
    piv = []
    for k in range(n):
        d = A[k][k]
        if not d > 0:
            return False, k, d
        piv.append(d)
        for i in range(k + 1, n):
            lik = A[i][k] / d
            for j in range(k + 1, i + 1):
                A[i][j] = A[i][j] - lik * A[j][k]
                A[j][i] = A[i][j]
    return True, n, min(piv, key=lambda x: float(x.lower()))


def main(control="none"):
    t0 = time.time()
    cells = [G.Cell(s) for s in range(8)]
    cps = G.copies(cells)
    q_table = {k: dict(v) for k, v in PRODUCT.items()}
    if control == "noproduct":
        q_table = {"A": {}, "B": {}}
    if control == "flip0314":
        q_table["B"]["0314"] = -q_table["B"]["0314"]
    reps = [0, 2]  # D at 0, T at (1,0,2); "allcells" treats all eight cells of the period
    if control == "allcells":
        reps = list(range(8))
    data = {}
    for s in reps:
        m = CellModel(cells[s], cps[s], arb)
        gA, gV, HA, HV, gR, HR, M = m.derivatives()
        lin_g, lin_H, prodH = copy_terms(m, gR, HR, q_table)
        data[s] = (m, gA, gV, HA, HV, lin_g, lin_H, prodH, M)
        print(f"cell {s} ({G.TYPE[s]}): {m.n} plane parameters, derivatives in {time.time()-t0:.0f}s", flush=True)
    # stationarity: (1/2) gA + sum_b b * lin_g[b] + p_type * gV = 0
    rows, rhs = [], []
    for s in reps:
        m, gA, gV, *_ , lin_g, lin_H, prodH, M = data[s]
        for i in range(m.n):
            row = [lin_g[b][i] for b in BNAMES] + [gV[i] if G.TYPE[s] == "D" else arb(0),
                                                  gV[i] if G.TYPE[s] == "T" else arb(0)]
            rows.append(row)
            rhs.append(-gA[i] / 2)
    Af = np.array([[float(x.mid()) for x in r] for r in rows])
    bf = np.array([float(x.mid()) for x in rhs])
    sol, res, rank, sv = np.linalg.lstsq(Af, bf, rcond=None)
    print("stationarity system: rows", len(rows), "rank", rank, "singular values min/max",
          f"{sv.min():.3e} {sv.max():.3e}")
    # pick 8 well-conditioned rows (greedy), solve rigorously, check all rows
    chosen = []
    for _ in range(8):
        best, bv = None, -1
        for i in range(len(rows)):
            if i in chosen:
                continue
            S = Af[chosen + [i]]
            v = np.linalg.svd(S, compute_uv=False).min()
            if v > bv:
                best, bv = i, v
        chosen.append(best)
    z = arb_mat([rows[i] for i in chosen]).solve(arb_mat([[rhs[i]] for i in chosen]))
    zs = [z[i, 0] for i in range(8)]
    if control == "zeroJ":
        zs = [arb(0)] * 6 + zs[6:]
    worst = arb(0)
    for r, y in zip(rows, rhs):
        resid = sum((a * x for a, x in zip(r, zs)), arb(0)) - y
        if abs(float(resid.mid())) + float(resid.rad()) > abs(float(worst.mid())) + float(worst.rad()):
            worst = resid
    names = BNAMES + ["pD", "pT"]
    for nm, x in zip(names, zs):
        print(f"  {nm} = {x.str(25, radius=False)}  (+- {float(x.rad()):.1e})")
    print("  max |residual| over all", len(rows), "equations:", worst.str(5))
    zero_ok = 0 in worst or abs(float(worst.mid())) < 1e-60
    print("  stationary (residual ball contains 0 / < 1e-60):", zero_ok)
    gval = arb(1) / 25
    if control == "g_tight":
        gval = None
    out = {}
    for s in reps:
        m, gA, gV, HA, HV, lin_g, lin_H, prodH, M = data[s]
        n = m.n
        b = dict(zip(BNAMES, zs[:6]))
        p = zs[6] if G.TYPE[s] == "D" else zs[7]
        H = [[HA[i][j] / 2 + p * HV[i][j] + sum((b[k] * lin_H[k][i][j] for k in BNAMES), arb(0))
              + (prodH[i][j] if control != "zeroJ" else arb(0)) for j in range(n)] for i in range(n)]
        if control == "zeroJ":
            H = [[HA[i][j] / 2 + p * HV[i][j] for j in range(n)] for i in range(n)]
        Mm = to_mat(M)
        X = m.cell.X
        c = m.c
        # vertex coordinates in arb (recompute from planes)
        rig = []
        for k in range(3):
            rig.append([arb(1) if kk == k else arb(0) for v in range(len(X)) for kk in range(3)])
        Xa = []
        for v in range(len(X)):
            A = [m.a0[f] for f in m.cell.tri[v]]
            c0, c1, c2 = jcross(A[1], A[2]), jcross(A[2], A[0]), jcross(A[0], A[1])
            det = jdot(A[0], c0)
            Xa.append([(c0[k] + c1[k] + c2[k]) / det for k in range(3)])
        for k in range(3):
            om = [arb(0)] * 3
            om[k] = arb(1)
            rig.append([x for v in range(len(X)) for x in jcross(om, Xa[v])])
        Rb = arb_mat(rig).transpose()
        MtM = Mm.transpose() * Mm
        MtR = Mm.transpose() * Rb
        Ginv = (Rb.transpose() * Rb).inv()
        MPM = MtR * Ginv * MtR.transpose()
        Wperp = MtM - MPM  # M^T (I-P) M
        Hm = to_mat(H)
        # float generalized eigenvalue on {gV.d=0} modulo rigid
        Hf = np.array([[float(Hm[i, j].mid()) for j in range(n)] for i in range(n)])
        Wf = np.array([[float(Wperp[i, j].mid()) for j in range(n)] for i in range(n)])
        rigf = np.array([[float(x.mid()) for x in r] for r in rigid_basis(m)])
        gVf = np.array([float(x.mid()) for x in gV])
        Cn = np.vstack([gVf, rigf])
        _, sv2, Vt = np.linalg.svd(Cn)
        Z = Vt[7:].T
        Hz, Wz = Z.T @ Hf @ Z, Z.T @ Wf @ Z
        Lw = np.linalg.cholesky(Wz)
        Li = np.linalg.inv(Lw)
        lam = np.linalg.eigvalsh(Li @ Hz @ Li.T)
        print(f"cell {s} ({G.TYPE[s]}): tangent dim mod rigid {Z.shape[1]}; "
              f"min of d^T H d / |(I-P)u|^2 = {lam.min():.6f} (record needs >= 0.04); "
              f"Hessian on tangent: min eig {np.linalg.eigvalsh(Hz).min():.6f}")
        print(f"   rigid directions in kernel: max |H r| = {np.abs(Hf @ rigf.T).max():.2e}")
        out[s] = lam.min()
        if gval is None:
            continue
        alpha, kappa = arb(20), arb(1)
        K = [[Hm[i, j] - gval * Wperp[i, j] + kappa * MPM[i, j] + alpha * gV[i] * gV[j]
              for j in range(n)] for i in range(n)]
        ok, k, piv = ldl_positive(K)
        print(f"   interval LDL of H - {gval.str(3)}*M^T(I-P)M + MPM + 20 gV gV^T: "
              f"{'POSITIVE DEFINITE' if ok else 'FAILED at pivot %d' % k}; min pivot {piv.str(6)}")
    print(f"total {time.time()-t0:.0f}s")
    return out


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "none")
