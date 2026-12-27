"""Independent rebuild of the finite-radius matrices (3) of kelvin-a15-local, local.md section 4-5.

Own code; the inequalities (1), (2), the coplanarity and volume bounds of
local.md section 4 were re-derived by hand. Differences from the record's
certificate.py: the coplanarity multipliers are one free vector per face in
range(Pi) (not 5 symmetric marks), solved together with b and p from
grad E = 0 in all vertex coordinates; the constants M, mu are recomputed.
Ball arithmetic (python-flint arb), interval LDL^T.
Usage: python -I finitecert.py
"""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from flint import arb, arb_mat, ctx

import a15geom as G
from cellcheck import LINEAR, PRODUCT, BNAMES, jcross, jdot, ldl_positive

ctx.prec = 256
ZERO, ONE = arb(0), arb(1)
C = arb(2).root(3)

ROWS = [  # rho, h, ring-sharpened sigma?, alpha_D, alpha_T, beta_D, beta_T, g   (local.md table)
    (0, 2, False, 10, 10, 1, 1, "0.020"),
    ("0.025", 2, False, 4, 4, "0.06", "0.06", "0.012"),
    ("0.05", 2, False, "1.7", 2, "0.03", "0.04", "0.002"),
    ("0.05", 1, False, "1.7", 2, "0.03", "0.04", "0.0025"),
    ("0.05", 1, True, "1.7", 2, "0.03", "0.04", "0.003"),
]
MCONST = {"A": ("1.85", "1.58"), "B": ("1.51", "0.97"), "H": ("2.08", "2.19")}


def q(x):
    from fractions import Fraction
    f = Fraction(str(x))
    return arb(f.numerator) / f.denominator


def zeros(r, c):
    return arb_mat(r, c)


def eye(n):
    M = arb_mat(n, n)
    for i in range(n):
        M[i, i] = ONE
    return M


class Ref:
    def __init__(self, s):
        self.cell = cell = G.Cell(s)
        w = lambda t: 4 * C - 5 if G.TYPE[t] == "D" else ZERO
        a0 = []
        for r, t in zip(cell.r, cell.nbr):
            h = (arb(G.dot(r, r)) + w(s) - w(t)) / 2
            a0.append([arb(x) / h for x in r])
        self.X = []
        for v in range(len(cell.X)):
            A = [a0[f] for f in cell.tri[v]]
            c0, c1, c2 = jcross(A[1], A[2]), jcross(A[2], A[0]), jcross(A[0], A[1])
            det = jdot(A[0], c0)
            self.X.append([(c0[k] + c1[k] + c2[k]) / det for k in range(3)])
        self.nv = len(self.X)
        self.n = 3 * self.nv
        self.ftype = []
        for r, t in zip(cell.r, cell.nbr):
            rr = G.dot(r, r)
            self.ftype.append("H" if rr == 4 else ("A" if rr == 5 else "B"))


def face_data(ref, f):
    cyc = ref.cell.faces[f]
    m = len(cyc)
    X = [ref.X[v] for v in cyc]
    n = ref.n
    B0 = [ZERO] * 3
    for j in range(m):
        cr = jcross(X[j], X[(j + 1) % m])
        B0 = [B0[k] + cr[k] / 2 for k in range(3)]
    A = jdot(B0, B0).sqrt()
    nn = [x / A for x in B0]
    Xbar = [sum((x[k] for x in X[1:]), X[0][k]) / m for k in range(3)]
    # B1 = 1/2 sum_j u_j x e_j, e_j = X_{j+1} - X_{j-1}
    MB = zeros(3, n)
    esq = ZERO
    for j in range(m):
        e = [X[(j + 1) % m][k] - X[j - 1][k] for k in range(3)]
        esq += jdot(e, e)
        v = cyc[j]
        # (u x e)_i = u_{i+1} e_{i+2} - u_{i+2} e_{i+1}
        for i in range(3):
            MB[i, 3 * v + (i + 1) % 3] += e[(i + 2) % 3] / 2
            MB[i, 3 * v + (i + 2) % 3] -= e[(i + 1) % 3] / 2
    # B2_i = 1/2 sum_j (u_j x u_{j+1})_i as symmetric matrices
    QB = [zeros(n, n) for _ in range(3)]
    for j in range(m):
        a, b = cyc[j], cyc[(j + 1) % m]
        for i in range(3):
            i1, i2 = (i + 1) % 3, (i + 2) % 3
            for (p_, r_, s_) in ((3 * a + i1, 3 * b + i2, 1), (3 * a + i2, 3 * b + i1, -1)):
                QB[i][p_, r_] += arb(s_) / 4
                QB[i][r_, p_] += arb(s_) / 4
    # centring, Pi
    Zc = [[X[j][k] - Xbar[k] for k in range(3)] for j in range(m)]
    e1 = Zc[0]
    l1 = jdot(e1, e1).sqrt()
    e1 = [x / l1 for x in e1]
    e2 = jcross(nn, e1)
    E = arb_mat([[ONE, jdot(Zc[j], e1), jdot(Zc[j], e2)] for j in range(m)])
    Pi = eye(m) - E * (E.transpose() * E).inv() * E.transpose()
    t = sum((jdot(z, z) for z in Zc), ZERO)
    d = sum((jdot(jcross(Zc[i], Zc[j]), jcross(Zc[i], Zc[j])) for i in range(m) for j in range(i + 1, m)), ZERO)
    return dict(cyc=cyc, m=m, A=A, n=nn, B0=B0, Xbar=Xbar, MB=MB, QB=QB, Pi=Pi, esq=esq, t=t, d=d)


def solve_multipliers(refs, cps):
    """grad E = 0 in all vertex coordinates; unknowns b (6), p_D, p_T, face multipliers."""
    cols = BNAMES + ["pD", "pT"]
    blocks = []
    for ref in refs:
        fd = [face_data(ref, f) for f in range(len(ref.cell.faces))]
        ref.fd = fd
        for f, F in enumerate(fd):
            F["mucols"] = []
            for s in range(F["m"] - 3):
                cols.append((ref.cell.s, f, s))
                F["mucols"].append(len(cols) - 1)
    rows, rhs = [], []
    for ref in refs:
        n = ref.n
        ptype = "pD" if G.TYPE[ref.cell.s] == "D" else "pT"
        for i in range(n):
            row = [ZERO] * len(cols)
            const = ZERO
            v, k = divmod(i, 3)
            for F in ref.fd:
                const += sum((F["n"][a] / 2 * F["MB"][a, i] for a in range(3)), ZERO)
                pc = sum((F["Xbar"][a] / 3 * F["MB"][a, i] for a in range(3)), ZERO)
                if v in F["cyc"]:
                    pc += F["B0"][k] / 3 / F["m"]
                    jpos = F["cyc"].index(v)
                    for s, col in enumerate(F["mucols"]):
                        row[col] += F["Pi"][jpos, s] * F["B0"][k]
                row[cols.index(ptype)] += pc
            for name, sign, idx in cps[ref.cell.s]:
                for e in LINEAR[name]:
                    a, b = idx[int(e[0])], idx[int(e[1])]
                    coef = ZERO
                    if v == a:
                        coef = ref.X[a][k] - ref.X[b][k]
                    elif v == b:
                        coef = ref.X[b][k] - ref.X[a][k]
                    row[cols.index(name + e)] += arb(sign) / 2 * coef
            rows.append(row)
            rhs.append(-const)
    Af = np.array([[float(x.mid()) for x in r] for r in rows])
    sv = np.linalg.svd(Af, compute_uv=False)
    rank = int((sv > 1e-10 * sv[0]).sum())
    # choose independent rows by pivoted QR of A^T
    from scipy.linalg import qr
    _, _, piv = qr(Af.T, pivoting=True)
    chosen = sorted(piv[:len(cols)])
    sol = arb_mat([rows[i] for i in chosen]).solve(arb_mat([[rhs[i]] for i in chosen]))
    z = [sol[i, 0] for i in range(len(cols))]
    worst = 0.0
    for r, y in zip(rows, rhs):
        res = sum((a * x for a, x in zip(r, z)), ZERO) - y
        worst = max(worst, abs(float(res.mid())) + float(res.rad()))
    return cols, z, rank, len(rows), worst


def build_H(ref, cps, cols, z, row):
    rho, h, ring, aD, aT, bD, bT, g = row
    rho, g = q(rho), q(g)
    isD = G.TYPE[ref.cell.s] == "D"
    alpha, beta = (q(aD), q(bD)) if isD else (q(aT), q(bT))
    h = arb(h)
    val = dict(zip(cols, z))
    p = val["pD"] if isD else val["pT"]
    n = ref.n
    H = zeros(n, n)
    V1 = zeros(1, n)
    checks = []
    for f, F in enumerate(ref.fd):
        m = F["m"]
        Mc, muc = (q(x) for x in MCONST[ref.ftype[f]])
        checks.append(F["esq"] / 4 < Mc * Mc)
        checks.append(F["t"] > 2 * muc and F["d"] - muc * F["t"] + muc * muc > 0)
        sigma = ONE
        if ring:
            sigma = arb(119) / 125 if m == 5 else arb(87) / 100
        L = F["A"] + Mc * rho + rho * rho / 2
        nn = F["n"]
        Tm = arb_mat([[(ONE if i == j else ZERO) - nn[i] * nn[j] for j in range(3)] for i in range(3)])
        # C0 = p Xbar / 3 ; C1 = p ubar/3 + sum_j (Pi mu)_j u_j
        eta = [p / (3 * m)] * m
        for s, col in enumerate(F["mucols"]):
            for j in range(m):
                eta[j] += F["Pi"][j, s] * val[cols[col]]
        MC = zeros(3, n)
        for j, v in enumerate(F["cyc"]):
            for k in range(3):
                MC[k, 3 * v + k] += eta[j]
        C0 = [p * F["Xbar"][k] / 3 for k in range(3)]
        Qf = zeros(n, n)
        for i in range(3):
            Qf += F["QB"][i] * (nn[i] / 2 + C0[i])
        CB = MC.transpose() * F["MB"]
        Qf += (CB + CB.transpose()) * (ONE / 2)
        TB = Tm * F["MB"]
        Qf += TB.transpose() * TB * (ONE / (4 * L))
        # centring matrix for D_f
        Dm = zeros(n, n)
        for a_, va in enumerate(F["cyc"]):
            for b_, vb in enumerate(F["cyc"]):
                cval = (ONE if a_ == b_ else ZERO) - ONE / m
                for k in range(3):
                    Dm[3 * va + k, 3 * vb + k] += cval
        if rho != 0:
            MW = MC + TB * (ONE / (2 * L))
            Qf -= (Dm * (ONE / 10) + MW.transpose() * MW * arb(10)) * (sigma * rho / 4)
        H += Qf
        # P_f = |Pi (n . u_j)_j|^2
        N = zeros(m, n)
        for j, v in enumerate(F["cyc"]):
            for k in range(3):
                N[j, 3 * v + k] = nn[k]
        PN = F["Pi"] * N
        H += (PN.transpose() * PN - Dm * (rho * rho / (4 * muc))) * alpha
        # V1 = sum_f (B1 . Xbar + B0 . ubar)/3
        for i in range(n):
            vv, k = divmod(i, 3)
            t_ = sum((F["Xbar"][a] * F["MB"][a, i] for a in range(3)), ZERO)
            if vv in F["cyc"]:
                t_ += F["B0"][k] / m
            V1[0, i] += t_ / 3
    # allocation
    for name, sign, idx in cps[ref.cell.s]:
        half = arb(sign) / 2

        def lvec(e):
            a, b = idx[int(e[0])], idx[int(e[1])]
            L_ = zeros(1, n)
            for k in range(3):
                d = ref.X[a][k] - ref.X[b][k]
                L_[0, 3 * a + k] += d
                L_[0, 3 * b + k] -= d
            S_ = zeros(n, n)  # s_e = |u_a - u_b|^2 / 2
            for k in range(3):
                S_[3 * a + k, 3 * a + k] += ONE / 2
                S_[3 * b + k, 3 * b + k] += ONE / 2
                S_[3 * a + k, 3 * b + k] -= ONE / 2
                S_[3 * b + k, 3 * a + k] -= ONE / 2
            return L_, S_
        for e in LINEAR[name]:
            _, S_ = lvec(e)
            H += S_ * (half * val[name + e])
        for kk, qv in PRODUCT[name].items():
            le, se = lvec(kk[:2])
            lh, sh = lvec(kk[2:])
            coef = half * arb(qv) / 10000
            LL = le.transpose() * lh
            H += (LL + LL.transpose()) * (coef / 2)
            if rho != 0:
                ab = abs(coef)
                H -= (le.transpose() * le + lh.transpose() * lh + (se + sh) * (1 + rho)) * (ab * rho / 2)
    # volume, rigid, g
    H += (V1.transpose() * V1 - eye(n) * (h * h * rho * rho)) * beta
    Rg = zeros(6, n)
    for v in range(ref.nv):
        x = ref.X[v]
        for k in range(3):
            Rg[k, 3 * v + k] = ONE
        # (x cross u)_i
        for i in range(3):
            Rg[3 + i, 3 * v + (i + 2) % 3] += x[(i + 1) % 3]
            Rg[3 + i, 3 * v + (i + 1) % 3] -= x[(i + 2) % 3]
    H += Rg.transpose() * Rg * (ONE / 5)
    H -= eye(n) * g
    return H, all(checks)


def main():
    t0 = time.time()
    cells = [G.Cell(s) for s in range(8)]
    cps = G.copies(cells)
    refs = [Ref(0), Ref(2)]
    cols, z, rank, nrows, worst = solve_multipliers(refs, cps)
    print(f"stationarity in vertex coordinates: {nrows} equations, {len(cols)} unknowns, rank {rank}, "
          f"max |residual| {worst:.1e}")
    for nm, x in zip(cols[:8], z[:8]):
        print(f"  {nm} = {x.str(20, radius=False)}")
    for row in ROWS:
        for ref in refs:
            H, ok = build_H(ref, cps, cols, z, row)
            K = [[H[i, j] for j in range(ref.n)] for i in range(ref.n)]
            pos, k, piv = ldl_positive(K)
            Hf = np.array([[float(H[i, j].mid()) for j in range(ref.n)] for i in range(ref.n)])
            print(f"rho={row[0]} h={row[1]} ring={row[2]} g={row[7]} cell {G.TYPE[ref.cell.s]}: "
                  f"M,mu bounds {'ok' if ok else 'FAIL'}; interval LDL {'POSITIVE' if pos else 'FAILED at %d' % k}; "
                  f"min pivot {piv.str(5)}; float min eig {np.linalg.eigvalsh(Hf).min():.6f}", flush=True)
    # negative controls on the strongest row
    row = ROWS[-1]
    for label, mod in (("g=0.0032", lambda r: r[:7] + ("0.0032",)),
                       ("rho=0.06", lambda r: ("0.06",) + r[1:])):
        for ref in refs:
            H, ok = build_H(ref, cps, cols, z, mod(row))
            pos, k, piv = ldl_positive([[H[i, j] for j in range(ref.n)] for i in range(ref.n)])
            Hf = np.array([[float(H[i, j].mid()) for j in range(ref.n)] for i in range(ref.n)])
            print(f"control {label} cell {G.TYPE[ref.cell.s]}: LDL {'POSITIVE' if pos else 'FAILED'}; "
                  f"float min eig {np.linalg.eigvalsh(Hf).min():.6f}")
    saved = dict(PRODUCT["B"])
    PRODUCT["B"]["0314"] = 800
    for ref in refs[1:]:
        H, ok = build_H(ref, cps, cols, z, row)
        Hf = np.array([[float(H[i, j].mid()) for j in range(ref.n)] for i in range(ref.n)])
        pos, k, piv = ldl_positive([[H[i, j] for j in range(ref.n)] for i in range(ref.n)])
        print(f"control B0314 902->800 cell T: LDL {'POSITIVE' if pos else 'FAILED'}; float min eig {np.linalg.eigvalsh(Hf).min():.6f}")
    PRODUCT["B"].update(saved)
    print(f"total {time.time()-t0:.0f}s")


if __name__ == "__main__":
    main()
