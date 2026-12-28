"""Independent recomputation (part 1): controls, tables, roots, exact Temple endpoint signs, observables, mutations."""
import itertools, sys, time
from fractions import Fraction as Fr
from math import lcm
import numpy as np, scipy.linalg as la, scipy.sparse.linalg as sla
from scipy.optimize import brentq
import osl_ham as H

np.set_printoptions(linewidth=150)
T0 = time.time()

# ---------- 2x2 control (dense Pauli products, independent of osl_ham) ----------
sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1., -1.]).astype(complex)
def op(o, i, n):
    m = np.eye(1)
    for k in range(n):
        m = np.kron(m, o if k == i else np.eye(2))
    return m
def ss(i, j, n):
    return sum(op(o, i, n) @ op(o, j, n) for o in (sx, sy, sz)) / 4
edges = [(0, 1), (0, 2), (1, 3), (2, 3)]; diags = [(0, 3), (1, 2)]
worst = 0
for g in (0, 0.5, 0.55, 1):
    Hm = sum(ss(i, j, 4) for i, j in edges) + g * sum(ss(i, j, 4) for i, j in diags)
    ev = np.sort(la.eigvalsh(Hm))
    ana = []
    for u in (0, 1):
        for v in (0, 1):
            Q = u * (u + 1) + v * (v + 1)
            for s in range(abs(u - v), u + v + 1):
                ana += [(s * (s + 1) + (g - 1) * Q - 3 * g) / 2] * (2 * s + 1)
    worst = max(worst, np.max(np.abs(ev - np.sort(ana))))
    if g == 0:
        vals, cnt = np.unique(np.round(ev, 9), return_counts=True)
        print("2x2 g=0 levels", vals, "multiplicities", cnt)
print("2x2 max |numeric - analytic| = %.2e" % worst)
Hd = sum(ss(i, j, 4) for i, j in edges + [(0, 1)])
print("2x2 duplicate (0,1): E0 = %.8f  Tr H = %.3g  Tr H^2 = %.6g (correct: %.6g)" % (
    la.eigvalsh(Hd)[0], np.trace(Hd).real, np.trace(Hd @ Hd).real,
    np.trace(np.linalg.matrix_power(sum(ss(i, j, 4) for i, j in edges), 2)).real))

# ---------- 4x4 ----------
cls = H.bond_classes()
print("bond counts", {k: len(v) for k, v in cls.items()}, " Sz=0 dim", H.DIM)
M = H.class_matrices()
SECT = {}
for name, q in [("A", (1, 1, 1)), ("S", (1, -1, 1)), ("T", (-1, 1, -1))]:
    Un, U, nr = H.sector_basis(H.d4z_sector(*q))
    SECT[name] = dict(Un=Un, U=U, nr=nr, P=H.project(M, Un), q=q)
    print("sector", name, "(Rx,Rd,Z)=", q, "dim", Un.shape[1])

def sect_H(name, g, a, b, Mc_coef=None):
    P = SECT[name]["P"]
    c = g * b if Mc_coef is None else Mc_coef
    return (P["M0"] + g * P["M2"] + a * P["Ma"] + c * P["Mc"]) / 4

def low(name, g, a, b, k=1):
    return la.eigh(sect_H(name, g, a, b), subset_by_index=[0, k - 1])

def F(g, a, b):
    return low("S", g, a, b)[0][0] - low("T", g, a, b)[0][0]

# cross-check against unblocked Sz=0 Lanczos with S^2 labels at the corners
Mall = H.allpair_matrix()
print("\nCorner check vs unblocked Sz=0 eigsh (lowest 3 levels, S(S+1)):")
for g in (0.5, 0.55):
    for a, b in [(0, 0), (0.1, 0), (0, 0.1), (0.1, 0.1)]:
        w, v = sla.eigsh(H.ham4(M, g, a, b) / 4, k=6, which="SA", tol=0)
        o = np.argsort(w); w, v = w[o], v[:, o]
        s2 = [12 + v[:, k] @ (Mall @ v[:, k]) / 2 for k in range(3)]
        e0 = low("A", g, a, b)[0][0]; es = low("S", g, a, b)[0][0]; et = low("T", g, a, b)[0][0]
        d = max(abs(w[0] - e0), abs(min(es, et) - w[1]), abs(max(es, et) - w[2]))
        print("  g=%.2f a=%.2f b=%.2f  E=%s S(S+1)=%s  E4=%.9f  sector-vs-Lanczos max diff %.1e" % (
            g, a, b, np.round(w[:3], 9), np.round(s2, 6), w[3], d))

print("\nCorner table F = E_s - E_t:")
for a, b in [(0, 0), (0.1, 0), (0, 0.1), (0.1, 0.1)]:
    print("  (a,b)=(%.2f,%.2f)  F(0.50)=%+.12f  F(0.55)=%+.12f" % (a, b, F(0.5, a, b), F(0.55, a, b)))
print("delta=0.02: F(0.50,0,0.02)=%+.12f  F(0.55,0.02,0)=%+.12f" % (F(0.5, 0, 0.02), F(0.55, 0.02, 0)))
print("3.30%%: F(0.50,0,0.033)=%+.3e  F(0.55,0.033,0)=%+.3e" % (F(0.5, 0, 0.033), F(0.55, 0.033, 0)))
print("3.31%%: F(0.50,0,0.0331)=%+.3e  F(0.55,0,0.0331)=%+.3e" % (F(0.5, 0, 0.0331), F(0.55, 0, 0.0331)))

# ---------- roots ----------
ROOTS = [  # name, function of x -> (g,a,b), bracket, stated interval (j1j2-edge-crossing)
    ("open g", lambda x: (x, 0, 0), (0.5, 0.55), ("0.52230389108", "0.52230389110")),
    ("a=0,b=0.02 g", lambda x: (x, 0, Fr("0.02")), (0.5, 0.55), ("0.50863731710", "0.50863731712")),
    ("a=0.02,b=0 g", lambda x: (x, Fr("0.02"), 0), (0.5, 0.55), ("0.53107901244", "0.53107901246")),
    ("g=0.50,a=0 b0", lambda x: (Fr("0.5"), 0, x), (0.0, 0.1), ("0.03301782237", "0.03301782239")),
    ("g=0.55,b=0 a0", lambda x: (Fr("0.55"), x, 0), (0.0, 0.1), ("0.06375835093", "0.06375835095")),
    ("g=0.50,a=b=t t0", lambda x: (Fr("0.5"), x, x), (0.0, 0.1), ("0.09813472225", "0.09813472227")),
]
if len(sys.argv) > 1:  # extra intervals file: name|lo|hi per line (same order of names)
    extra = [l.strip().split("|") for l in open(sys.argv[1]) if l.strip()]
else:
    extra = []

def fl(p):
    return tuple(float(x) for x in p)

# ---------- exact Temple bound ----------
def exact_bounds(name, g, a, b, sigma_margin=1e-6):
    """Rigorous (given sigma <= second eigenvalue of the sector) bounds on lowest sector eigenvalue."""
    g, a, b = Fr(g), Fr(a), Fr(b)
    w, y = low(name, float(g), float(a), float(b), k=2)
    s = SECT[name]
    c = np.rint(y[:, 0] / s["nr"] * 2.0 ** 40).astype(np.int64)
    v = s["U"] @ c                                   # exact integers, exactly in the sector
    assert np.max(np.abs(v)) < 2 ** 52
    Wk = {k: (M[k] @ v) for k in M}                   # exact int64 (|entries| < 2^59)
    coef = {"M0": Fr(1), "M2": g, "Ma": a, "Mc": g * b}
    D = lcm(*[x.denominator for x in coef.values()])
    vi = [int(x) for x in v]
    Wint = [0] * len(vi)
    for k, cf in coef.items():
        m = int(cf * D)
        if m:
            wk = Wk[k].tolist()
            for n in range(len(vi)):
                Wint[n] += m * wk[n]
    vv = sum(x * x for x in vi); vW = sum(x * y for x, y in zip(vi, Wint)); WW = sum(x * x for x in Wint)
    rho4 = Fr(vW, D * vv)
    eps4 = Fr(WW, D * D * vv) - rho4 * rho4
    rho, eps2 = rho4 / 4, eps4 / 16
    sigma = Fr(float(w[1]) - sigma_margin)
    assert rho < sigma
    lo = rho - eps2 / (sigma - rho)
    return lo, rho, float(w[1]), float(eps2)

def certify(par):
    lo_s, up_s, l2s, e2s = exact_bounds("S", *par)
    lo_t, up_t, l2t, e2t = exact_bounds("T", *par)
    if lo_s - up_t > 0:
        sign = "+"; marg = lo_s - up_t
    elif up_s - lo_t < 0:
        sign = "-"; marg = up_s - lo_t
    else:
        sign = "?"; marg = 0
    return sign, float(marg), (l2s, l2t, e2s, e2t)

print("\nRoots (brentq, xtol 1e-15) and exact endpoint sign certificates:")
for idx, (name, par, br, (slo, shi)) in enumerate(ROOTS):
    r = brentq(lambda x: F(*fl(par(x))), *br, xtol=1e-15, rtol=1e-15)
    ivals = [("orig", slo, shi)] + [("extra", e[1], e[2]) for e in extra if e[0] == str(idx)]
    for tag, lo, hi in ivals:
        inside = Fr(lo) < Fr(r) < Fr(hi)
        sl, ml, info_l = certify(par(Fr(lo)))
        sh, mh, info_h = certify(par(Fr(hi)))
        print("  %-17s root=%.14f  %s [%s, %s] inside=%s  sign(lo)=%s (%.2e) sign(hi)=%s (%.2e)  lam2(S,T)=(%.6f,%.6f) eps2<=%.1e" % (
            name, r, tag, lo, hi, inside, sl, ml, sh, mh, info_l[0], info_l[1], max(info_l[2], info_l[3])))

# ---------- open-boundary observables ----------
print("\nOpen-boundary observables:")
def bondop(pairs_w):
    out = None
    for (i, j), wgt in pairs_w:
        m = H.bond_matrix([(i, j)]).astype(float) * (wgt / 4.0)
        out = m if out is None else out + m
    return out
eps = [(-1) ** (x + y) for (x, y) in H.XY]
stag = bondop([((i, j), eps[i] * eps[j]) for i, j in itertools.combinations(range(H.N), 2)])
hor = [((x + 4 * y, x + 1 + 4 * y), (-1) ** x) for y in range(4) for x in range(3)]
ver = [((x + 4 * y, x + 4 * (y + 1)), (-1) ** y) for x in range(4) for y in range(3)]
Dx = bondop(hor) / 12; Dy = bondop(ver) / 12
for g in (0.5, 0.55):
    w0, y0 = low("A", g, 0, 0)
    psi = SECT["A"]["Un"] @ y0[:, 0]
    E0 = w0[0]; Es = low("S", g, 0, 0)[0][0]; Et = low("T", g, 0, 0)[0][0]
    Ms2 = (12 + psi @ (stag @ psi) * 2) / 256      # sum_{i,j} = 12 + 2 sum_{i<j}
    out = {"E0/16": E0 / 16, "S(pi,pi)": 16 * Ms2, "Ms^2": Ms2}
    for lab, D, (b1, b2) in [("x", Dx, ((4, 5), (6, 7))), ("y", Dy, ((1, 5), (9, 13)))]:
        Dp = D @ psi
        B1 = bondop([(b1, 1)]); B2 = bondop([(b2, 1)])
        mb1 = psi @ (B1 @ psi); mb2 = psi @ (B2 @ psi); mbb = (B1 @ psi) @ (B2 @ psi)
        out.update({"<D%s>" % lab: psi @ Dp, "<D%s^2>" % lab: Dp @ Dp, "var%s" % lab: Dp @ Dp - (psi @ Dp) ** 2,
                    "<B>%s" % lab: mb1, "<B'>%s" % lab: mb2, "<BB'>%s" % lab: mbb, "conn%s" % lab: mbb - mb1 * mb2})
    out.update({"Es-E0": Es - E0, "Et-E0": Et - E0})
    print("  g=%.2f" % g)
    for k, v in out.items():
        print("     %-10s %.9f" % (k, v))

# ---------- mutations ----------
print("\nMutations (F at a few points; correct model first):")
pts = [(0.5, 0, 0.1), (0.5, 0.1, 0), (0.5, 0.1, 0.1), (0.55, 0.1, 0.1), (0.5, 0, 0.02)]
print("  correct      ", ["%+.9f" % F(*p) for p in pts])
Mdrop = H.class_matrices(drop=((0, 15),))
def F_mut(Mm, g, a, b, cmode):
    def l(q):
        Un = SECT[q]["Un"]; P = H.project(Mm, Un) if Mm is not M else SECT[q]["P"]
        aa, cc = a, g * b
        if cmode == "b": cc = b
        if cmode == "swap": aa, cc = b, g * a
        return la.eigh((P["M0"] + g * P["M2"] + aa * P["Ma"] + cc * P["Mc"]) / 4, subset_by_index=[0, 0])[0][0]
    return l("S") - l("T")
print("  drop (0,15)  ", ["%+.9f" % F_mut(Mdrop, *p, None) for p in pts], " Mc bonds:", len(H.bond_classes(drop=((0, 15),))["Mc"]))
print("  Mc coef b    ", ["%+.9f" % F_mut(M, *p, "b") for p in pts])
print("  swap a<->b   ", ["%+.9f" % F_mut(M, *p, "swap") for p in pts])
print("  b0 under mutations (root of F(0.5,0,b)):",
      ["%.9f" % brentq(lambda x: F_mut(Mm, 0.5, 0, x, cm), 0, 0.1, xtol=1e-13) if F_mut(Mm, 0.5, 0, 0.1, cm) < 0 else "none"
       for Mm, cm in [(Mdrop, None), (M, "b")]],
      " swap: F(0.5,0,0.1)=%+.6f" % F_mut(M, 0.5, 0, 0.1, "swap"))
print("\ntotal time %.1f s" % (time.time() - T0))
