"""Part 2: roots by Brent's method, and exact-rational Temple sign checks at the interval endpoints.

Sign certificate (conditional): in the symmetry subspace of each state (singlet: Rx=+1, Rd=-1, Z=+1;
triplet M=0: Rx=-1, Rd=+1, Z=-1) the second eigenvalue is assumed >= SIGMA = -6.73 (checked numerically on a grid
in part3, and certified in the reviewed records).  For an exactly symmetrised integer vector v:
  rho = v.Hv/v.v (exact), eps^2 = |Hv|^2/|v|^2 - rho^2 (exact), Temple: rho - eps^2/(SIGMA-rho) <= lambda_1 <= rho.
"""
import math
from fractions import Fraction as Fr
import numpy as np
from scipy.optimize import brentq
import model as m

M, _ = m.matrices()
MI = {k: v.astype(np.int64) for k, v in M.items()}
SIGMA = Fr(-673, 100)

# D4 site group from generators, with words to get characters of 1D irreps
def compose(p, q):  # first q then p  (site i -> p[q[i]])
    return tuple(p[q[i]] for i in range(m.N))
gens = {"x": tuple(m.PERM_RX), "d": tuple(m.PERM_RD)}
group = {tuple(range(m.N)): ""}
frontier = [tuple(range(m.N))]
while frontier:
    nxt = []
    for p in frontier:
        for gname, gp in gens.items():
            q = compose(gp, p)
            if q not in group:
                group[q] = group[p] + gname
                nxt.append(q)
    frontier = nxt
assert len(group) == 8
GIDX = {p: m.site_perm_matrix(list(p)) for p in group}


def symmetrise_int(v, sx, sd, z):
    """Exact integer projection onto the 1D irrep (chi(Rx)=sx, chi(Rd)=sd) and flip parity z."""
    vi = np.rint(v / np.max(np.abs(v)) * 2.0 ** 40).astype(np.int64)
    acc = np.zeros(m.DIM, dtype=np.int64)
    for p, word in group.items():
        chi = 1
        for ch in word:
            chi *= sx if ch == "x" else sd
        acc += chi * m.apply_idx(GIDX[p], vi)
    acc = acc + z * m.apply_idx(m.IDX_FLIP, acc)
    return acc


def frac(s):
    return Fr(s) if isinstance(s, str) else Fr(s)


def exact_rq(vi, g, a, b):
    """Exact Rayleigh quotient and eps^2 of H = (M0+gM2+aMa+gbMc)/4 for integer vector vi."""
    g, a, b = frac(g), frac(a), frac(b)
    D = math.lcm(g.denominator, a.denominator, b.denominator)
    G, A, Bn = int(g * D), int(a * D), int(b * D)
    parts = {k: (MI[k] @ vi).astype(object) for k in MI}  # int64 exact (|entries| < 2^51)
    for k in parts:
        assert np.max(np.abs((MI[k] @ vi))) < 2 ** 62
    W = parts["nn"] * (D * D) + parts["nnn"] * (G * D) + parts["a"] * (A * D) + parts["c"] * (G * Bn)  # = 4 D^2 H v
    vo = vi.astype(object)
    vv = int(np.dot(vo, vo))
    vW = int(np.dot(vo, W))
    WW = int(np.dot(W, W))
    rho = Fr(vW, 4 * D * D * vv)
    nrm = Fr(WW, 16 * D ** 4 * vv)
    return rho, nrm - rho * rho


def bounds(g, a, b, which, vec_override=None):
    gf, af, bf = float(Fr(g)), float(Fr(a)), float(Fr(b))
    if which == "s":
        w, v = m.low(M, gf, af, bf, +1, k=3); vec = v[:, 1]; sym = (1, -1, 1)
    else:
        w, v = m.low(M, gf, af, bf, -1, k=2); vec = v[:, 0]; sym = (-1, 1, -1)
    if vec_override is not None:
        vec = vec_override(vec, sym, gf, af, bf)
    vi = symmetrise_int(vec, *sym)
    rho, e2 = exact_rq(vi, g, a, b)
    assert rho < SIGMA
    return rho - e2 / (SIGMA - rho), rho, e2


def Fsign(g, a, b, override=None):
    ls, us, e2s = bounds(g, a, b, "s", override)
    lt, ut, e2t = bounds(g, a, b, "t", override)
    lo, hi = ls - ut, us - lt
    sign = "+" if lo > 0 else ("-" if hi < 0 else "?")
    return sign, float(lo), float(hi), float(max(e2s, e2t))


def Ff(x, kind):
    g, a, b = {"g0": (x, 0, 0), "g_b": (x, 0, 0.02), "g_a": (x, 0.02, 0), "b0": (0.5, 0, x), "a0": (0.55, x, 0), "t0": (0.5, x, x)}[kind]
    w, _ = m.low(M, g, a, b, +1, k=3); u, _ = m.low(M, g, a, b, -1, k=2)
    return w[1] - u[0]


TABLE = [
    ("g0", "开边界 g", "0.52230389108", "0.52230389110", "+-"),
    ("g_b", "a=0,b=0.02 的 g", "0.50863731710", "0.50863731712", "+-"),
    ("g_a", "a=0.02,b=0 的 g", "0.53107901244", "0.53107901246", "+-"),
    ("b0", "g=0.50,a=0 的 b0", "0.03301782237", "0.03301782239", "+-"),
    ("a0", "g=0.55,b=0 的 a0", "0.06375835093", "0.06375835095", "-+"),
    ("t0", "g=0.50,a=b 的 t0", "0.09813472225", "0.09813472227", "+-"),
]
BRACKET = {"g0": (0.5, 0.55), "g_b": (0.5, 0.55), "g_a": (0.5, 0.55), "b0": (0.0, 0.1), "a0": (0.0, 0.1), "t0": (0.0, 0.1)}


def point(kind, x):
    return {"g0": (x, "0", "0"), "g_b": (x, "0", "0.02"), "g_a": (x, "0.02", "0"), "b0": ("0.5", "0", x), "a0": ("0.55", x, "0"), "t0": ("0.5", x, x)}[kind]


if __name__ == "__main__":
    print("== roots (Brent, float) and exact Temple endpoint signs, SIGMA = -6.73")
    for kind, lab, lo, hi, exp in TABLE:
        r = brentq(Ff, *BRACKET[kind], args=(kind,), xtol=1e-15, rtol=1e-15)
        inside = float(lo) < r < float(hi)
        s1 = Fsign(*point(kind, lo)); s2 = Fsign(*point(kind, hi))
        ok = (s1[0] + s2[0]) == exp
        print(f"{lab}: root={r:.13f} inside={inside}  F(lo) in [{s1[1]:+.4e},{s1[2]:+.4e}] sign {s1[0]}  "
              f"F(hi) in [{s2[1]:+.4e},{s2[2]:+.4e}] sign {s2[0]}  expected {exp} -> {'OK' if ok else 'FAIL'}  max eps^2={max(s1[3], s2[3]):.1e}")

    print("== negative control: interval shifted right by its width (both ends should share a sign)")
    for kind, lab, lo, hi, exp in TABLE:
        w = Fr(hi) - Fr(lo)
        lo2, hi2 = Fr(hi), Fr(hi) + w
        s1 = Fsign(*point(kind, lo2)); s2 = Fsign(*point(kind, hi2))
        print(f"{lab}: shifted signs {s1[0]}{s2[0]} -> {'detected' if s1[0] == s2[0] else 'NOT detected'}")

    print("== negative control: 10% random symmetric admixture in eigenvectors (Temple should fail to decide)")
    rng = np.random.default_rng(7)
    def spoil(vec, sym, g, a, b):
        r = rng.standard_normal(m.DIM)
        return vec / np.linalg.norm(vec) + 0.1 * r / np.linalg.norm(r)
    kind, lab, lo, hi, exp = TABLE[0]
    s1 = Fsign(*point(kind, lo), override=spoil)
    print(f"{lab} at lower end with spoiled vectors: sign {s1[0]}, interval [{s1[1]:+.3e},{s1[2]:+.3e}], eps^2={s1[3]:.2e} -> {'detected' if s1[0] == '?' else 'NOT detected'}")
