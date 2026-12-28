"""Exact-arithmetic check of moment conservation in Wang, Yang & Shu (2015),
Entropy 17, 7713, Eqs. (1), (3)-(5), (12c), (16)-(19). Uses only sympy.
Independent re-derivation; does not use any code from the record under review."""
import random
import sympy as sp
from sympy import Rational as R

# D2Q9, numbering as in Eq. (16): 1=(1,0) 2=(0,1) 3=(-1,0) 4=(0,-1) 5=(1,1) 6=(-1,1) 7=(-1,-1) 8=(1,-1)
E9 = [(0, 0), (1, 0), (0, 1), (-1, 0), (0, -1), (1, 1), (-1, 1), (-1, -1), (1, -1)]
W9 = [R(4, 9)] + [R(1, 9)] * 4 + [R(1, 36)] * 4
CS2 = R(1, 3)
E4_DIAG = [(1, 1), (-1, 1), (-1, -1), (1, -1)]
E4_AXIS = [(1, 0), (0, 1), (-1, 0), (0, -1)]


def feq(rho, u, v):  # Eq. (4)
    out = []
    for (ex, ey), w in zip(E9, W9):
        eu = ex * u + ey * v
        out.append(rho * w * (1 + eu / CS2 + (eu**2 - CS2 * (u * u + v * v)) / (2 * CS2**2)))
    return out


def geq(T, u, v, E):  # Eq. (5)
    return [T / 4 * (1 + 2 * (ex * u + ey * v)) for ex, ey in E]


def mom(f, E):
    m0 = sum(f)
    m1 = (sum(fi * e[0] for fi, e in zip(f, E)), sum(fi * e[1] for fi, e in zip(f, E)))
    m2 = (sum(fi * e[0] ** 2 for fi, e in zip(f, E)), sum(fi * e[0] * e[1] for fi, e in zip(f, E)),
          sum(fi * e[1] ** 2 for fi, e in zip(f, E)))
    return m0, m1, m2


print("== A. Symbolic moments of Eq. (4) (D2Q9) and Eq. (5) (D2Q4) ==")
rho, u, v, T, tau = sp.symbols("rho u v T tau", positive=True)
m0, m1, m2 = mom(feq(rho, u, v), E9)
print("sum feq - rho       =", sp.simplify(m0 - rho))
print("sum e feq - rho u   =", [sp.simplify(m1[0] - rho * u), sp.simplify(m1[1] - rho * v)])
print("sum ee feq - (rho uu + rho cs2 I) =", [sp.simplify(m2[0] - rho * u * u - rho * CS2),
                                             sp.simplify(m2[1] - rho * u * v), sp.simplify(m2[2] - rho * v * v - rho * CS2)])
for name, E in (("diagonal (+-1,+-1)", E4_DIAG), ("axial (+-1,0),(0,+-1)", E4_AXIS)):
    g0, g1, g2 = mom(geq(T, u, v, E), E)
    print(f"Eq.(5) on {name}: sum g = {sp.simplify(g0)}, sum e g = ({sp.factor(g1[0])}, {sp.factor(g1[1])}),"
          f" sum ee g = ({sp.simplify(g2[0])}, {sp.simplify(g2[1])}, {sp.simplify(g2[2])})")

print("\n== B. Symbolic BGK collision, Eq. (1) right-hand side ==")
fs = sp.symbols("f0:9")
r_ = sum(fs)
ux = sum(fi * e[0] for fi, e in zip(fs, E9)) / r_
uy = sum(fi * e[1] for fi, e in zip(fs, E9)) / r_
fe = feq(r_, ux, uy)
post = [fi + (fei - fi) / tau for fi, fei in zip(fs, fe)]
pm0, pm1, _ = mom(post, E9)
print("sum f_post - sum f       =", sp.simplify(pm0 - r_))
print("sum e f_post - sum e f   =", [sp.simplify(pm1[0] - ux * r_), sp.simplify(pm1[1] - uy * r_)])

print("\n== C. Exact random rational collisions ==")
rng = random.Random(20151113)
bad = 0
for k in range(200):
    f = [R(rng.randint(1, 400), rng.randint(1, 97)) for _ in range(9)]
    t = R(rng.randint(51, 400), 100)
    rr = sum(f)
    uu = sum(fi * e[0] for fi, e in zip(f, E9)) / rr
    vv = sum(fi * e[1] for fi, e in zip(f, E9)) / rr
    fp = [fi + (q - fi) / t for fi, q in zip(f, feq(rr, uu, vv))]
    a0, a1, _ = mom(fp, E9)
    if a0 != rr or a1 != (rr * uu, rr * vv):
        bad += 1
print("200 random rational D2Q9 collisions, nonzero 0th/1st residuals:", bad)

print("\n== D. LBFS interface reconstruction, Eqs. (17)-(19), exact rationals ==")
# interface at x=0, normal along x; cell i centre (-1/2, 0), cell i+1 centre (1/2, 0); dx=1


def rand_state():
    return {k: R(rng.randint(-30, 30), rng.randint(20, 90)) for k in ("drx", "dry", "dux", "duy", "dvx", "dvy", "dTx", "dTy")} | {
        "rho": 1 + R(rng.randint(-20, 20), 97), "u": R(rng.randint(-15, 15), 101), "v": R(rng.randint(-15, 15), 103),
        "T": 1 + R(rng.randint(-20, 20), 89)}


def interp(c, xc, x, y):  # Eq. (18), first-order Taylor from cell centre
    dx, dy = x - xc, y
    return (c["rho"] + dx * c["drx"] + dy * c["dry"], c["u"] + dx * c["dux"] + dy * c["duy"],
            c["v"] + dx * c["dvx"] + dy * c["dvy"], c["T"] + dx * c["dTx"] + dy * c["dTy"])


def side_cell(L, Rc, x, on_iface):
    if x < 0:
        return L, R(-1, 2)
    if x > 0:
        return Rc, R(1, 2)
    return (L, R(-1, 2)) if on_iface == "L" else (Rc, R(1, 2))


def reconstruct(L, Rc, dt, tv, tc, on_iface):
    fe_up, ge_up = [], []
    for a, (ex, ey) in enumerate(E9):  # f_alpha^eq(r - e_alpha dt)
        x, y = -ex * dt, -ey * dt
        c, xc = side_cell(L, Rc, x, on_iface)
        r1, u1, v1, _ = interp(c, xc, x, y)
        fe_up.append(feq(r1, u1, v1)[a])
    for a, (ex, ey) in enumerate(E4_AXIS):
        x, y = -ex * dt, -ey * dt
        c, xc = side_cell(L, Rc, x, on_iface)
        r1, u1, v1, T1 = interp(c, xc, x, y)
        ge_up.append(geq(T1, u1, v1, E4_AXIS)[a])
    rI = sum(fe_up)  # Eq. (19a)
    uI = sum(q * e[0] for q, e in zip(fe_up, E9)) / rI  # Eq. (19b)
    vI = sum(q * e[1] for q, e in zip(fe_up, E9)) / rI
    TI = sum(ge_up)  # Eq. (19c)
    feI = feq(rI, uI, vI)
    fneq = [-tv * (a - b) for a, b in zip(feI, fe_up)]  # Eq. (17a)
    fhat = [a + (1 - 1 / (2 * tv)) * b for a, b in zip(feI, fneq)]  # Eq. (13)
    gneq = [-tc * (a - b) for a, b in zip(geq(TI, uI, vI, E4_AXIS), ge_up)]  # Eq. (17b)
    return dict(rI=rI, uI=uI, vI=vI, TI=TI, feI=feI, fneq=fneq, fhat=fhat, gneq=gneq)


bad01, bad_g0, n2diff, maxden = 0, 0, 0, 0
for k in range(100):
    L, Rc = rand_state(), rand_state()
    dt = R(rng.randint(1, 9), 20)
    tv = R(rng.randint(51, 300), 100)
    tc = R(rng.randint(51, 300), 100)
    out = {}
    for side in ("L", "R"):
        o = reconstruct(L, Rc, dt, tv, tc, side)
        n0, n1, n2 = mom(o["fneq"], E9)
        h0, h1, _ = mom(o["fhat"], E9)
        if n0 != 0 or n1 != (0, 0) or h0 != o["rI"] or h1 != (o["rI"] * o["uI"], o["rI"] * o["vI"]):
            bad01 += 1
        if sum(o["gneq"]) != 0:
            bad_g0 += 1
        maxden = max(maxden, max(int(sp.fraction(q)[1]) for q in o["fhat"]))
        out[side] = (o, n2)
    if out["L"][1] != out["R"][1]:
        n2diff += 1
    if k == 0:
        oL, oR = out["L"][0], out["R"][0]
        print("example 0: dt =", dt, " tau_v =", tv)
        print("  rho_I (L / R assignment of on-interface points, float):", float(oL["rI"]), "/", float(oR["rI"]))
        print("  exact sum fneq, sum e fneq (L):", mom(oL["fneq"], E9)[:2], " (R):", mom(oR["fneq"], E9)[:2])
        print("  sum ee fneq (L, float):", [float(q) for q in out["L"][1]])
        print("  sum ee fneq (R, float):", [float(q) for q in out["R"][1]])
        print("  first moment of gneq (L, float), not required to vanish:", [float(q) for q in mom(oL["gneq"], E4_AXIS)[1]])
print("100 random interfaces x 2 side assignments: 0th/1st moment failures of fneq or fhat:", bad01)
print("zeroth-moment failures of gneq:", bad_g0)
print("cases where 2nd moment of fneq differs between L/R assignment:", n2diff, "of 100")
print("largest denominator of fhat entries: %d decimal digits, %d bits" % (len(str(maxden)), maxden.bit_length()))

print("\n== E. Negative control: break Eq. (19b) by using cell-centre velocity of cell i ==")
L, Rc = rand_state(), rand_state()
o = reconstruct(L, Rc, R(1, 5), R(3, 2), R(3, 2), "L")
feI_bad = feq(o["rI"], L["u"], L["v"])
fe_up = [a + b / R(3, 2) for a, b in zip(o["feI"], o["fneq"])]
fneq_bad = [-R(3, 2) * (a - b) for a, b in zip(feI_bad, fe_up)]
print("first moment of fneq with wrong interface velocity:", [float(q) for q in mom(fneq_bad, E9)[1]])
