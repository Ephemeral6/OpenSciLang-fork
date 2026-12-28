"""Recompute the specific rational cases listed in the record legacy-f23ee50676c1
(original.json, draft.artifact sections 3-5) with an independent implementation.
Only the inputs are taken from the record; the record's own script is not run."""
from fractions import Fraction as F
from math import lcm
import random

E9 = [(0, 0), (1, 0), (0, 1), (-1, 0), (0, -1), (1, 1), (-1, 1), (-1, -1), (1, -1)]
W9 = [F(4, 9)] + [F(1, 9)] * 4 + [F(1, 36)] * 4
CS2 = F(1, 3)
E4A = [(1, 0), (0, 1), (-1, 0), (0, -1)]
E4D = [(1, 1), (-1, 1), (-1, -1), (1, -1)]


def feq(r, u, v):
    return [r * w * (1 + 3 * (ex * u + ey * v) + F(9, 2) * (ex * u + ey * v) ** 2 - F(3, 2) * (u * u + v * v))
            for (ex, ey), w in zip(E9, W9)]


def M(f, E=E9):
    return (sum(f), (sum(a * e[0] for a, e in zip(f, E)), sum(a * e[1] for a, e in zip(f, E))),
            (sum(a * e[0] ** 2 for a, e in zip(f, E)), sum(a * e[0] * e[1] for a, e in zip(f, E)),
             sum(a * e[1] ** 2 for a, e in zip(f, E))))


print("A. single-cell collision")
f = [F(n, 36) for n in (17, 5, 4, 3, 4, 2, 1, 1, 1)]
m0, m1, m2 = M(f)
r, u, v = m0, m1[0] / m0, m1[1] / m0
print("  rho =", r, " u =", (u, v), " m1 =", m1, " m2xx(pre) =", m2[0])
for tau in (F(1), F(4, 5), F(3, 2)):
    fp = [a + (b - a) / tau for a, b in zip(f, feq(r, u, v))]
    p0, p1, p2 = M(fp)
    print("  tau", tau, "m0,m1 equal:", p0 == m0 and p1 == m1, " m2xx(post) =", p2[0])

print("B. streaming permutation on a 3x3 periodic grid (own random fill, seed 1)")
rng = random.Random(1)
g = {(i, j): [F(rng.randint(1, 40), 36) for _ in range(9)] for i in range(3) for j in range(3)}
new = {k: [None] * 9 for k in g}
for (i, j), fv in g.items():
    for a, (ex, ey) in enumerate(E9):
        new[((i + ex) % 3, (j + ey) % 3)][a] = fv[a]
tot = lambda G: (sum(M(x)[0] for x in G.values()), tuple(sum(M(x)[1][c] for x in G.values()) for c in (0, 1)))
print("  totals equal:", tot(g) == tot(new), " centre cell mass", M(g[(1, 1)])[0], "->", M(new[(1, 1)])[0])

print("C. equilibrium moments rho=6/5, u=(1/10,-1/20)")
r, u, v = F(6, 5), F(1, 10), F(-1, 20)
c0, c1, c2 = M(feq(r, u, v))
print("  m0 =", c0, " m1 =", c1, " m2 =", c2, " target m2 =", (r * u * u + r * CS2, r * u * v, r * v * v + r * CS2))
n, t = (F(3, 5), F(4, 5)), (F(-4, 5), F(3, 5))
Pn = (c2[0] * n[0] + c2[1] * n[1], c2[1] * n[0] + c2[2] * n[1])
print("  Pi n =", Pn, " F2 = n.Pi n =", n[0] * Pn[0] + n[1] * Pn[1], " F3 = t.Pi n =", t[0] * Pn[0] + t[1] * Pn[1])

print("D. LBFS interface, dt=1/4, record's linear fields")
cells = {"i": (F(-1, 2), F(1), (F(1, 20), F(1, 50)), (F(1, 10), F(0)), ((F(1, 100), F(0)), (F(-1, 100), F(1, 200)))),
         "j": (F(1, 2), F(21, 20), (F(3, 50), F(0)), (F(1, 10), F(1, 30)), ((F(1, 80), F(0)), (F(0), F(1, 100))))}


def state(x, y, on_iface):
    k = "i" if (x < 0 or (x == 0 and on_iface == "L")) else "j"
    xc, r0, u0, gr, gu = cells[k]
    dx = x - xc
    return (r0 + gr[0] * dx + gr[1] * y, u0[0] + gu[0][0] * dx + gu[0][1] * y, u0[1] + gu[1][0] * dx + gu[1][1] * y)


dt = F(1, 4)
for side in ("L", "R"):
    up = [feq(*state(-ex * dt, -ey * dt, side))[a] for a, (ex, ey) in enumerate(E9)]
    r0, (jx, jy), _ = M(up)
    fi = feq(r0, jx / r0, jy / r0)
    print("  side", side, ": rho_I =", r0, " jx =", jx, " jy =", jy)
    if side == "L":
        D = lcm(*(q.denominator for q in up + fi))
        print("  lcm of denominators of fe_up+fe_if =", D, "(", D.bit_length(), "bits,", len(str(D)), "digits )",
              " max|fe_if*D| =", max(abs(q * D) for q in fi), " max|fe_up*D| =", max(abs(q * D) for q in up))
    for tau in (F(3, 5), F(1), F(2)):
        fn = [-tau * (a - b) for a, b in zip(fi, up)]
        n0, n1, n2 = M(fn)
        fh = [a + (1 - 1 / (2 * tau)) * b for a, b in zip(fi, fn)]
        h2 = M(fh)[2]
        ok16 = True
        for nx, ny in ((1, 0), (0, 1), (F(3, 5), F(4, 5))):
            Fq, H = fi, fh
            r1 = nx * (Fq[1] - Fq[3] + Fq[5] - Fq[6] - Fq[7] + Fq[8]) + ny * (Fq[2] - Fq[4] + Fq[5] + Fq[6] - Fq[7] - Fq[8])
            r2 = nx * (H[1] + H[3] + H[5] + H[6] + H[7] + H[8]) + ny * (H[5] - H[6] + H[7] - H[8])
            r3 = nx * (H[5] - H[6] + H[7] - H[8]) + ny * (H[2] + H[4] + H[5] + H[6] + H[7] + H[8])
            ok16 &= (r1 == nx * jx + ny * jy and r2 == nx * h2[0] + ny * h2[1] and r3 == nx * h2[1] + ny * h2[2])
        extra = (" exact " + str(n2[0])) if (tau == 1 and side == "L") else ""
        print("    tau", tau, " m0 =", n0, " m1 =", n1, " m2xx(fneq) =", float(n2[0]), extra, " Eq.(16) rows1-3 ok:", ok16)

print("E. Eq.(5) with T=3/2, u=(1/10,1/25)")
T, u, v = F(3, 2), F(1, 10), F(1, 25)
for name, E in (("axial", E4A), ("diagonal", E4D)):
    gq = [T / 4 * (1 + 2 * (ex * u + ey * v)) for ex, ey in E]
    g0, g1, _ = M(gq, E)
    w2 = M([F(1, 4)] * 4, E)[2]
    print("  ", name, " sum g =", g0, " sum e g =", g1, " ratio to uT =", g1[0] / (u * T), " sum w ee =", w2, " g1-g3 =", gq[0] - gq[2])

print("F. negative f_eq at large u, and negative g_eq")
fe = feq(F(1), F(1), F(0))
print("  u=(1,0): f_eq =", [str(q) for q in fe], " m0 =", sum(fe), " m1 =", M(fe)[1])
fe = feq(F(1), F(-1), F(-1))
print("  u=(-1,-1): min f_eq =", min(fe), "at alpha", fe.index(min(fe)))
print("  u=(11/20,0): |u|^2 =", F(121, 400), "< 1/3:", F(121, 400) < CS2, "; g_eq for e=(-1,0) / T =", F(1, 4) * (1 - 2 * F(11, 20)))

print("G. Eq.(6a) vs kinematic form: nu=1/100, dt=1/4")
nu = F(1, 100)
tau = nu / (CS2 * F(1, 4)) + F(1, 2)
print("  tau =", tau, " mu=rho*nu (rho=6/5) =", F(6, 5) * nu, " (tau-1/2)*rho*cs2*dt =", (tau - F(1, 2)) * F(6, 5) * CS2 * F(1, 4))
