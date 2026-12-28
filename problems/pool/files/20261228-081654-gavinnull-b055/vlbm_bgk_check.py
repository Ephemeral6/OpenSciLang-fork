"""Independent exact check: VLBM pure-BGK collision moments (Bukreev et al., arXiv:2606.00641v1, Sect. 2.2).

f_eq_i = w_i (Q + c_i.Phi / cs2); BGK: f* = f - (f - f_eq)/tau.
All arithmetic in fractions.Fraction (exact); sympy for the general symbolic identity.
"""
import random
from fractions import Fraction as F
import sympy as sp

LATTICES = {
    "D2Q5": ([(0, 0), (1, 0), (-1, 0), (0, 1), (0, -1)], [F(1, 3)] + [F(1, 6)] * 4, F(1, 3)),
    "D3Q7": ([(0, 0, 0), (1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)],
             [F(1, 4)] + [F(1, 8)] * 6, F(1, 4)),
}
rng = random.Random(20261228)


def rq():
    return F(rng.randint(-40, 40), rng.randint(1, 13))


def m0(f):
    return sum(f)


def m1(f, c):
    d = len(c[0])
    return tuple(sum(fi * ci[a] for fi, ci in zip(f, c)) for a in range(d))


def feq(Q, Phi, c, w, cs2):
    return [wi * (Q + sum(ci[a] * Phi[a] for a in range(len(Phi))) / cs2) for ci, wi in zip(c, w)]


def bgk(f, fe, tau):
    return [fi - (fi - gi) / tau for fi, gi in zip(f, fe)]


def nonequilibrium_mode(c):
    # direction-space vector with zero 0th and 1st moments: weight on +x,-x minus +y,-y (second-moment mode)
    v = [F(0)] * len(c)
    for i, ci in enumerate(c):
        if ci[0] != 0:
            v[i] = F(1)
        elif ci[1] != 0:
            v[i] = F(-1)
    return v


results = []
for name, (c, w, cs2) in LATTICES.items():
    d = len(c[0])
    # 1. equilibrium moments
    ok_eq = True
    for _ in range(200):
        Q, Phi = rq(), tuple(rq() for _ in range(d))
        fe = feq(Q, Phi, c, w, cs2)
        ok_eq &= (m0(fe) == Q and m1(fe, c) == Phi)
    results.append((name, "feq: sum=Q, first moment=Phi (200 random rational cases)", ok_eq))
    # 2. random f: M0 conserved, deviation scaled by (1-1/tau)
    ok_a = ok_b = True
    for _ in range(500):
        f = [rq() for _ in c]
        Phi = tuple(rq() for _ in range(d))
        tau = rq()
        if tau == 0:
            continue
        fs = bgk(f, feq(m0(f), Phi, c, w, cs2), tau)
        ok_a &= m0(fs) == m0(f)
        ok_b &= all(m1(fs, c)[a] - Phi[a] == (1 - 1 / tau) * (m1(f, c)[a] - Phi[a]) for a in range(d))
    results.append((name, "M0 conserved exactly (500 cases, tau random rational != 0)", ok_a))
    results.append((name, "M1*-Phi == (1-1/tau)(M1-Phi) exactly (500 cases)", ok_b))
    # 3. iff cases
    f = [rq() for _ in c]
    Phi = tuple(rq() + 100 for _ in range(d))  # ensure M1 != Phi componentwise
    assert all(m1(f, c)[a] != Phi[a] for a in range(d))
    fs1 = bgk(f, feq(m0(f), Phi, c, w, cs2), F(1))
    results.append((name, "tau=1, M1!=Phi -> post M1 == Phi", m1(fs1, c) == Phi))
    fs2 = bgk(f, feq(m0(f), Phi, c, w, cs2), F(51, 100))
    results.append((name, "tau=0.51, M1!=Phi -> post M1 != Phi in every component",
                    all(m1(fs2, c)[a] != Phi[a] for a in range(d))))
    Q0 = F(7, 3)
    Phi0 = tuple(F(a + 1, 5) for a in range(d))
    g = [a + F(1, 10) * b for a, b in zip(feq(Q0, Phi0, c, w, cs2), nonequilibrium_mode(c))]
    fs3 = bgk(g, feq(m0(g), Phi0, c, w, cs2), F(51, 100))
    results.append((name, "tau=0.51, f!=feq but M1==Phi -> post M1 == Phi",
                    g != feq(Q0, Phi0, c, w, cs2) and m1(fs3, c) == Phi0))
    # partial match: only component 0 matched
    gp = list(g)
    Phip = (Phi0[0],) + tuple(p + 1 for p in Phi0[1:])
    fs4 = bgk(gp, feq(m0(gp), Phip, c, w, cs2), F(3, 2))
    mm = m1(fs4, c)
    results.append((name, "tau=3/2, only x-component matched before -> only x matched after",
                    mm[0] == Phip[0] and all(mm[a] != Phip[a] for a in range(1, d))))
    # 4. negative controls
    B, Bhat = F(2), F(1, 2)
    fs5 = bgk(f, feq(Bhat, Phi, c, w, cs2), F(51, 100))
    results.append((name, "NEG: homogenized zeroth target Bhat!=M0 -> M0 changes by (Bhat-M0)/tau",
                    m0(fs5) - m0(f) == (Bhat - m0(f)) / F(51, 100)))
    S = [wi * F(3, 7) for wi in w]
    fs6 = [a + s for a, s in zip(bgk(f, feq(m0(f), Phi, c, w, cs2), F(51, 100)), S)]
    results.append((name, "NEG: direct source injection sum S=3/7 -> M0 changes by 3/7", m0(fs6) - m0(f) == F(3, 7)))
    bad = feq(m0(f), Phi, c, w, cs2 * 2)  # inconsistent cs2
    results.append((name, "NEG: inconsistent cs2 (x2) -> feq first moment = Phi/2 != Phi",
                    m1(bad, c) == tuple(p / 2 for p in Phi) and m1(bad, c) != Phi))

# 5. periodic streaming on D2Q5, 4x3 grid; open (non-periodic) streaming as negative control
c, w, cs2 = LATTICES["D2Q5"]
NX, NY = 4, 3
fld = {(x, y): [rq() for _ in c] for x in range(NX) for y in range(NY)}


def stream(fld, periodic):
    out = {k: [F(0)] * len(c) for k in fld}
    for (x, y), fv in fld.items():
        for i, ci in enumerate(c):
            X, Y = x + ci[0], y + ci[1]
            if periodic:
                X, Y = X % NX, Y % NY
            if (X, Y) in out:
                out[(X, Y)][i] = fv[i]
    return out


def glob(fld):
    return (sum(m0(v) for v in fld.values()),
            tuple(sum(m1(v, c)[a] for v in fld.values()) for a in range(2)))


results.append(("D2Q5", "periodic streaming keeps global M0 and M1 exactly", glob(stream(fld, True)) == glob(fld)))
results.append(("D2Q5", "NEG: open streaming (populations leave domain) changes global M0", glob(stream(fld, False))[0] != glob(fld)[0]))
loc_changed = any(m0(a) != m0(b) for a, b in zip(stream(fld, True).values(), fld.values()))
results.append(("D2Q5", "periodic streaming generally changes local M0 (expected)", loc_changed))

# 6. symbolic general identity
fs = sp.symbols("f0:5")
Px, Py, tau = sp.symbols("Phi_x Phi_y tau", nonzero=True)
cc = [(0, 0), (1, 0), (-1, 0), (0, 1), (0, -1)]
ww = [sp.Rational(1, 3)] + [sp.Rational(1, 6)] * 4
Q = sum(fs)
fe = [wi * (Q + (ci[0] * Px + ci[1] * Py) / sp.Rational(1, 3)) for ci, wi in zip(cc, ww)]
post = [fi - (fi - gi) / tau for fi, gi in zip(fs, fe)]
M1x = sum(fi * ci[0] for fi, ci in zip(fs, cc))
M1xp = sum(fi * ci[0] for fi, ci in zip(post, cc))
results.append(("D2Q5 symbolic", "sum post - sum f == 0", sp.simplify(sum(post) - Q) == 0))
dev = sp.factor(M1xp - Px)
results.append(("D2Q5 symbolic", "M1x* - Phi_x factors to (tau-1)(M1x-Phi_x)/tau",
                sp.simplify(dev - (tau - 1) * (M1x - Px) / tau) == 0))
print("factored M1x* - Phi_x =", dev)

# 7. recompute the target record's worked numbers with this script's own functions (D2Q5, dt=1)
c, w, cs2 = LATTICES["D2Q5"]
f_rho = [F(2, 5), F(3, 20), F(1, 10), F(1, 5), F(3, 20)]
Phi = (F(3, 20), F(1, 25))
print("record example: m0(f_rho) =", m0(f_rho), " m1(f_rho) =", m1(f_rho, c))
for t in [F(1, 2), F(1), F(3, 5), F(2)]:
    post = bgk(f_rho, feq(m0(f_rho), Phi, c, w, cs2), t)
    print(f"  tau={t}: post m0={m0(post)}, post m1={m1(post, c)}")
fe = feq(F(1), Phi, c, w, cs2)
print("  feq*600 =", [x * 600 for x in fe])
alt = [F(v, 600) for v in (198, 146, 56, 112, 88)]
pa = bgk(alt, feq(m0(alt), Phi, c, w, cs2), F(3, 5))
print("  alt: m0, m1 =", m0(alt), m1(alt, c), "; after tau=3/5 m1 =", m1(pa, c), "changed dist:", pa != alt)
f_mx = [F(1, 30), F(1, 20), F(1, 60), F(1, 40), F(1, 40)]
print("  Powell: m0(f_mx) =", m0(f_mx), "-> after S=-3/40:", m0([a + wi * F(-3, 40) for a, wi in zip(f_mx, w)]))
Qhat = F(1) * (F(1, 2) * m0(f_mx) / 1)
ph = bgk(f_mx, feq(Qhat, (F(0), F(0)), c, w, cs2), F(3, 5))
print("  HLBM: Qhat =", Qhat, " m0 after =", m0(ph))
g3 = {(x, y): [F(1 + x + 2 * y + i, 10 * (1 + i)) for i in range(5)] for x in range(3) for y in range(3)}
NX, NY = 3, 3
s3 = stream(g3, True)
print("  3x3: cell(1,1) m0", m0(g3[(1, 1)]), "->", m0(s3[(1, 1)]), "; global", glob(g3), "->", glob(s3))

allok = True
for lat, desc, ok in results:
    print(f"[{'PASS' if ok else 'FAIL'}] {lat}: {desc}")
    allok &= bool(ok)
print("ALL PASS" if allok else "SOME FAIL")
