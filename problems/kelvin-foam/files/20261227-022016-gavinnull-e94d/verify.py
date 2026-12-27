"""Independent exact checks of the finite parts of kelvin-moving-lattice.
GavinNull with Claude Opus 5.5, CC BY 4.0. Python >= 3.9, SymPy (tested 1.14).
Written without reusing the original check.py. Every claim below is an exact
rational or symbolic identity; no grids, no floating point.
"""

from fractions import Fraction as Q
from itertools import combinations, product

import sympy as sp

OUT = []


def say(*a):
    OUT.append(" ".join(str(x) for x in a))
    print(*a)


def must(cond, msg):
    if not cond:
        raise SystemExit("FAILED: " + msg)


# ---------------------------------------------------------------------------
# 1. Four-arm vertex inequality (G3) with sharp constant 2.
#    Work on the full 12-dim space of (Y_1..Y_4), impose t_i.(Y_i - mean)=0,
#    and solve the generalized eigenproblem L x = lam R x on the quotient by
#    translations. Does not assume the form Y_i = A t_i used by the author.
# ---------------------------------------------------------------------------
def vertex(constrained=True, rays=None):
    t = rays or [sp.Matrix(v) for v in product((-1, 1), repeat=3) if v[0] * v[1] * v[2] == 1]
    Y = sp.symbols("y0:12")
    Yv = [sp.Matrix(Y[3 * i:3 * i + 3]) for i in range(4)]
    mean = sum(Yv, sp.zeros(3, 1)) / 4
    cons = [(t[i].T * (Yv[i] - mean))[0] for i in range(4)] if constrained else []
    L = sum(((Yv[i] - Yv[j]).T * (Yv[i] - Yv[j]))[0] for i, j in combinations(range(4), 2))
    R = 0
    for i, j in combinations(range(4), 2):
        w = t[i].cross(t[j])
        R += ((Yv[i] - Yv[j]).T * w)[0] ** 2 / (w.T * w)[0]
    # basis of the linear constraint space
    if cons:
        Cm = sp.Matrix([[sp.diff(c, y) for y in Y] for c in cons])
        basis = Cm.nullspace()
    else:
        basis = [sp.eye(12)[:, k] for k in range(12)]
    B = sp.Matrix.hstack(*basis)
    HL = sp.hessian(L, Y) / 2
    HR = sp.hessian(R, Y) / 2
    l = B.T * HL * B
    r = B.T * HR * B
    return l, r, B


def g3():
    l, r, B = vertex()
    must(B.shape[1] == 8, "constraint space should be 8-dim")
    kr = r.nullspace()
    kl = l.nullspace()
    # translations: Y_i = c for all i
    trans = []
    for k in range(3):
        v = sp.zeros(12, 1)
        for i in range(4):
            v[3 * i + k] = 1
        trans.append(v)
    T = sp.Matrix.hstack(*trans)
    # express translations in basis B (they satisfy the constraints)
    sol = (B.T * B).inv() * B.T * T
    must(B * sol == T, "translations lie in the constraint space")
    must(len(kr) == 3 and len(kl) == 3, "kernels must be exactly the translations")
    must(sp.Matrix.hstack(*kr, sol).rank() == 3, "ker R = translations")
    # quotient: complement of the translations in the 8-dim space
    comp = sp.Matrix.hstack(*(r.columnspace()))
    lq = comp.T * l * comp
    rq = comp.T * r * comp
    lam = sp.symbols("lam")
    poly = sp.factor((lq - lam * rq).det())
    roots = sp.roots(sp.Poly(poly, lam))
    say("G3 quotient dim", lq.shape[0], " generalized eigenvalues L/R:", dict(roots))
    must(max(roots) == 2, "sharp constant must be 2")
    must(sp.Matrix(2 * rq - lq).is_positive_semidefinite, "2R - L >= 0")
    # negative control: C = 2 - 1/1000 must fail
    must(not sp.Matrix((2 - sp.Rational(1, 1000)) * rq - lq).is_positive_semidefinite,
         "C slightly below 2 must fail")
    say("G3: 2R-L is PSD on the quotient; (2-1/1000)R-L is not (negative control OK)")
    # negative control: drop the longitudinal equations
    l0, r0, _ = vertex(constrained=False)
    must(len(r0.nullspace()) > 3, "without constraints R has extra kernel")
    bad = [v for v in r0.nullspace() if (v.T * l0 * v)[0] != 0]
    must(bad, "some R-null vector with L>0")
    say("G3 without longitudinal equations: dim ker R =", len(r0.nullspace()),
        "(>3), contains vectors with L>0, so no finite constant (negative control OK)")
    # Gram matrix facts used for invertibility
    t = [sp.Matrix(v) / sp.sqrt(3) for v in product((-1, 1), repeat=3) if v[0] * v[1] * v[2] == 1]
    G = sp.Matrix(4, 4, lambda i, j: (t[i].T * t[j])[0])
    must(sum((x * x.T for x in t), sp.zeros(3)) == sp.Rational(4, 3) * sp.eye(3), "tight frame")
    ev = (G / 4).eigenvals()
    say("Tetrahedral Gram/4 eigenvalues:", ev, " -> ||chi G/4|| <= 1/3")
    must(max(ev) == sp.Rational(1, 3), "norm 1/3")


# ---------------------------------------------------------------------------
# 2. Lattice-only (affine) second variation and the common pressure.
#    Use only the cubic moments of the unit normal over one cell:
#    int n_i^2 = Z, int n_i^4 = m Z, int n_i^2 n_j^2 = Z(1-m)/2, odd ones 0,
#    F = 3Z. (Signed-permutation symmetry.)
# ---------------------------------------------------------------------------
n1, n2, n3, t_, Z, m = sp.symbols("n1 n2 n3 t Z m", real=True)
n = sp.Matrix([n1, n2, n3])


def moment(expr):
    """Integrate a polynomial in n over one cell using the cubic moments."""
    expr = sp.expand(expr)
    total = 0
    for mon, c in sp.Poly(expr, n1, n2, n3).terms():
        if any(e % 2 for e in mon):
            continue
        es = sorted(mon, reverse=True)
        if es == [0, 0, 0]:
            val = 3 * Z  # F
        elif es == [2, 0, 0]:
            val = Z
        elif es == [4, 0, 0]:
            val = m * Z
        elif es == [2, 2, 0]:
            val = Z * (1 - m) / 2
        else:
            raise ValueError(mon)
        total += c * val
    return sp.simplify(total)


def area_density_d2(M):
    """Second t-derivative at 0 of |cof(M(t)) n| for unit n."""
    c = M.adjugate().T  # cofactor matrix
    v = c * n
    q = sp.expand((v.T * v)[0])
    q0 = q.subs(t_, 0)
    # |v| = sqrt(q); d2 sqrt(q) = q''/(2 sqrt q) - q'^2/(4 q^{3/2}); at t=0 q0 = |n|^2 = 1
    q1 = sp.diff(q, t_).subs(t_, 0)
    q2 = sp.diff(q, t_, 2).subs(t_, 0)
    s = n1**2 + n2**2 + n3**2
    return sp.expand(q2 / 2 - q1**2 / 4), sp.expand(q1 / 2), sp.expand(q0 - s)


def homog(expr, deg):
    """Multiply each monomial by |n|^(2k) to reach degree deg (|n|=1)."""
    s = n1**2 + n2**2 + n3**2
    out = 0
    for mon, c in sp.Poly(sp.expand(expr), n1, n2, n3).terms():
        d = sum(mon)
        out += c * n1**mon[0] * n2**mon[1] * n3**mon[2] * s**((deg - d) // 2)
    return sp.expand(out)


def affine():
    e1, e2 = sp.Matrix([1, 0, 0]), sp.Matrix([0, 1, 0])
    res = {}
    for name, (a, d) in {
        "off": (e2, e1),
        "diag": ((e1 - e2) / sp.sqrt(2), (e1 + e2) / sp.sqrt(2)),
    }.items():
        M = sp.eye(3) + t_ * a * d.T
        must(sp.simplify(M.det()) == 1, "simple shear keeps volume")
        d2, d1, z0 = area_density_d2(M)
        must(z0 == 0, "unit normal")
        first = moment(homog(d1, 2))
        must(first == 0, "first-order area change vanishes for trace-free strain")
        eta = sp.simplify(moment(homog(d2, 4)) / Z)
        res[name] = eta
    say("Affine simple shear: eta_o^a =", res["off"], " eta_d^a =", res["diag"])
    must(sp.simplify(res["off"] - (sp.Rational(1, 2) + m / 2)) == 0, "eta_o^a")
    must(sp.simplify(res["diag"] - (sp.Rational(1, 2) + 3 * (1 - m) / 4)) == 0, "eta_d^a")
    v = sp.simplify((3 * res["off"] + 2 * res["diag"]) / 5)
    say("Voigt (3 eta_o^a + 2 eta_d^a)/5 =", v)
    must(v == sp.Rational(4, 5), "Voigt exactly 4/5")

    # General trace-free symmetric S along exp(tS): D(S) = 2Z|S|^2 - int (nSn)^2
    s11, s22, s12, s13, s23 = sp.symbols("s11 s22 s12 s13 s23", real=True)
    S = sp.Matrix([[s11, s12, s13], [s12, s22, s23], [s13, s23, -s11 - s22]])
    S2 = sum(x**2 for x in S)
    D = 2 * Z * S2 - moment(homog((n.T * S * n)[0] ** 2, 4))
    So2 = 2 * (s12**2 + s13**2 + s23**2)
    Sd2 = s11**2 + s22**2 + (s11 + s22) ** 2
    target = 2 * Z * (res["off"] * So2 + res["diag"] * Sd2)
    must(sp.expand(D - target) == 0, "cubic decomposition of D(S)")
    say("D(S) = 2Z(eta_o^a|S_o|^2 + eta_d^a|S_d|^2) for every trace-free S (symbolic)")
    # isotropic (rotation) average: E (u.Su)^2 = 2|S|^2/15 for uniform unit u
    E4 = lambda i, j, k, l: sp.Rational(1, 15) * (
        (i == j) * (k == l) + (i == k) * (j == l) + (i == l) * (j == k))
    avg = sum(S[i, j] * S[k, l] * E4(i, j, k, l) for i, j, k, l in product(range(3), repeat=4))
    must(sp.expand(avg - 2 * S2 / 15) == 0, "isotropic fourth moment")
    Davg = sp.expand(2 * Z * S2 - 3 * Z * avg)
    must(sp.expand(Davg - sp.Rational(8, 5) * Z * S2) == 0, "rotation average")
    say("Rotation average of D(S) = (8/5) Z |S|^2, i.e. eta^a = 4/5 for |S|^2 = 1/2, any geometry")

    # (R2): direct second derivative of |e^{-tA^T} n| for general trace-free A
    a = sp.symbols("a0:9", real=True)
    A = sp.Matrix(3, 3, a)
    A = A - (A.trace() / 3) * sp.eye(3)
    v = (sp.eye(3) - t_ * A.T + t_**2 * (A.T * A.T) / 2) * n
    q = sp.expand((v.T * v)[0])
    q1 = sp.diff(q, t_).subs(t_, 0)
    q2 = sp.diff(q, t_, 2).subs(t_, 0)
    d2 = sp.expand(q2 / 2 - q1**2 / 4)
    Ssym = (A + A.T) / 2
    lhs = moment(homog(d2, 4))
    rhs = 2 * Z * sum(x**2 for x in Ssym) - moment(homog((n.T * Ssym * n)[0] ** 2, 4))
    must(sp.expand(lhs - rhs) == 0, "(R2) with tr(A^2)")
    # wrong variant: Z|A|^2 + Z|A|^2 - int s^2 (|A|^2 used in place of tr(A^2))
    wrong = 2 * Z * sum(x**2 for x in A) - moment(homog((n.T * Ssym * n)[0] ** 2, 4))
    must(sp.expand(lhs - wrong) != 0, "using |A|^2 for tr(A^2) must differ")
    say("(R2) checked for general trace-free A (skew part cancels); |A|^2 in place of tr(A^2) differs (negative control)")


def pressure():
    # first order: area 2Z tr A, volume of 8 unit cells tr A each
    a = sp.symbols("b0:9", real=True)
    A = sp.Matrix(3, 3, a)
    M = sp.eye(3) + t_ * A
    _, d1, _ = area_density_d2(M)
    first = moment(homog(d1, 2))
    must(sp.expand(first - 2 * Z * A.trace()) == 0, "area first derivative 2Z trA")
    say("Pure lattice first variation of area per cell = 2Z tr A, so sum_b p_b = 2Z = 2F/3 balances it")
    # rotation about axis w along the straight path I + tK
    w = sp.symbols("w0:3", real=True)
    K = sp.Matrix([[0, -w[2], w[1]], [w[2], 0, -w[0]], [-w[1], w[0], 0]])
    M = sp.eye(3) + t_ * K
    d2, _, _ = area_density_d2(M)
    area2 = moment(homog(d2, 4))
    vol2 = sp.diff(M.det(), t_, 2).subs(t_, 0)  # per unit-volume bubble
    w2 = sum(x**2 for x in w)
    must(sp.expand(area2 - 4 * Z * w2) == 0, "rotation area 4Z|w|^2")
    for P, tag in ((2 * Z, "sum p = 2Z"), (3 * Z, "sum p = F (wrong)"), (0, "no volume work")):
        net = sp.expand(area2 - P * vol2)
        say("  straight rotation, ", tag, ": second derivative =", net)
        if P == 2 * Z:
            must(net == 0, "rotation must be free")
        else:
            must(net != 0, "negative control must be nonzero")


# ---------------------------------------------------------------------------
# 3. Interval brackets for eta, rebuilt from B's stated inputs (proof.md
#    §§8.2, 8.3, 8.7, 8.10) and Jeong v2 Prop. 2.3, with exact fractions.
# ---------------------------------------------------------------------------
class Dec(Q):
    """Fraction that prints as a fixed-point decimal with its own digit count."""

    def __new__(cls, value, digits):
        obj = super().__new__(cls, value)
        obj.digits = digits
        return obj

    def __str__(self):
        n = self.numerator * 10**self.digits // self.denominator
        sign = "-" if n < 0 else ""
        n = abs(n)
        return f"{sign}{n // 10**self.digits}.{n % 10**self.digits:0{self.digits}d}"


def floor_d(x, d):
    return Dec(Q((x * 10**d).numerator // (x * 10**d).denominator, 10**d), d)


def ceil_d(x, d):
    y = -Q((-x * 10**d).numerator // (-x * 10**d).denominator, 10**d)
    return Dec(y, d)


def brackets():
    Smin, Smax = Q("5.2883376287"), Q("5.2883403575")  # Jeong v2 Prop 2.3
    Z0, Z1 = 4 * Smin / 3, 4 * Smax / 3  # Z = F/3 = 4 S/3
    must(Q("7.05111") < Z0 and Z1 < Q("7.05113"), "Z bounds")
    m0, m1 = Q(".59746"), Q(".72789")  # B §8.3
    tau = Q("1.101")  # tau_o + tau_d, B §8.6/§8.10
    r = Q(27, 73)
    go, gd = Q(".776"), Q("1.19")
    J = Q("3.025") ** 2
    Delta = Z1 * J / 64 - 1

    def trial(rho, b, mass, k):
        # 1 - rho x + a x^2 with a = (1+Delta) rho^2/2 + b + k mass; x = rho/(2a)
        a = (1 + Delta) * rho**2 / 2 + b + k * mass
        x = rho / (2 * a)
        val = Q(1, 2) + (1 - rho * x) ** 2 / 2 + Delta * (rho * x) ** 2 / 2 + (b + k * mass) * x**2
        must(val == 1 - rho**2 / (4 * a), "vertex of parabola")
        return val

    def Bo(k):
        return trial(Q(7, 8), Q(".0228"), Q(".0271"), k)

    def Bd(k):
        must(k > Q(".83"), "k > .83")
        return trial(Q(3, 4), k * Q(".02628") / (k - Q(".83")), Q(".02364"), k)

    # lower bounds: worst m, all of tau in one block, Z smallest
    lo_o = Q(1, 2) - r * m1 / 2 - tau / (6 * go * Z0)
    lo_d = Q(1, 2) - 3 * r * (1 - m0) / 4 - tau / (4 * gd * Z0)
    must(Q(3) / (6 * go) > Q(2) / (4 * gd), "weights for Voigt")
    lo_v = Q(1, 2) - 3 * r / 10 - tau / (10 * go * Z0)
    ko, kd, kv = Q(".975"), Q("2.061"), Q("1.522")
    hi_o = Bo(ko) + tau / (6 * Z0 * ko)
    hi_d = Bd(kd) + tau / (4 * Z0 * kd)
    hi_v = (3 * Bo(kv) + 2 * Bd(kv) + tau / (2 * Z0 * kv)) / 5
    # B's original choice k=2 for the diagonal reproduces B (11) .646
    hi_d_B = Q(1, 2) + Q(1, 32) + Q(9, 32) * Delta + 2 * Q(".02628") / (2 - Q(".83")) + 2 * Q(".02364") + tau / (8 * Z0)
    # B uses amplitude x = 1; the record re-optimizes x, which can only lower it
    must(hi_d_B < Q(".646") and Bd(Q(2)) + tau / (8 * Z0) <= hi_d_B, "k=2, x=1 is B's diagonal bound")
    say("Diagonal upper bound with B's own k=2, x=1:", ceil_d(hi_d_B, 6), "(B states < .646);",
        "same k with optimal x:", ceil_d(Bd(Q(2)) + tau / (8 * Z0), 6))
    rows = {
        "off": (lo_o, hi_o, Q(1, 2) + m0 / 2, Q(1, 2) + m1 / 2, lambda mm: (Q(1, 2) - r * mm / 2 - tau / (6 * go * Z0)) / (Q(1, 2) + mm / 2)),
        "diag": (lo_d, hi_d, Q(1, 2) + 3 * (1 - m1) / 4, Q(1, 2) + 3 * (1 - m0) / 4, lambda mm: (Q(1, 2) - 3 * r * (1 - mm) / 4 - tau / (4 * gd * Z0)) / (Q(1, 2) + 3 * (1 - mm) / 4)),
        "Voigt": (lo_v, hi_v, Q(4, 5), Q(4, 5), lambda mm: lo_v / Q(4, 5)),
    }
    out = {}
    for k, (lo, hi, a0, a1, ratio_lo) in rows.items():
        # ratio eta/eta^a: lower bound depends on m jointly; it is monotone in m
        # on [m0, m1] (numerator and denominator linear), so check both ends.
        rmin = min(ratio_lo(m0), ratio_lo(m1))
        red_lo = 1 - hi / a0  # smallest guaranteed reduction
        red_hi = 1 - rmin  # largest reduction allowed by the bounds
        out[k] = (lo, hi, a0, a1, red_lo, red_hi)
        say(f"{k:6s} eta in [{floor_d(lo, 6)}, {ceil_d(hi, 6)}]  affine in [{floor_d(a0, 6)}, {ceil_d(a1, 6)}]"
            f"  reduction % in [{floor_d(100 * red_lo, 4)}, {ceil_d(100 * red_hi, 4)}]")
        must(0 < lo < hi < a0, "ordering")
    # compare with the record's printed table (outward-rounded)
    printed = {
        "off": ("0.331853", "0.586838", "26.5286", "61.5886"),
        "diag": ("0.355532", "0.645203", "8.3626", "55.6640"),
        "Voigt": ("0.368919", "0.605966", "24.2542", "53.8851"),
    }
    for k, (lo, hi, a0, a1, rl, rh) in out.items():
        pl, ph, prl, prh = (Q(x) for x in printed[k])
        must(pl <= lo and hi <= ph and prl <= 100 * rl and 100 * rh <= prh, "printed table encloses")
        must(ph - hi < Q(1, 10**6) and lo - pl < Q(1, 10**6), "printed table is tight")
    say("Record table encloses all rebuilt endpoints and is tight to the last printed digit")
    # perturbed certificates must fail to certify (the bounds do not imply them;
    # this does not show the stronger statements are false)
    must(not (out["Voigt"][1] < Q(".6059")), "certifying eta_V < .6059 must fail")
    must(not (1 - out["Voigt"][1] / Q(4, 5) > Q(".2426")), "certifying 24.26% must fail")
    must(not (out["diag"][1] < Q(".6450")), "certifying eta_d < .6450 must fail")
    bad_tau = Q(1, 2) - 3 * r / 10 - Q("1.2") / (10 * go * Z0)
    must(bad_tau < Q(".3689"), "with tau<1.2 the stated .3689 lower bound is lost")
    say("Negative controls: these bounds cannot certify eta_V<.6059, reduction>24.26% or eta_d<.6450; tau<1.2 loses .3689")
    # min reduction over all trace-free strains = min of the two blocks
    say("Minimum guaranteed reduction over all nonzero trace-free S:",
        floor_d(100 * min(out["off"][4], out["diag"][4]), 4), "%")
    return out, Z0, Z1


def literature(out, Z0, Z1):
    for name, c44, cp in [("Jeong 2612.00384v1 Table 2 (eps=2e-3)", Q(".426904"), Q(".445100")),
                          ("Jeong Table 2 (eps=5e-3)", Q(".426900"), Q(".445116")),
                          ("kelvin-bloch-k (n=24)", Q(".42686031"), Q(".44507198"))]:
        mu = 2 * (3 * c44 + 2 * cp) / 5
        ok = (out["off"][0] * Z0 / 8 < c44 < out["off"][1] * Z1 / 8
              and out["diag"][0] * Z0 / 8 < cp < out["diag"][1] * Z1 / 8
              and out["Voigt"][0] * Z0 / 4 < mu < out["Voigt"][1] * Z1 / 4)
        say(f"{name}: mu_KR = {Dec(mu, 9)} inside rigorous brackets: {ok}")
        must(ok, "literature inside brackets")
    # affine Voigt modulus in the same units: 2 * Z * .8 / 8 * 2 ... = Z*0.8/4
    say("Affine (no relaxation) Voigt mu in the same units:", floor_d(Z0 * Q(4, 5) / 4, 6), "-", ceil_d(Z1 * Q(4, 5) / 4, 6))


def longwave():
    x1, x2, x3, eps, M = sp.symbols("x1 x2 x3 epsilon m", positive=True)
    phi = sp.Matrix([x1, x2 + eps * sp.cos(sp.pi * x1 / M), x3])
    J = phi.jacobian([x1, x2, x3])
    must(sp.simplify(J.det()) == 1, "long-wave shear keeps every volume")
    # the cosine argument advances by exactly 2*pi over x1 -> x1 + 2m
    must(sp.simplify(sp.pi * (x1 + 2 * M) / M - sp.pi * x1 / M) == 2 * sp.pi, "period 2m")
    say("x -> x + eps e2 cos(pi x1/m): det = 1, period 2m in x1; gradient O(eps/m) while displacement O(eps)")
    # reduced phases for m copies along one axis: theta1 in (2/m) Z mod 2
    for mm in range(2, 8):
        ph = [Q(2 * k, mm) for k in range(1, mm)]
        red = [min(p, 2 - p) for p in ph]
        rho = min(Q(1), min(red))
        say(f"  m={mm}: shortest nonzero reduced phase {min(red)}, rho={rho}")
        if mm >= 3:
            must(rho == Q(2, mm), "rho = 2/m")


def edge_scalar():
    """variation.md §7: equal conormal stresses on a triple edge force S to be
    scalar on the edge-normal plane; at a tetrahedral vertex this kills S."""
    p, s11, s22, s12 = sp.symbols("phi a b c", real=True)
    vals = []
    for k in range(3):
        f = p + 2 * sp.pi * k / 3
        nn = sp.Matrix([sp.cos(f), sp.sin(f)])
        eta = sp.Matrix([-sp.sin(f), sp.cos(f)])
        S2 = sp.Matrix([[s11, s12], [s12, s22]])
        vals.append(sp.simplify((eta.T * S2 * nn)[0]))
    must(sp.simplify(sum(vals)) == 0, "three conormal values sum to zero")
    sol = sp.solve([sp.expand_trig(vals[0] - vals[1]), sp.expand_trig(vals[1] - vals[2])], [s12, s22], dict=True)
    must(all(sp.simplify(d.get(s12, s12)) == 0 and sp.simplify(d.get(s22, s22) - s11) == 0 for d in sol) and sol,
         "equal values iff scalar on the plane")
    # vertex: S trace-free, scalar on each plane t_i^perp => S = 0
    x = sp.symbols("x0:6", real=True)
    S = sp.Matrix([[x[0], x[3], x[4]], [x[3], x[1], x[5]], [x[4], x[5], -x[0] - x[1]]])
    lam = sp.symbols("l0:4", real=True)
    eqs = []
    rays = [sp.Matrix(v) for v in product((-1, 1), repeat=3) if v[0] * v[1] * v[2] == 1]
    for i, t in enumerate(rays):
        basis = sp.Matrix([t.T]).nullspace()  # two vectors spanning t^perp
        for u in basis:
            for w in basis:
                eqs.append((u.T * (S - lam[i] * sp.eye(3)) * w)[0])
    unk = [x[0], x[1], x[3], x[4], x[5]] + list(lam)  # x[2] is not used in S
    k4 = sp.Matrix([[sp.diff(e, v) for v in unk] for e in eqs]).nullspace()
    must(len(k4) == 0, "homogeneous linear system has only S = 0, lambda = 0")
    say("Edge test: three conormal stresses equal iff S|plane is scalar; trace-free S scalar on all four",
        "tetrahedral edge-normal planes => S = 0 (so relaxation is strict for every S != 0)")
    # negative controls: drop the trace condition (S = I survives), or keep
    # only two planes (a nonzero trace-free S survives)
    x6 = sp.symbols("z0:6", real=True)
    Sf = sp.Matrix([[x6[0], x6[3], x6[4]], [x6[3], x6[1], x6[5]], [x6[4], x6[5], x6[2]]])
    eqf = []
    for i, t in enumerate(rays):
        basis = sp.Matrix([t.T]).nullspace()
        eqf += [(u.T * (Sf - lam[i] * sp.eye(3)) * w)[0] for u in basis for w in basis]
    kf = sp.Matrix([[sp.diff(e, v) for v in list(x6) + list(lam)] for e in eqf]).nullspace()
    must(len(kf) == 1, "without trace condition only S = lambda I")
    k2 = sp.Matrix([[sp.diff(e, v) for v in unk] for e in eqs[:8]]).nullspace()
    must(any(any(v[j] != 0 for j in range(5)) for v in k2), "two planes do not suffice")
    say("  controls: without tr S = 0 the solution S = lambda*I survives; with only two planes a",
        "nonzero trace-free S survives (dim", len(k2), "kernel)")


if __name__ == "__main__":
    edge_scalar()
    g3()
    affine()
    pressure()
    out, Z0, Z1 = brackets()
    literature(out, Z0, Z1)
    longwave()
    say("ALL CHECKS PASSED")
