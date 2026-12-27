"""Independent exact checks for the record kelvin-bloch-band.

Written for the OpenSciLang verification record (Claude Opus 5.5), CC BY 4.0.
Standard library only (fractions, json).  No code of the reviewed record is
imported.  Usage:  python3 -I indep_check.py SURROGATE_JSON

Parts
  A  Gauss-Bonnet total of |A|^2 over one cell, re-derived and enclosed.
  B  Character classification of cubic, skew and oblique supercells.
  C  Scalar inference chain from the record's stated finite bounds to the
     supercell claims, for every m (exhaustive m<=1000 plus uniform tail).
  D  Negative controls: perturbed inputs must make C fail.
The finite spectral bounds listed in INPUT are taken from the record as
hypotheses; part C checks only that the stated conclusions follow from them.
"""

import json
import sys
from fractions import Fraction as F
from itertools import product
from math import isqrt

# ---------------------------------------------------------------- rigorous pi
def atan_bounds(x, terms=60):
    """Rational lower/upper bounds of atan(x) for rational 0<x<1."""
    s, p, out = F(0), x, []
    for k in range(terms):
        s += (-1) ** k * p / (2 * k + 1)
        out.append(s)
        p *= x * x
    a, b = out[-1], out[-2]
    return min(a, b), max(a, b)


def pi_bounds():
    a = atan_bounds(F(1, 5))
    b = atan_bounds(F(1, 239))
    return 16 * a[0] - 4 * b[1], 16 * a[1] - 4 * b[0]


PI_LO, PI_HI = pi_bounds()
assert F(314159265, 10**8) < PI_LO < PI_HI < F(314159266, 10**8)


def omega_bounds():
    """arccos(1/3) = 2 atan(1/sqrt 2); atan is increasing."""
    S = 10**40
    lo = F(isqrt(2 * S * S), S)          # sqrt2 >= lo
    hi = lo + F(1, S)
    assert lo * lo <= 2 <= hi * hi
    a = atan_bounds(1 / hi)[0]
    b = atan_bounds(1 / lo)[1]
    return 2 * a, 2 * b


OM_LO, OM_HI = omega_bounds()


def dec(x, n=10):
    return f"{float(x):.{n}f}"


def enc(lo, hi, n=10):
    """Decimal interval rounded outward, so it encloses [lo, hi]."""
    s = 10**n
    a, b = F(-((-lo * s).__ceil__()), s), F((hi * s).__ceil__(), s)
    return [f"{float(a):.{n}f}", f"{float(b):.{n}f}"]


# ------------------------------------------------------------ part A
def part_a(surrogate):
    print("== A. Gauss-Bonnet total over one 8-cell period")
    # Own derivation: per face int K = 2pi - n*omega - int k_g (exterior angle
    # omega = arccos(1/3) at tetrahedral corners); k_g cancels on 120-degree
    # triple lines; |A|^2 = h^2 - 2K; only the 24 F1 faces have h = p.
    faces = {"F1": (24, 5), "F2": (24, 5), "F3": (6, 6)}
    nf = sum(c for c, _ in faces.values())
    corners = sum(c * n for c, n in faces.values())
    assert (nf, corners) == (54, 276)
    gb_lo = 108 * PI_LO - 276 * OM_HI      # sum int K, lower
    gb_hi = 108 * PI_HI - 276 * OM_LO
    print("  sum int K over the cell in", enc(gb_lo, gb_hi))
    # Pressure: centre value from the pinned surrogate JSON (four binary
    # floats summed exactly), plus the material radius r_A = 4.5027e-8 of
    # Jeong v2 p.23 ("squared pressure increment is at most r_A^2").
    with open(surrogate, "rb") as f:
        s = json.loads(f.read())
    p0 = sum(F(float.fromhex(v)) for v in s["jet_qd4_hex"][5])
    r = F("4.5027e-8")
    print("  centre pressure difference (approx.)", dec(p0, 12))
    p_lo, p_hi = p0 - r, p0 + r
    # A1 centre interval printed in Jeong v2 Prop. 2.3 proof (p.10); the
    # relative transfer 2.062e-6 to the true face is the record's input.
    a_lo, a_hi = F(".43801317402927"), F(".43801317403525")
    j = F(".000002062")
    A_lo, A_hi = a_lo * (1 - j), a_hi * (1 + j)
    I_lo = 24 * p_lo**2 * A_lo - 2 * gb_hi
    I_hi = 24 * p_hi**2 * A_hi - 2 * gb_lo
    print("  I = 24 p^2 A1* - 2(108 pi - 276 omega) in", enc(I_lo, I_hi))
    rec = (F("1.195967272"), F("1.195968785"))
    assert rec[0] <= I_lo and I_hi <= rec[1], "record interval does not contain own"
    print("  contained in the record's [1.195967272, 1.195968785]: yes")
    # Lower sanity bound |A|^2 >= h^2/2 pointwise.
    assert 12 * p_lo**2 * A_lo < I_lo
    # Per-type direct table of the record (proof.md sec.4) must sum over I.
    t1, t2, t3 = (F(".017975679"), F(".019137733")), (F(".030910714"), F(".031639722")), (F("-.001132696"), F(".001133308"))
    s_lo = 24 * (t1[0] + t2[0]) + 6 * t3[0]
    s_hi = 24 * (t1[1] + t2[1]) + 6 * t3[1]
    assert s_lo < I_lo and I_hi < s_hi
    print("  24 mu1 + 24 mu2 + 6 mu3 from the record's per-type table brackets I: yes")
    # Negative controls: wrong corner count, or k_g not cancelling sign.
    bad = 24 * p0**2 * a_lo - 2 * (108 * PI_LO - 270 * OM_LO)
    assert not (rec[0] <= bad <= rec[1])
    bad2 = 24 * p0**2 * a_lo + 2 * (108 * PI_LO - 276 * OM_LO)
    assert not (rec[0] <= bad2 <= rec[1])
    print("  negative controls (276->270 corners; sign of the K term) leave the interval: yes")
    return p_lo, p_hi


# ------------------------------------------------------------ part B
def shortest(j, n):
    """Shortest integer representative of j modulo n, componentwise."""
    out = []
    for x in j:
        x %= n
        if 2 * x > n:
            x -= n
        out.append(x)
    return tuple(out)


def allowed_phases(gens, n):
    """All t = 2 j / n (j mod n) with t.a in 2Z for every generator a."""
    res = []
    for j in product(range(n), repeat=3):
        # t.a = 2 (j.a)/n must be an even integer  <=>  n | j.a
        if all(sum(x * y for x, y in zip(j, a)) % n == 0 for a in gens):
            res.append(shortest(j, n))
    return res


def index(gens):
    (a, b, c) = gens
    d = (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
         + a[2] * (b[0] * c[1] - b[1] * c[0]))
    return abs(d)


def part_b():
    print("== B. Character classification")
    total = sum(m**3 for m in range(3, 31))
    assert total == 216216
    print("  characters of cubic boxes 3<=m<=30 (incl. origin):", total)
    for m in range(3, 31):
        reps = {shortest(j, m) for j in product(range(m), repeat=3)}
        assert len(reps) == m**3
        low = sorted(sum(x * x for x in j) for j in reps if any(j))[:26]
        assert low == [1] * 6 + [2] * 12 + [3] * 8, m
    print("  every 3<=m<=30: exactly 6 axial, 12 face-diagonal, 8 body-diagonal classes with l<=3")
    # 4000-bubble example: L = 10 Z^3 + Z (5,5,5).
    gens = [(10, 0, 0), (0, 10, 0), (5, 5, 5)]
    N = index(gens)
    ph = allowed_phases(gens + [(0, 0, 10)], 10)   # n = 10, t = 2 j / 10 = j/5
    assert N == 500 and len(ph) == N
    l = sorted(sum(x * x for x in j) for j in ph if any(j))
    # t = j/5 with |j|^2 = l  ->  |t|^2 = l/25.
    assert l[0] == 2 and 1 not in l
    axial = sorted(sum(x * x for x in j) for j in ph if any(j) and sorted(map(abs, j))[:2] == [0, 0])
    assert axial == [4] * 6 + [16] * 6
    print("  L=10Z^3+Z(5,5,5): index", N, "allowed phases", len(ph),
          "shortest |t|^2 = 2/25; none of the 6 shortest axial phases |t|=1/5;",
          len(axial), "longer axial phases with |t|^2 = 4/25 or 16/25")
    # Oblique family L = m {a : a1+a2+a3 = 0 mod h}: generators.
    fam = {}
    for h in range(3, 10):
        for mm in range(1, 40 // h + 1):
            n = mm * h
            if n < 6:
                continue
            g = [(mm, -mm, 0), (0, mm, -mm), (0, 0, mm * h)]
            ph = allowed_phases(g, n)
            assert len(ph) == index(g) == h * mm**3
            ls = sorted(sum(x * x for x in j) for j in ph if any(j))
            short = [j for j in ph if sum(x * x for x in j) == 3]
            fam[(h, mm)] = (ls[0], ls[2] if len(ls) > 2 else None, len(short))
            assert ls[0] == 3 and sorted(short) == [(-1, -1, -1), (1, 1, 1)], (h, mm, short)
            assert ls[2] >= (6 if h == 3 else 11), (h, mm, ls[:4])
    assert len(fam) == 48
    print("  oblique family, 3<=h<=9, 6<=mh<=40:", len(fam),
          "cases; shortest exactly +-(1,1,1); next |j|^2 >= 6 (h=3), >= 11 (h>=4)")
    # m = 2 and q-axis doublings: only real characters.
    ph2 = allowed_phases([(2, 0, 0), (0, 2, 0), (0, 0, 2)], 2)
    assert sorted(sum(x * x for x in j) for j in ph2) == [0, 1, 1, 1, 2, 2, 2, 3]
    print("  64-bubble box: 7 nonzero real phases, 3 X, 3 M, 1 R")


# ------------------------------------------------------------ part C
INPUT = dict(
    # record sec.1.3 / table "全相位与两支长波"
    kappa_rows=[(F(".35"), F(".301")), (F(".425"), F(".275")), (F(".472"), F(".235"))],
    axis_face_ext=(F(".494"), F(".301")),
    third_branch=[(F(".425"), F(".56")), (F(".494"), F(".34"))],
    # proof sec.7 table: start radius r0, continuum lower bound mu
    bands=[(F(".27"), F(".034")), (F(".30"), F(".050")), (F(".36"), F(".083")),
           (F(".47"), F(".159")), (F(".65"), F(".331")), (F(".93"), F(".671")),
           (F("1.31"), F("1.14"))],
    origin=F("3.10"),
    target=F(3, 8),
    axial_upper=F(".593"),           # strict upper of the two axial branches / kappa1^2, m>=9
    gap_coef=F(".602"),
    body_points={10: F(".063"), 12: F(".042")},   # sec.8.8 single points
    small=[  # m, axial lower, U_m, L_m, l>=4 outer bound
        (3, F(".39"), F(".690"), F(".80"), None),
        (4, F(".159"), F(".377"), F(".41"), F(".671")),
        (5, F(".100"), F(".238"), F(".25"), F(".331")),
        (6, F(".069"), F(".164"), F(".17"), F(".331")),
        (7, None, F(".120"), F(".124"), F(".159")),
        (8, None, F(".0917"), F(".0929"), F(".159"))],
    m2=dict(X_lo=F(".85"), X_up=F("1.73"), X5=F("2.33"), M=F("1.734"), R=F("2.55")),
    oblique_upper=F(".801"), oblique_lower_goal=F(".817"), oblique_n=22,
    screen=(F(".864"), F("1.7")),
    eta=dict(o=(F(".3318"), F(".587")), d=(F(".3555"), F(".646"))),
)


def kappa_le(t2, K, strict=False):
    """kappa = pi |t| / 2 <= K guaranteed for every pi in [PI_LO, PI_HI]."""
    return PI_HI**2 * t2 < 4 * K * K if strict else PI_HI**2 * t2 <= 4 * K * K


def ge(cand, goal):
    """cand, goal = (c0, c1) meaning c0 + c1 pi^2; True if cand >= goal for
    every pi in [PI_LO, PI_HI] (linear in pi^2, so check both ends)."""
    d0, d1 = cand[0] - goal[0], cand[1] - goal[1]
    return all(d0 + d1 * p * p >= 0 for p in (PI_LO, PI_HI))


def gt(cand, goal):
    d0, d1 = cand[0] - goal[0], cand[1] - goal[1]
    return all(d0 + d1 * p * p > 0 for p in (PI_LO, PI_HI))


def candidates(t2, direction, inp, strict=False, extra=()):
    """Certified lower bounds for lambda_1 at |t|^2 = t2, as (c0, c1)."""
    out = [(inp["target"] * t2, F(0))]                   # boxed 3/8 |t|^2
    for K, c in inp["kappa_rows"]:                       # c kappa^2, kappa^2 = pi^2 t2/4
        if kappa_le(t2, K, strict):
            out.append((F(0), c * t2 / 4))
    K, c = inp["axis_face_ext"]
    if direction in ("axis", "face") and kappa_le(t2, K, strict):
        out.append((F(0), c * t2 / 4))
    for r0, mu in inp["bands"]:
        if t2 >= r0 * r0:
            out.append((mu, F(0)))
    out.extend((v, F(0)) for v in extra)
    return out


def certified(t2, direction, goal, inp, strict=False, extra=(), sharp=False):
    test = gt if sharp else ge
    return any(test(c, goal) for c in candidates(t2, direction, inp, strict, extra))


def chain(inp, mmax=1000, quiet=False):
    say = (lambda *a: None) if quiet else print
    T = inp["target"]
    bands = inp["bands"]
    # C1. transfer: each band beats 3/8 |t|^2 up to the next start radius.
    for i, (r0, mu) in enumerate(bands):
        up = bands[i + 1][0] ** 2 if i + 1 < len(bands) else F(3)
        assert mu > T * up, ("band", r0)
    # inside |t| < .27: kappa <= .425 and .275 kappa^2 >= 3/8 |t|^2.
    assert kappa_le(bands[0][0] ** 2, F(".425"))
    assert F(".275") * PI_LO**2 / 4 >= T
    assert inp["origin"] > 3 * T
    say("  C1 3/8|t|^2 chain: bands + near-origin rows cover all t != 0")
    g = inp["gap_coef"]
    # C2. cubic boxes, m >= 9.  Goal .602 kappa1^2 = (.602/m^2) pi^2.
    # Classes l = 1, 2, 3 explicitly; l >= 4 by the boxed bound alone.
    assert ge((F(6), F(0)), (F(0), g))                  # 3/8*4*4 = 6 >= .602 pi^2
    for m in range(9, mmax + 1):
        goal = (F(0), g / m**2)
        t2 = lambda l: F(4 * l, m * m)
        assert kappa_le(t2(1), F(".35")) and inp["axial_upper"] < g, m
        third = [c for K, c in inp["third_branch"] if kappa_le(t2(1), K)]
        assert third and ge((max(third), F(0)), goal), m
        assert certified(t2(2), "face", goal, inp), ("face", m)
        extra = [inp["body_points"][m]] if m in inp["body_points"] else []
        assert certified(t2(3), None, goal, inp, extra=extra), ("body", m)
        assert certified(t2(4), None, goal, inp), ("l>=4", m)
    say(f"  C2 cubic m=9..{mmax}: two axial branches < .593 k1^2 < .602 k1^2 <= all other spectrum")
    # Uniform tail: the thresholds used are of the form m >= m0, m0 <= 13.
    assert all(kappa_le(F(4 * l, 13 * 13), K) for l, K in [(1, F(".35")), (2, F(".494")), (3, F(".425"))])
    assert F(".275") * 3 >= g
    say("  C2 tail: for m >= 13 the l=1,2,3 rows apply uniformly, l>=4 is m-free; all m >= 9")
    # C3. 3 <= m <= 8 (table rows are inputs; check their mutual consistency)
    ratios = []
    for m, low, U, L, outer in inp["small"]:
        assert U < L and ge((L, F(0)), (F(0), g / m**2)), m
        if outer is not None:
            assert certified(F(16, m * m), None, (outer, F(0)), inp) and outer > L, m
        if low is None:   # m = 7, 8: axial first branch from the .494 extension
            assert kappa_le(F(4, m * m), inp["axis_face_ext"][0]), m
        ratios.append((L / U, m))
    ratios.append((g / inp["axial_upper"], ">=9"))
    rmin = min(ratios, key=lambda x: x[0])
    assert rmin[0] >= F(929, 917) and rmin[1] == 8
    say("  C3 3<=m<=8: U_m < L_m, .602 k1^2 <= L_m, l>=4 bands > L_m; min of the bound ratio L_m/U_m",
        dec(rmin[0], 5), "at m =", rmin[1], "(= 929/917; the true gap minimiser is not determined)")
    say("     multiplicity 12 needs, in addition, the reflection/swap symmetry argument of proof.md 8.8 item 3 (not checked here)")
    # C4. m = 2: only the numerical separation is checked.  Evenness and the
    # count 6 or 12 come from the X-block reflection argument of proof.md 8.5,
    # which is a separate hypothesis and is not checked by this program.
    q = inp["m2"]
    assert q["X_lo"] <= q["X_up"] < q["M"] <= q["R"] and q["X_up"] < q["X5"] < inp["origin"]
    say("  C4 64 bubbles: X upper 1.73 < M, R lower bounds and < 5th X value 2.33, so the lowest value sits in X blocks;")
    say("     '6 or 12' additionally needs the even-multiplicity symmetry of proof.md 8.5 (not checked here)")
    # C5. 4000-bubble example: the six shortest axial phases are absent
    # (part B), all remaining phases lie under the cubic m=10 13th-value bound.
    assert certified(F(2, 25), None, (F(".034"), F(0)), inp)
    assert certified(F(4, 25), "axis", (F(".0593"), F(0)), inp, sharp=True)
    assert ge((F(0), g / 100), (F(".0593"), F(0)))
    say("  C5 L=10Z^3+Z(5,5,5): no shortest axial phase -> >= .602 (pi/10)^2 > .0593;"
        " the axial phases |t|^2 >= 4/25 alone already give > .0593")
    # C6. oblique family h >= 4, n = mh >= 22: phases other than +-(1,1,1)
    # have |j|^2 >= 11 (part B); need lower > .817 k_r^2 = (.817*3/n^2) pi^2.
    # Lower bounds are nondecreasing in |t| inside each piece, so test the
    # left end of the range and just beyond each kappa threshold.
    assert inp["oblique_upper"] < inp["oblique_lower_goal"]
    for n in range(inp["oblique_n"], 400):
        goal = (F(0), inp["oblique_lower_goal"] * 3 / n**2)
        lo = F(44, n * n)
        pts = [lo] + [4 * K * K / PI_HI**2 for K, _ in inp["kappa_rows"]]
        for c in pts:
            if c >= lo:
                assert certified(c, None, goal, inp, strict=(c != lo), sharp=True), \
                    ("oblique", n, float(c))
        third = [c for K, c in inp["third_branch"] if kappa_le(F(12, n * n), K)]
        assert gt((max(third), F(0)), goal) and gt((inp["origin"], F(0)), goal)
    # Tail n >= 400: kappa-row ratios to k_r^2 are n-free (|t|^2 >= 11/3 r^2),
    # and constant band values only gain as the goal decreases with n.
    assert all(c * F(11, 3) > inp["oblique_lower_goal"] for _, c in inp["kappa_rows"])
    say(f"  C6 oblique h>=4, mh>={inp['oblique_n']}: every non-shortest phase > .817 k_r^2")
    # C7. screening radius r <= 1/8 and the 1.29 ratio
    up, rad = inp["screen"]
    kr2 = (F(0), up / 64 / 4)                    # .864 k_r^2 at r = 1/8, k_r = pi r/2
    assert F(".301") * rad**2 > up
    for v in (F(".275") * F(".35") ** 2, F(".235") * F(".425") ** 2, F(".050")):
        assert gt((v, F(0)), kr2)
    assert gt((inp["origin"], F(0)), kr2)
    (o_lo, o_hi), (d_lo, d_hi) = inp["eta"]["o"], inp["eta"]["d"]
    worst = max((1 + 2 * d_hi / o_lo) / 3, o_hi / d_lo)
    assert worst < F("1.29") ** 2
    say("  C7 screening |t| < 1.7 r (r <= 1/8) and ratio bound", dec(worst, 4), "< 1.29^2 =", dec(F("1.29")**2, 4))
    return True

def negative_controls():
    print("== D. Negative controls (each perturbed input must break part C)")
    import copy

    def expect_fail(name, mutate):
        inp = copy.deepcopy(INPUT)
        mutate(inp)
        try:
            chain(inp, mmax=60, quiet=True)
        except AssertionError as e:
            print(f"  {name}: fails as required ({str(e)[:60]})")
            return
        raise SystemExit("negative control passed unexpectedly: " + name)

    def band(i, v):
        def f(inp):
            inp["bands"][i] = (inp["bands"][i][0], F(v))
        return f

    expect_fail("band .30 lowered .050 -> .049 (m=11 body diagonal)", band(1, ".049"))
    expect_fail("band .36 lowered .083 -> .0825 (transfer to .47)", band(2, ".0825"))
    expect_fail("drop axis/face extension .494 -> .49 (m=9 face diagonal)",
                lambda i: i.__setitem__("axis_face_ext", (F(".49"), F(".301"))))
    expect_fail("axial upper .593 -> .603", lambda i: i.__setitem__("axial_upper", F(".603")))
    expect_fail("drop m=10 body-diagonal point check",
                lambda i: i["body_points"].pop(10))
    expect_fail("L_8 .0929 -> .0928", lambda i: i["small"].__setitem__(
        5, (8, None, F(".0917"), F(".0928"), F(".159"))))
    expect_fail("oblique threshold n >= 21", lambda i: i.__setitem__("oblique_n", 21))
    expect_fail("eta_d upper .646 -> .70", lambda i: i["eta"].__setitem__("d", (F(".3555"), F(".70"))))


if __name__ == "__main__":
    print("pi - 3.14159265358979 enclosure endpoints (decimal display approximate):",
          [f"{float((x - F(314159265358979, 10**14)) * 10**14):.12f}e-14" for x in (PI_LO, PI_HI)])
    part_a(sys.argv[1])
    part_b()
    print("== C. Scalar chain from the record's stated finite bounds")
    chain(INPUT)
    negative_controls()
    print("PASS: independent exact checks")
