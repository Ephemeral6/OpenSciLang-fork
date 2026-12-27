# Independent check (GavinNull / Claude Opus 5.5) of kelvin-angle-limit:
#  (1) leading constant 5a with interval arithmetic,
#  (2) heuristic optimisation psi(z)=z+sqrt(K/d) z^(-1/4) -> minimiser a, value 5a,
#  (3) the per-face table of moments.md section 3 for ALL t >= 0.14 (exact Sturm root
#      isolation over Q), the |W_R| >= C^2 sqrt3/2 inputs, and the section-4 constants,
#  (4) negative controls: perturbed table rows must fail.
# Standard library + sympy + mpmath.  Run: python consts_moments.py
import sys
from fractions import Fraction as Fr
import mpmath
import sympy as sp
from mpmath import iv, mp

print(f"# python {sys.version.split()[0]}, sympy {sp.__version__}, mpmath {mpmath.__version__}")
iv.dps = 40
mp.dps = 40
pi = iv.pi
s = (36 * pi) ** (iv.mpf(1) / 3)
b = pi / 3
d = pi / (9 * iv.sqrt(3))
K = b * s * iv.sqrt(10 * pi / 9)
a = (K / (16 * d)) ** (iv.mpf(2) / 5)
A0 = (2 * s ** 2 / 3) / (8 * d * a)
print("s  =", s)
print("d  =", d)
print("K  =", K)
print("a  =", a)
print("5a =", 5 * a)
lo, hi = iv.mpf('7.69077111570531800'), iv.mpf('7.69077111570531801')
print("claimed bracket 7.69077111570531800 < 5a < ...801 :", (5 * a).a > lo.b and (5 * a).b < hi.a)
print("A0 =", A0)

# (2) symbolic minimisation of psi
z, k = sp.symbols('z k', positive=True)       # k = sqrt(K/d)
psi = z + k * z ** sp.Rational(-1, 4)
zc = sp.solve(sp.diff(psi, z), z)
print("psi'(z)=0, positive root ->", zc[0], "; psi(z*)/z* =", sp.simplify(psi.subs(z, zc[0]) / zc[0]))
print("check z* = (K/(16d))^(2/5):", sp.simplify(zc[0] - (k ** 2 / 16) ** sp.Rational(2, 5)) == 0)

# needle constant d: unit-volume cone of a regular j-gon cross-section, D/S^2 -> pi(2-j/3)/(3 j tan(pi/j))
for j in (3, 4, 5):
    r = pi * (2 - iv.mpf(j) / 3) / (3 * j * iv.tan(pi / j))
    print("j=%d cone ratio D/S^2 ->" % j, r, *(["= d"] if j == 3 else []))
print("prism ratio / d =", (pi / (12 * iv.sqrt(3))) / d)

# near-sphere constant: circumscribed regular hexagons of area A, unit volume.
#  x = s*sum I/(8 pi r0^4), Lambda = s*sqrt(2 sqrt3/A), I_hex = 5 A^2/(18 sqrt3)
A_, s_, r0 = sp.symbols('A s r0', positive=True)
x_hex = s_ * (s_ / A_ * 5 * A_ ** 2 / (18 * sp.sqrt(3))) / (8 * sp.pi * r0 ** 4)
Lam = s_ * sp.sqrt(2 * sp.sqrt(3) / A_)
kap = sp.simplify((sp.pi / 3 * Lam * sp.sqrt(x_hex)).subs(s_, 4 * sp.pi * r0 ** 2))
print("hexagonal b*Lambda*sqrt(x) =", kap, "; equals K/s*s? ",
      sp.simplify(kap - sp.pi / 3 * 4 * sp.pi * r0 ** 2 * sp.sqrt(10 * sp.pi / 9)) == 0)

# (M1) -> (M2) algebra
S, L_ = sp.symbols('S Lambda', positive=True)
c6 = 5 / (18 * sp.sqrt(3)); p6sq = 8 * sp.sqrt(3)
Lsq = 4 * L_ ** 2 / (p6sq * S ** 2)
lhs = sp.expand(sp.simplify(L_ ** 2 * c6 * (S / Lsq + sp.Rational(9, 20) / Lsq ** 2)))
print("Lambda^2*c6*(S/L^2+9/(20L^4)) =", lhs)

# (3) per-face table.  P(t) = .9923 t^4 - 3 t^2 + C t - D0 must be > 0 for all t >= 0.14.
t = sp.symbols('t')
rows = [  # (label, k_for_D0_target, R, C, D0)
    ("k<=3", 0, Fr(7, 4), Fr(24, 10), Fr(225, 1000)),
    ("k=4", 4, Fr(7, 4), Fr(214, 100), Fr(75, 1000)),
    ("k=5", 5, Fr(7, 4), Fr(2047, 1000), Fr(375, 10000)),
    ("k=6", 6, Fr(5, 4), Fr(2), Fr(-8, 1000)),
    ("k=6 gap>=pi/2", 6, Fr(5, 4), Fr(201, 100), Fr(0)),
    ("k=7", 7, Fr(7, 4), Fr(1972, 1000), Fr(-375, 10000)),
    ("k=8", 8, Fr(7, 4), Fr(195, 100), Fr(-75, 1000)),
    ("k>=9", 9, Fr(7, 4), Fr(1904, 1000), Fr(-1125, 10000)),
]


def positive_on_tail(C, D0, t0=sp.Rational(7, 50)):
    P = sp.Poly(sp.Rational(9923, 10000) * t ** 4 - 3 * t ** 2 + sp.Rational(C.numerator, C.denominator) * t
                - sp.Rational(D0.numerator, D0.denominator), t)
    nroots = P.count_roots(t0, 10 ** 6)          # exact Sturm count on [t0, 1e6]
    big = all(c > 0 for c in [P.LC()])           # leading coeff >0, and no roots beyond 1e6 (Cauchy bound < 1e6)
    return nroots == 0 and P.eval(t0) > 0 and big


def W_lower(kk, R, gapcase=False):
    R = iv.mpf(R.numerator) / R.denominator
    th = iv.atan2(iv.sqrt(R ** 2 - 1), iv.mpf(1))   # = arccos(1/R)

    def f(v):
        # f_R(v): tan branch for v <= theta, linear branch afterwards (caller ensures branch decided)
        return iv.tan(v) if v.b <= th.a else iv.sqrt(R ** 2 - 1) + R ** 2 * (v - th)
    if gapcase:
        v1 = pi / 4
        assert v1.a > th.b
        v2 = (pi - v1) / 5
        assert v2.b < th.a
        # g(v)=f(v)+5f((pi-v)/5) is convex; g'(pi/4)=R^2 - sec^2(3pi/20) > 0, so min at v=pi/4
        dg = R ** 2 - 1 / iv.cos(v2) ** 2
        assert dg.a > 0
        return f(v1) + 5 * f(v2)
    if kk <= 3:
        v = pi / 3
        assert v.a > th.b
        return 3 * f(v)
    if kk >= 9:
        return pi
    v = pi / kk
    assert v.b < th.a
    return kk * iv.tan(v)


print("\nper-face table (moments.md sec.3):")
allok = True
for lab, kk, R, C, D0 in rows:
    W = W_lower(kk, R, gapcase="gap" in lab)
    need = (iv.mpf(C.numerator) / C.denominator) ** 2 * iv.sqrt(3) / 2
    okC = W.a >= need.b or (lab == "k=6" and abs(W - need).b < 1e-30)   # k=6: equality 2*sqrt3
    okP = positive_on_tail(C, D0)
    target = Fr(3, 80) * (6 - kk)
    okD = D0 >= target
    exc = lab == "k=6"                      # general k=6 row: D0 < 0 is handled by sec. 4, not by the table
    allok &= okC and okP and (okD or exc)
    print(f"  {lab:14s} |W|lb={mp.nstr(W.a, 8):>10s} need={mp.nstr(need.b, 8):>10s} C-ok={okC} "
          f"P>0 on [0.14,inf)={okP} D0>=3(6-k)/80: {okD}" + (" (exception: sec. 4)" if exc else ""))
print("table rows all pass:", allok)

# section-4 constants
p6 = iv.sqrt(8 * iv.sqrt(3)); c6i = 5 / (18 * iv.sqrt(3))
print("disk ratio 1/(2 pi c6) =", 1 / (2 * pi * c6i), "> .9923")
print("small faces: 3 p6 sqrt(1/50)/(2 sqrt pi) =", 3 * p6 * iv.sqrt(iv.mpf(1) / 50) / (2 * iv.sqrt(pi)), "<= .46")
pmax = (iv.mpf(9) / (4 * iv.mpf('0.9923')) + iv.mpf('1e-5')) * p6 / 2
print("p <", pmax, "; p/2+l <", pmax / 2 + iv.mpf('0.03'), "(<2.15)")
print("ell/p6 bound:", iv.mpf('1e-5') + iv.mpf('0.008') - iv.mpf('0.00011'), "(<.008); ell <", iv.mpf('0.008') * p6)
print("bracket 1/p6 - 2.15^2*0.03/(4c6) =", 1 / p6 - iv.mpf('2.15') ** 2 * iv.mpf('0.03') / (4 * c6i), "> 0")
print("6H(pi/3) inverse = c6 ?", 1 / (6 * 3 * iv.sin(pi / 3) / (2 + iv.cos(pi / 3))), c6i)

# (4) negative controls: each perturbed row must FAIL
print("\nnegative controls (should all print False):")
neg = [("k=5, D0+.002", Fr(2047, 1000), Fr(375, 10000) + Fr(2, 1000)),
       ("k=6 general row with D0=0 (sec.4 needed)", Fr(2), Fr(0)),
       ("k=7, C-.01", Fr(1962, 1000), Fr(-375, 10000)),
       ("k<=3, D0+.15", Fr(24, 10), Fr(375, 1000))]
for lab, C, D0 in neg:
    print("  ", lab, "->", positive_on_tail(C, D0))
W5 = 5 * iv.tan(pi / 5); need5 = iv.mpf('2.06') ** 2 * iv.sqrt(3) / 2
print("   k=5 with C=2.06: |W| >= C^2 sqrt3/2 ?", W5.a >= need5.b)
