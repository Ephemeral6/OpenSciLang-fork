"""Independent re-check of legacy-fe8e5f3f3f5b (Newton, Principia, Corollary I kernel).

Usage:
    python -I check_corollary1.py MOTTE_1729_PAGE65.txt LATIN_1687_PAGE17.txt MOTTE_1846_PAGE90.txt

The three arguments are the raw wikitext of
  en.wikisource  Page:The_Mathematical_Principles_of_Natural_Philosophy_-_1729_-_Volume_1.djvu/65
  la.wikisource  Page:Principia_newton_la.djvu/17
  en.wikisource  Page:Newton's_Principia_(1846).djvu/90
fetched with action=raw. They are only read, never executed.
Written from scratch for this check; it does not import or run the original author's code.
"""
import hashlib
import itertools
import random
import re
import sys

import sympy as sp

FAIL = []


def check(cond, msg):
    print(("PASS " if cond else "FAIL ") + msg)
    if not cond:
        FAIL.append(msg)


def expect_false(cond, msg):
    """Negative control: the statement must NOT hold."""
    print(("PASS(neg) " if not cond else "FAIL(neg) ") + msg)
    if cond:
        FAIL.append("negative control did not fail: " + msg)


def norm_text(raw):
    t = raw.replace("{{ls}}", "s")
    t = re.sub(r"''", "", t)
    t = re.sub(r"\s+", " ", t)
    return t


# ---------------------------------------------------------------- C1 source
print("== C1 source text")
motte_raw = open(sys.argv[1], encoding="utf-8").read()
latin_raw = open(sys.argv[2], encoding="utf-8").read()
m1846_raw = open(sys.argv[3], encoding="utf-8").read()
for name, raw in (("motte1729_p65", motte_raw), ("latin1687_p17", latin_raw), ("motte1846_p90", m1846_raw)):
    print("sha256", name, hashlib.sha256(raw.encode("utf-8")).hexdigest())
motte = norm_text(motte_raw)
latin = norm_text(latin_raw)
m1846 = norm_text(m1846_raw)

check(re.search(r"\{\{rh\|[^\n]*\|21\}\}", motte_raw) is not None, "Motte 1729 djvu/65 running head carries printed page 21")
check("Pl. I. Fig. I." in motte, "Motte 1729 cites Pl. I. Fig. I.")
quotes = [
    "A body by two forces conjoined will describe the diagonal of a parallelogram, in the same time that it would describe the sides, by those forces apart",
    "complete the parallelogram ABCD",
    "AC, parallel to BD",
    "by both forces acting together, it will in the same time be carried in the diagonal from A to D",
    "But it will move in a right line from A to D, by Law I.",
]
for q in quotes:
    check(q in motte, "Motte 1729 contains: " + q[:60])
expect_false("complete the parallelogram ABDC" in motte, "Motte 1729 does not say 'parallelogram ABDC'")
expect_false("carried in the diagonal from A to C" in motte, "altered quote 'diagonal from A to C' absent")
check("compleatur parallelogrammum ABDC" in latin, "Latin 1687 says 'compleatur parallelogrammum ABDC'")
expect_false("parallelogrammum ABCD" in latin, "Latin 1687 does not say 'parallelogrammum ABCD'")
check("lineam AC ipsi BD parallelam" in latin, "Latin 1687: AC parallel to BD")
check("per Legem I" not in latin and "Legem primam" not in latin,
      "Latin 1687 Corollary I has no closing appeal to Law I (sentence present in Motte 1729)")
check("complete the parallelogram ABCD" in m1846, "Motte/Chittenden 1846 also prints 'parallelogram ABCD'")

# Internal consistency of the labelling: with D = B + C - A, AC || BD and the
# lines BD and CD meet at D, i.e. the cyclic order is A-B-D-C in every edition.
A, B, C = sp.Matrix([0, 0]), sp.Matrix([5, 1]), sp.Matrix([2, 3])
D = B + C - A
cr = lambda u, v: u[0] * v[1] - u[1] * v[0]
check(cr(C - A, D - B) == 0, "D=B+C-A gives AC || BD (as both texts state)")
check(cr(B - A, D - C) == 0, "D=B+C-A gives AB || CD")
expect_false(cr(C - A, (A + C - B) - B) == 0, "cyclic-ABCD reading D'=A+C-B would not make AC || BD")

# ---------------------------------------------------------------- C2 identities
print("== C2 symbolic identities")
vx, vy, wx, wy, u, a, b, t = sp.symbols("vx vy wx wy u a b t", integer=True)
ax, ay, bx, by_, cx, cy = sp.symbols("ax ay bx by cx cy", integer=True)
nsq = lambda x, y: x * x + y * y
dot = vx * wx + vy * wy
crs = vx * wy - vy * wx
Nv, Nw = nsq(vx, vy), nsq(wx, wy)
Nr = nsq(vx + wx, vy + wy)          # spec: componentwise resultant, no cross term pre-expanded
Nd = nsq(vx - wx, vy - wy)
zero = lambda e: sp.expand(e) == 0
check(zero(Nr - (Nv + Nw + 2 * dot)), "law of cosines |v+w|^2 = |v|^2+|w|^2+2 v.w")
check(zero(Nd - (Nv + Nw - 2 * dot)), "difference expansion |v-w|^2 = |v|^2+|w|^2-2 v.w")
check(zero(Nr + Nd - 2 * (Nv + Nw)), "parallelogram law")
check(zero(Nv * Nw - (dot ** 2 + crs ** 2)), "Lagrange identity |v|^2|w|^2 = (v.w)^2+(v x w)^2")
Dx, Dy = bx + cx - ax, by_ + cy - ay
check(zero((Dx - ax) - ((bx - ax) + (cx - ax))) and zero((Dy - ay) - ((by_ - ay) + (cy - ay))),
      "vertex shift D-A = (B-A)+(C-A)")
side = lambda uu, aa, tt: tt * (uu + aa)
joint = t * (u + a + b)
check(zero(side(u, a, t) + side(u, b, t) - (joint + t * u)), "drift gap side+side = joint + t*u")
# negative controls
mut = {
    "drop_cross_term": Nv + Nw,
    "wrong_dot_sign": Nv + Nw - 2 * dot,
    "scalar_sum_conflation": Nv + Nw + 2 * (vx * wy + vy * wx),
    "drop_y_component(norm_sq)": vx * vx + wx * wx + 2 * dot,
}
for k, e in mut.items():
    expect_false(zero(Nr - e), "mutant %s equals spec symbolically" % k)
expect_false(zero(side(u, a, t) + side(u, b, t) - joint), "drift without t*u term")
sub = {vx: 3, vy: 0, wx: 0, wy: 4}
check(Nr.subs(sub) == 25 and mut["scalar_sum_conflation"].subs(sub) == 49,
      "(3,0)+(0,4): spec 25, scalar-sum mutant 49")
sub2 = {vx: 3, vy: 0, wx: 2, wy: 2}
check(Nr.subs(sub2) == 29 and (Nv + Nw).subs(sub2) == 17, "(3,0)+(2,2): |v+w|^2=29, |v|^2+|w|^2=17")
sub3 = {vx: 3, vy: 0, wx: -3, wy: 0}
check(Nr.subs(sub3) == 0 and (3 + 3) ** 2 == 36, "(3,0)+(-3,0): 0 < 36")

# ---------------------------------------------------------------- C3 inequalities
print("== C3 exhaustive inequalities")
R = range(-6, 7)
ok_py = ok_cs = ok_strict = ok_scalar = True
eq_collinear = 0
n_scalar = 0
sq = {k * k: k for k in range(0, 13)}
for p, q, r, s in itertools.product(R, R, R, R):
    nv, nw = p * p + q * q, r * r + s * s
    nr = (p + r) ** 2 + (q + s) ** 2
    d, c = p * r + q * s, p * s - q * r
    ok_py &= ((nr == nv + nw) == (d == 0))
    ok_cs &= d * d <= nv * nw
    if c != 0:
        ok_strict &= d * d < nv * nw
    elif nv and nw:
        eq_collinear += (d * d == nv * nw)
    # scalar magnitudes: exact integer only when norms are perfect squares
    if nv in sq and nw in sq:
        mv, mw = sq[nv], sq[nw]
        n_scalar += 1
        ok_scalar &= nr <= (mv + mw) ** 2
        if c != 0:
            ok_scalar &= nr < (mv + mw) ** 2
    # general real magnitudes: (mv+mw)^2 > nr  <=>  mv*mw > d ; compare squares when d >= 0
    if c != 0:
        ok_scalar &= (d < 0) or (nv * nw > d * d)
check(ok_py, "Pythagoras <=> orthogonal on [-6,6]^4")
check(ok_cs and ok_strict, "Cauchy-Schwarz, strict when cross != 0, on [-6,6]^4")
check(ok_scalar, "scalar-magnitude sum strictly exceeds |v+w| when non-collinear (%d integer-norm cases)" % n_scalar)
check(eq_collinear > 0, "collinear nonzero pairs attain equality (%d cases): strictness needs non-collinearity" % eq_collinear)
expect_false(all(((p * r + q * s) ** 2 < (p * p + q * q) * (r * r + s * s))
                 for p, q, r, s in itertools.product(R, R, R, R) if (p, q) != (0, 0) and (r, s) != (0, 0)),
             "strict CS without the non-collinear premise")
ok_rest = True
for uu, aa, bb in itertools.product(range(-3, 4), repeat=3):
    for tt in (-3, -2, -1, 1, 2, 3):
        ok_rest &= ((side(uu, aa, tt) + side(uu, bb, tt) == tt * (uu + aa + bb)) == (uu == 0))
check(ok_rest, "for t != 0: parallelogram sum equals joint displacement <=> u = 0")
check(side(2, 1, 0) + side(2, 1, 0) == 0 * (2 + 1 + 1), "t = 0 is excluded for a reason: equality holds with u = 2")

# ---------------------------------------------------------------- C4 bounds
print("== C4 overflow bounds over the full i16 box")
LO, HI = -32768, 32767
I32 = (-(1 << 31), (1 << 31) - 1)
I64 = (-(1 << 63), (1 << 63) - 1)
corners = (LO, HI)


def box_range(f, nargs):
    vals = [f(*xs) for xs in itertools.product(corners, repeat=nargs)]
    return min(vals), max(vals)


def fits(rng, lim):
    return lim[0] <= rng[0] and rng[1] <= lim[1]


f_rx = lambda x, y: x + y
f_nsq = lambda x, y: x * x + y * y
f_dot = lambda p, q, r, s: p * r + q * s
f_rns = lambda p, q, r, s: f_nsq(p, q) + f_nsq(r, s) + 2 * f_dot(p, q, r, s)
f_rns_partial = lambda p, q, r, s: f_nsq(p, q) + f_nsq(r, s)
f_crs = lambda p, q, r, s: p * s - q * r
# norm_sq minimum is 0 at an interior point (x=y=0): corners give max only.
rx = box_range(f_rx, 2)
check(rx == (-65536, 65534) and fits(rx, I32), "resultant_x/y range %s, fits i32" % (rx,))
nmax = box_range(f_nsq, 2)[1]
check(nmax == 2147483648 == I32[1] + 1, "norm_sq max %d = i32::MAX + 1" % nmax)
dr = box_range(f_dot, 4)
check(dr == (-2147418112, 2147483648) and fits(dr, I64) and not fits(dr, I32), "dot range %s needs i64" % (dr,))
rmax = box_range(lambda p, q, r, s: (p + r) ** 2 + (q + s) ** 2, 4)[1]
check(rmax == 8589934592 and rmax <= I64[1], "resultant_norm_sq max %d fits i64" % rmax)
pr = box_range(f_rns_partial, 4)
twodot = (2 * dr[0], 2 * dr[1])
check(fits((0, pr[1]), I64) and fits(twodot, I64) and fits((0, pr[1] + twodot[1]), I64),
      "all intermediate sums in resultant_norm_sq fit i64")
cr_rng = box_range(f_crs, 4)
# First run expected "fits i64 only"; that expectation was wrong (see record). Corrected check:
check(fits(cr_rng, I64) and fits(cr_rng, I32) and I32[1] - cr_rng[1] == 32767,
      "cross range %s already fits i32 (margin 32767); i64 is safe but not required" % (cr_rng,))
# i32 narrowing mutant: single squares fit, the sum overflows by exactly 1
check(LO * LO <= I32[1] and HI * HI <= I32[1], "each i16 square fits i32")
expect_false(LO * LO + LO * LO <= I32[1], "i32 sum of two squares at (-32768,-32768) fits")
check(LO * LO + LO * LO - I32[1] == 1, "overflow excess is exactly 1")
# sampled check that corners really bound the box (random interior points never exceed)
rng = random.Random(1227)
ok_box = True
for _ in range(200000):
    p, q, r, s = (rng.randint(LO, HI) for _ in range(4))
    ok_box &= dr[0] <= f_dot(p, q, r, s) <= dr[1] and f_rns(p, q, r, s) <= rmax and cr_rng[0] <= f_crs(p, q, r, s) <= cr_rng[1]
check(ok_box, "200000 random i16 points stay inside corner bounds")

# ---------------------------------------------------------------- C5 mutants
print("== C5 implementation vs spec; mutants must disagree somewhere")
spec_rns = lambda p, q, r, s: (p + r) ** 2 + (q + s) ** 2
impl = {
    "positive": lambda p, q, r, s: f_nsq(p, q) + f_nsq(r, s) + 2 * f_dot(p, q, r, s),
    "drop_cross_term": lambda p, q, r, s: f_nsq(p, q) + f_nsq(r, s),
    "wrong_dot_sign": lambda p, q, r, s: f_nsq(p, q) + f_nsq(r, s) - 2 * f_dot(p, q, r, s),
    "scalar_sum_conflation": lambda p, q, r, s: f_nsq(p, q) + f_nsq(r, s) + 2 * (p * s + q * r),
}
pts = [(rng.randint(LO, HI), rng.randint(LO, HI), rng.randint(LO, HI), rng.randint(LO, HI)) for _ in range(200000)]
pts += list(itertools.product(corners, repeat=4))
check(all(impl["positive"](*x) == spec_rns(*x) for x in pts), "positive resultant_norm_sq == spec on %d points" % len(pts))
for k in ("drop_cross_term", "wrong_dot_sign", "scalar_sum_conflation"):
    w = next(x for x in pts if impl[k](*x) != spec_rns(*x))
    check(True, "%s differs from spec, e.g. at %s: %d vs %d" % (k, w, impl[k](*w), spec_rns(*w)))
check(impl["scalar_sum_conflation"](3, 0, 0, 4) == 49, "scalar_sum_conflation gives 49 at (3,0)+(0,4)")
check(next(((x, y) for x in (0, 1) for y in (1, 2) if x * x != f_nsq(x, y)), None) == (0, 1),
      "drop_y_component: norm_sq(0,1)=1 but mutant gives 0")
w32 = (LO, LO)
check(f_nsq(*w32) > I32[1], "i32_overflow_narrow: true value at (-32768,-32768) exceeds i32")

print()
print("RESULT:", "ALL CHECKS PASSED" if not FAIL else "FAILURES: %d" % len(FAIL))
for f in FAIL:
    print("  -", f)
sys.exit(1 if FAIL else 0)
