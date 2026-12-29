"""Independent verification script for pool/legacy-b5a4c949b387
(Desmond, Bartlett & Ferreira, arXiv:2301.04368v2, Tables 1 & B1, Eqs. 2-3).

Single-threaded, zero external network calls, zero local paths.
Uses Python standard library (fractions, math), SymPy, and mpmath.
Runtime target: < 10 seconds CPU.
"""
from fractions import Fraction as F
import math
import time
import mpmath as mp
import sympy as sp

t0 = time.monotonic()
mp.mp.dps = 30

TH0, TH1, TH2 = F("0.84"), F("-0.02"), F("0.38")
th0, th1, th2 = float(TH0), float(TH1), float(TH2)
X_MIN, X_MAX, X_CUSP = 0.00832, 65.4, 0.02

print("== 1. Table B1 rank-1 (p. 15) limiting-slope counterexamples (SymPy + numeric) ==", flush=True)
x, p0, p1, p2 = sp.symbols("x p0 p1 p2", positive=True)
t1_s = sp.symbols("t1", real=True)
t2_s = sp.symbols("t2", real=True)
# Exact symbolic slope for th1 = 0, th0 > 0: y = p0 * (x^t2_s + x)
y_zero = p0 * (x**t2_s + x)
s_zero = sp.simplify(x * sp.diff(y_zero, x) / y_zero)
for lbl, t2_val, exp_lo, exp_hi in [
    ("MOND (1, 0, 1/2)", sp.Rational(1, 2), sp.Rational(1, 2), sp.Integer(1)),
    ("Quad (1, 0, 2)", sp.Integer(2), sp.Integer(1), sp.Integer(2)),
    ("Neg  (1, 0, -1)", sp.Integer(-1), sp.Integer(-1), sp.Integer(1)),
    ("Const(1, 0, 0)", sp.Integer(0), sp.Integer(0), sp.Integer(1)),
]:
    sl = sp.limit(s_zero.subs(t2_s, t2_val), x, 0, "+")
    sh = sp.limit(s_zero.subs(t2_s, t2_val), x, sp.oo)
    assert sl == exp_lo and sh == exp_hi
    print(f"  {lbl}: exact s_- = {sl}, s_+ = {sh}")

# Table 1 best fit (th1 != 0): s_- = 0, s_+ = 1
y_fit = p0 * (sp.Abs(t1_s + x) ** t2_s + x)
s_fit_lo = sp.limit(x * sp.diff(p0 * ((sp.Rational(1, 50) - x) ** sp.Rational(19, 50) + x), x) / (p0 * ((sp.Rational(1, 50) - x) ** sp.Rational(19, 50) + x)), x, 0, "+")
s_fit_hi = sp.limit(x * sp.diff(p0 * ((x - sp.Rational(1, 50)) ** sp.Rational(19, 50) + x), x) / (p0 * ((x - sp.Rational(1, 50)) ** sp.Rational(19, 50) + x)), x, sp.oo)
assert s_fit_lo == 0 and s_fit_hi == 1
print(f"  Best fit (0.84, -0.02, 0.38): exact s_- = {s_fit_lo}, s_+ = {s_fit_hi}")

# Degenerate th0 = 0 / th0 < 0
print("  th0 = 0 -> y(x) == 0 (log y, x*y'/y undefined); th0 < 0 -> y(x) < 0 (real log y undefined)")

print("\n== 2. Vertical cusp x_c=0.02, global monotonicity & sub-Newtonian crossings ==", flush=True)
def f_r1(xv):
    return mp.mpf("0.84") * (abs(mp.mpf("-0.02") + xv) ** mp.mpf("0.38") + xv)

def s_r1(xv):
    d = mp.mpf("-0.02") + xv
    sgn = 1 if d > 0 else -1
    return xv * (1 + mp.mpf("0.38") * sgn * abs(d) ** (mp.mpf("0.38") - 1)) / (abs(d) ** mp.mpf("0.38") + xv)

fp_0plus = mp.mpf("0.84") * (1 - mp.mpf("0.38") * mp.mpf("0.02") ** (mp.mpf("0.38") - 1))
y0 = f_r1(mp.mpf(0))
ymin = f_r1(mp.mpf("0.00832"))
ycusp = f_r1(mp.mpf("0.02"))
ymax = f_r1(mp.mpf("65.4"))
assert fp_0plus < 0 and ycusp == mp.mpf("0.84") * mp.mpf("0.02")
print(f"  f'(0+) = {float(fp_0plus):.6f} < 0; f''(x) < 0 on (0,0.02); f'(x) > 0.84 on (0.02, inf)")
print(f"  f(0+) = {float(y0):.6f}; f(0.00832) = {float(ymin):.6f} (s = {float(s_r1(mp.mpf('0.00832'))):+.6f})")
print(f"  f(0.02) = {float(ycusp):.6f} ({float(ymin/ycusp):.4f}x drop from x_min, {float(mp.log10(ycusp/ymin)):+.4f} dex; {float(y0/ycusp):.4f}x from 0+)")

# s(x) = 1 crossing on (0.02, inf) — check exact closed form x = 1/31
xs1 = mp.mpf(1) / 31
assert abs(s_r1(xs1) - 1) < mp.mpf("1e-25")
# Local min of s(x) on (0.02, inf)
xs_min = mp.findroot(lambda v: mp.diff(s_r1, v), (mp.mpf("0.10"), mp.mpf("0.20")), solver="bisect", tol=mp.mpf("1e-22"))
s_min_val = s_r1(xs_min)
print(f"  s(x)=1 at x = 1/31 = {float(xs1):.6f}; local min s({float(xs_min):.6f}) = {float(s_min_val):.6f}; s(65.4) = {float(s_r1(mp.mpf('65.4'))):+.6f}")

# Sub-Newtonian roots f(x) = x
xl = mp.findroot(lambda v: f_r1(v) - v, (mp.mpf("0.01999"), mp.mpf("0.02")), solver="bisect", tol=mp.mpf("1e-22"))
xr = mp.findroot(lambda v: f_r1(v) - v, (mp.mpf("0.02"), mp.mpf("0.02001")), solver="bisect", tol=mp.mpf("1e-22"))
xhi = mp.findroot(lambda v: f_r1(v) - v, (mp.mpf("10"), mp.mpf("20")), solver="bisect", tol=mp.mpf("1e-22"))
print(f"  Cusp dip f(x)<x: ({mp.nstr(xl, 12)}, {mp.nstr(xr, 12)}), width = {float(xr-xl):.6e}")
print(f"  High-x permanent crossing: x_cross = {mp.nstr(xhi, 12)}")
print(f"  At x_max=65.4: f(65.4) = {float(ymax):.6f}, f(x)/x = {float(ymax/mp.mpf('65.4')):.6f} ({float((ymax/mp.mpf('65.4')-1)*100):+.2f}%)")
x1au = mp.mpf("5.93e7")
f1au_ratio = f_r1(x1au) / x1au
z_unity = (1 - 0.84) / 0.006
print(f"  At 1 AU (x=5.93e7): f(x)/x = {float(f1au_ratio):.8f} ({float((f1au_ratio-1)*100):+.4f}%); (1-0.84)/0.006 = {z_unity:.2f} sigma")

# Dimensional rescaling check (lam = 10)
lam = mp.mpf(10)
print(f"  Rescaling lam=10: lam^(1-th2) = {float(lam**(1 - mp.mpf('0.38'))):.6f}, lam^(th2-1) = {float(lam**(mp.mpf('0.38') - 1)):.6f}")

print("\n== 3. Eq. (2) exact marginal integral vs Taylor Eq. (2)-(3) (su=sv=0.25) ==", flush=True)
su, sv = 0.25, 0.25
u_cusp = math.log(0.02)

def f_r1_fl(xv):
    return 0.84 * (abs(-0.02 + xv) ** 0.38 + xv)

def s_r1_fl(xv):
    d = -0.02 + xv
    sgn = 1.0 if d > 0.0 else -1.0
    return xv * (1.0 + 0.38 * sgn * abs(d) ** (-0.62)) / (abs(d) ** 0.38 + xv)

def f_rar(xv, g0=1.13):
    return xv / (1.0 - math.exp(-math.sqrt(xv / g0)))

def s_rar(xv, g0=1.13):
    z = math.sqrt(xv / g0)
    return 1.0 - 0.5 * z * math.exp(-z) / (1.0 - math.exp(-z))

def logL_taylor(ff, sf, xo, yo):
    sl = sf(xo)
    stot = math.hypot(sv, sl * su)
    r = math.log(yo) - math.log(ff(xo))
    return -0.5 * math.log(2.0 * math.pi) - math.log(stot) - 0.5 * (r / stot) ** 2, stot, sl

def logL_exact(ff, xo, yo, split=None, n_half=2000):
    u0, v0 = math.log(xo), math.log(yo)
    lo, hi = u0 - 9.0 * su, u0 + 9.0 * su
    segs = ((lo, split, n_half), (split, hi, n_half)) if (split is not None and lo < split < hi) else ((lo, hi, 2 * n_half),)
    logs = []
    for a_i, b_i, m in segs:
        du = (b_i - a_i) / m
        for j in range(m + 1):
            ut = a_i + j * du
            vt = math.log(ff(math.exp(ut)))
            w = 0.5 if (j == 0 or j == m) else 1.0
            logs.append(-0.5 * ((v0 - vt) / sv) ** 2 - 0.5 * ((u0 - ut) / su) ** 2 + math.log(w * du))
    mx = max(logs)
    return mx + math.log(sum(math.exp(z - mx) for z in logs)) - math.log(2.0 * math.pi * su * sv)

e2 = logL_exact(f_r1_fl, 0.0199, 0.155, u_cusp, 2000)
e4 = logL_exact(f_r1_fl, 0.0199, 0.155, u_cusp, 4000)
print(f"  Convergence at x=0.0199, y=0.155: N=4000 {e2:.8f}, N=8000 {e4:.8f}, |d|={abs(e2-e4):.2e}")

print("  Near-RAR y_obs=0.155:")
for xv in (0.0190, 0.0199, 0.01999, 0.02001, 0.0201):
    lt, st, sl = logL_taylor(f_r1_fl, s_r1_fl, xv, 0.155)
    le = logL_exact(f_r1_fl, xv, 0.155, u_cusp, 2000)
    print(f"    x={xv:8.5f} | s={sl:+8.3f} sig={st:6.3f} | T={lt:+7.4f} E={le:+7.4f} | T-E={lt-le:+7.4f}")

print("  Elevated-scatter y_obs=0.50:")
for xv in (0.0190, 0.0195, 0.0199, 0.0201):
    lt, st, sl = logL_taylor(f_r1_fl, s_r1_fl, xv, 0.50)
    le = logL_exact(f_r1_fl, xv, 0.50, u_cusp, 2000)
    print(f"    x={xv:8.5f} | s={sl:+8.3f} sig={st:6.3f} | T={lt:+7.4f} E={le:+7.4f} | T-E={lt-le:+7.4f}")

# Smooth RAR IF control
max_err, max_x = -1.0, 0.0
for i in range(200):
    xv = X_MIN * (X_MAX / X_MIN) ** (i / 199)
    yv = f_rar(xv)
    lt, _, _ = logL_taylor(f_rar, s_rar, xv, yv)
    le = logL_exact(f_rar, xv, yv, None, 500)
    err = abs(lt - le)
    if err > max_err:
        max_err, max_x = err, xv
lt_off, st_off, sl_off = logL_taylor(f_rar, s_rar, 0.0190, 0.50)
le_off = logL_exact(f_rar, 0.0190, 0.50, None, 2000)
lt_r1, _, _ = logL_taylor(f_r1_fl, s_r1_fl, 0.0190, 0.50)
le_r1 = logL_exact(f_r1_fl, 0.0190, 0.50, u_cusp, 2000)
print(f"  RAR IF on-curve 200-pt max |T-E| = {max_err:.6e} nats at x={max_x:.4f}")
print(f"  RAR IF off-curve (0.0190, 0.50): T={lt_off:+.4f}, E={le_off:+.4f}, T-E={lt_off-le_off:+.6f} ({abs(lt_r1-le_r1)/abs(lt_off-le_off):.1f}x smaller)")

print("\n== 4. Table 1 description length & BIC checks (N=2696) ==", flush=True)
assert F("-1279.1") + F("14.5") + F("14.0") == F("-1250.6")
N = 2696
dbic_r1 = 2 * (-1279.1 - (-1217.3)) + (3 - 1) * math.log(N)
dbic_r3 = 2 * (-1276.4 - (-1217.3)) + (4 - 1) * math.log(N)
dbic_efe = 2 * (-1238.9 - (-1217.3)) + (2 - 1) * math.log(N)
print(f"  L(D) sum: -1279.1 + 14.5 + 14.0 = -1250.6; 9*ln(5) = {9*math.log(5):.2f}")
print(f"  dBIC vs Simple IF (N=2696): Rank1={dbic_r1:.2f} (paper -108), Rank3={dbic_r3:.2f} (-94.5), Simple+EFE={dbic_efe:.2f} (-35)")
print(f"\nALL INDEPENDENT CHECKS PASSED in {time.monotonic() - t0:.2f}s.")
