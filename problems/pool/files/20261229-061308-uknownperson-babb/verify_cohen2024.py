"""Independent verification script for pool/legacy-ddff65d831ad
(Cohen-Cobos et al., Front. Phys. 11:1315966, 2024; DOI: 10.3389/fphy.2023.1315966).

Single-threaded, zero external network calls, zero local paths.
Uses Python standard library (fractions, math), SymPy, and mpmath.
Runtime target: < 5 seconds CPU.
"""
from fractions import Fraction as F
import time
import mpmath as mp
import sympy as sp

t0 = time.monotonic()
mp.mp.dps = 30

print("== 1. Eq. (3) Spherical-cap arc length (p. 4) ==", flush=True)
h = F(2)  # mm (Sec. 3.2: h = 2.00 mm, R in [3.00, 13.00] mm)
for R, note in [
    (F(3), "min cap"),
    (F(4), "Fig. 7"),
    (F(6), "Fig. 5A"),
    (F(12), "Fig. 5B"),
    (F(13), "max cap"),
]:
    arg_true = (R - h) / R
    arg_lit = (R - h) / h
    dp = 2 * mp.sqrt(mp.mpf(h.numerator) * (2 * R - h))
    dc_true = mp.mpf(R.numerator) * (mp.pi - 2 * mp.asin(mp.mpf(arg_true.numerator) / arg_true.denominator))
    assert dc_true > dp > 0
    if abs(arg_lit) <= 1:
        dc_lit = mp.mpf(R.numerator) * (mp.pi - 2 * mp.asin(mp.mpf(arg_lit.numerator) / arg_lit.denominator))
        err = dc_lit - dc_true
        pct = 100 * err / dc_true
        print(
            f"  R={str(R):>2s} mm ({note:7s}): dp={float(dp):.6f}, dc_true={float(dc_true):.6f}, "
            f"lit={float(dc_lit):.6f}, err={float(err):+.6f} mm ({float(pct):+.2f}%)"
        )
    else:
        print(
            f"  R={str(R):>2s} mm ({note:7s}): dp={float(dp):.6f}, dc_true={float(dc_true):.6f}, "
            f"lit arg (R-h)/h={arg_lit} > 1 (non-real arcsin)"
        )
print(f"  Exact R=4 true dc = 8*pi/3 = {float(8 * mp.pi / 3):.6f} mm, dp = 4*sqrt(3) = {float(4 * mp.sqrt(3)):.6f} mm")

print("\n== 2. Eq. (8) Nine-point Laplacian stencil & Fourier/CFL analysis (p. 6) ==", flush=True)
x, y, dx, a, b, c, d, e, f0 = sp.symbols("x y dx a b c d e f0")
u_gen = a * x**2 + b * y**2 + c * x * y + d * x + e * y + f0
card_gen = u_gen.subs(x, x + dx) + u_gen.subs(x, x - dx) + u_gen.subs(y, y + dx) + u_gen.subs(y, y - dx)
diag_gen = (
    u_gen.subs({x: x + dx, y: y + dx})
    + u_gen.subs({x: x - dx, y: y + dx})
    + u_gen.subs({x: x + dx, y: y - dx})
    + u_gen.subs({x: x - dx, y: y - dx})
)
lap_eq8_sym = sp.expand(diag_gen + 4 * card_gen - 20 * u_gen)
lap_true_sym = sp.expand(sp.diff(u_gen, x, 2) + sp.diff(u_gen, y, 2))
assert sp.expand(lap_eq8_sym - 6 * dx**2 * lap_true_sym) == 0
print(f"  General quadratic: true={lap_true_sym}, Eq.(8)={lap_eq8_sym}, ratio=6*dx^2")

subs_spec = {a: 3, b: 5, c: 7, d: 0, e: 0, f0: 0, x: 2, y: -1, dx: 1}
assert lap_true_sym.subs(subs_spec) == 16
assert lap_eq8_sym.subs(subs_spec) == 96
print(
    f"  u=3x^2+5y^2+7xy at (2,-1), dx=1: true={lap_true_sym.subs(subs_spec)}, "
    f"Eq.(8)={lap_eq8_sym.subs(subs_spec)}, (1/6)*Eq.(8)={lap_eq8_sym.subs(subs_spec)/6}"
)

# Fourier symbol & isotropy expansion (use polynomial series of cos)
k, th, hdx = sp.symbols("k th hdx", positive=True)
xi = k * hdx * sp.cos(th)
eta = k * hdx * sp.sin(th)
cos_xi = 1 - xi**2 / 2 + xi**4 / 24
cos_eta = 1 - eta**2 / 2 + eta**4 / 24
ser5 = sp.expand((2 * cos_xi + 2 * cos_eta - 4) / hdx**2)
ser9 = sp.expand((4 * cos_xi * cos_eta + 8 * cos_xi + 8 * cos_eta - 20) / (6 * hdx**2))
# Keep up to O(hdx^2)
ser5_trunc = sp.Add(*[term for term in ser5.args if sp.Poly(term, hdx).degree() <= 2])
ser9_trunc = sp.Add(*[term for term in ser9.args if sp.Poly(term, hdx).degree() <= 2])
c5_2 = sp.expand(ser5_trunc.coeff(hdx, 2))
c9_2 = sp.expand(ser9_trunc.coeff(hdx, 2))
# Check 9-pt coefficient == k^4 / 12 using trig identity cos^2 + sin^2 = 1
assert sp.simplify(c9_2 - k**4 / 12) == 0
assert sp.simplify(c5_2 - k**4 / 12 * (1 - 2 * sp.sin(th)**2 * sp.cos(th)**2)) == 0
print(f"  Fourier 5-pt : -k^2 + (k^4*dx^2/12)*(1 - 2*sin^2(th)*cos^2(th)) + O(dx^4)")
print(f"  Fourier 9-pt : -k^2 + (k^4*dx^2/12) + O(dx^4)  (isotropic at O(dx^2))")

# Exact Nyquist eigenvalues (dx = 1)
lam5_pp = F(2 * (-1) + 2 * (-1) - 4)
lam9_p0 = F(4 * (-1) * 1 + 8 * (-1) + 8 * 1 - 20, 6)
lam9_pp = F(4 * (-1) * (-1) + 8 * (-1) + 8 * (-1) - 20, 6)
lam8_pp = F(4 * (-1) * (-1) + 8 * (-1) + 8 * (-1) - 20)
print(
    f"  Nyquist eigenvalues: 5-pt(pi,pi)={lam5_pp}; 9-pt(pi,0)={lam9_p0}, 9-pt(pi,pi)={lam9_pp}; Eq.(8)(pi,pi)={lam8_pp}"
)
print(
    f"  Explicit Euler CFL r=D*dt/dx^2: 5-pt L2/Linf <= {F(-2)/lam5_pp}; "
    f"norm 9-pt L2 <= {F(-2)/lam9_pp}, Linf <= {F(6, 20)}; "
    f"Eq.(8) L2 <= {F(-2)/lam8_pp}, Linf <= {F(1, 20)}; sqrt(6) = {float(mp.sqrt(6)):.6f}"
)

print("\n== 3. Eqs. (12)-(16) Strong-field extrapolation, 2PN & finite box (pp. 7-8) ==", flush=True)
r, Rs, rbar = sp.symbols("r Rs rbar", positive=True)
for rr in (F(1), F(3, 2), F(2)):
    val = F(1) - F(2) / rr
    print(f"  Eq.(16) D/Du at r/Rs={str(rr):>3s}: {val}")

v_rad = sp.series(1 - Rs / r, Rs, 0, 3).removeO()
v_tan = sp.series(sp.sqrt(1 - Rs / r), Rs, 0, 3).removeO()
print(f"  Standard Schwarzschild coord light speeds: radial={v_rad}, tangential={v_tan}")

n_iso = (1 + Rs / (4 * rbar)) ** 3 / (1 - Rs / (4 * rbar))
n_iso_ser = sp.series(n_iso, Rs, 0, 2).removeO()
D_iso_ratio = 1 / n_iso**2
val_D_iso_half = sp.simplify(D_iso_ratio.subs(rbar, Rs / 2))
r_schw_half = sp.simplify((rbar * (1 + Rs / (4 * rbar)) ** 2).subs(rbar, Rs / 2))
print(f"  Isotropic n_iso series = {n_iso_ser}; at rbar=Rs/2 (r={r_schw_half}): D_iso/Du = {val_D_iso_half}")
# Isotropic photon sphere: d(rbar * n_iso)/drbar = 0
rbar_ph = (2 + sp.sqrt(3)) * Rs / 4
assert sp.simplify(sp.diff(rbar * n_iso, rbar).subs(rbar, rbar_ph)) == 0
b_crit_iso = sp.simplify((rbar * n_iso).subs(rbar, rbar_ph))
print(f"  Isotropic photon sphere: rbar_ph=(2+sqrt(3))/4 Rs (~{float(rbar_ph.subs(Rs,1)):.6f} Rs), b_crit={b_crit_iso} (~{float(b_crit_iso.subs(Rs,1)):.6f} Rs)")

# Eq. (16) and GR photon spheres
b16 = r * (1 - 2 * Rs / r) ** (-sp.Rational(1, 2))
r_ph_16 = sp.solve(sp.diff(b16, r), r)[0]
b_crit_16 = sp.simplify(b16.subs(r, r_ph_16))
b_gr = r / sp.sqrt(1 - Rs / r)
r_ph_gr = sp.solve(sp.diff(b_gr, r), r)[0]
b_crit_gr = sp.simplify(b_gr.subs(r, r_ph_gr))
ratio_b = sp.simplify(b_crit_16 / b_crit_gr)
assert ratio_b == 2
print(f"  GR photon sphere      : r_ph={r_ph_gr}, b_crit={b_crit_gr} (~{float(b_crit_gr.subs(Rs,1)):.6f} Rs)")
print(f"  Eq.(16) photon sphere : r_ph={r_ph_16}, b_crit={b_crit_16} (~{float(b_crit_16.subs(Rs,1)):.6f} Rs), b_crit ratio={ratio_b}")

# Fast exact 2PN derivation via manual substitution t = sin(phi), phi in [0, pi/2]
# Avoids algebraic square-root integrals that hang SymPy.
phi, eps, eb = sp.symbols("phi eps eb", real=True)
st = sp.sin(phi)
q_term = (1 + st + st**2) / (1 + st)  # (1 - sin^3)/(1 - sin^2)
# GR integrand after d(sin phi) / sqrt(1 - sin^2 phi) = dphi:
#   2 * (1 - eps * q_term)^(-1/2) = 2 * (1 + eps*q/2 + 3*eps^2*q^2/8 + ...)
gr_1 = sp.integrate(sp.Rational(1) * (1 - st) + st, (phi, 0, sp.pi / 2))  # dummy placeholder removed below
# Exact elementary primitives for int_0^{pi/2} q(phi) dphi and q(phi)^2 dphi via Weierstrass/trig:
# Notice q(phi) = st + 1/(1 + st)!
assert sp.simplify(q_term - (st + 1 / (1 + st))) == 0
I_q = sp.integrate(st + 1 / (1 + st), (phi, 0, sp.pi / 2))
# Verify via mpmath as well
I_q_q2 = sp.integrate((st + 1 / (1 + st))**2, (phi, 0, sp.pi / 2))
print(f"  Elementary 2PN integrals: int q dphi = {I_q}, int q^2 dphi = {I_q_q2}")
# Actually: 1/(1+sin phi) = sec(phi)^2 - tan(phi)sec(phi), easy!
# GR: alpha(u0) = 2 * (u0/2 * I_q + 3*u0^2/8 * I_q2)
c1_gr = sp.simplify(I_q)
c2_gr_u0 = sp.simplify(sp.Rational(3, 4) * I_q_q2)
# u0 = eb + eb^2/2 + O(eb^3) -> alpha(eb) = c1_gr*eb + (c1_gr/2 + c2_gr_u0)*eb^2
alpha_gr_c2 = sp.simplify(c1_gr / 2 + c2_gr_u0)
assert c1_gr == 2 and alpha_gr_c2 == sp.Rational(15, 16) * sp.pi
print(f"  Exact 2PN GR      (eb=Rs/b): {c1_gr}*eb + ({alpha_gr_c2})*eb^2")

# Eq. (16): integrand = 2 * (1 - 2*eps*st)^(1/2) * (1 - 2*eps*q)^(-1/2)
#   Expand in eps:
#   eps^1: 2 * (q - st) = 2/(1 + st)
#   eps^2: 2 * (-st^2/2 - st*q + 3*q^2/2)
I_16_1 = sp.integrate(2 / (1 + st), (phi, 0, sp.pi / 2))
I_16_2 = sp.integrate(2 * (-st**2 / 2 - st * (st + 1 / (1 + st)) + sp.Rational(3, 2) * (st + 1 / (1 + st))**2), (phi, 0, sp.pi / 2))
# u0^2 (1 - 2 u0) = eb^2 -> u0 = eb + eb^2 + O(eb^3)
alpha_16_c2 = sp.simplify(I_16_1 + I_16_2)
assert I_16_1 == 2 and alpha_16_c2 == 2 * sp.pi
ratio_2pn = sp.Rational(alpha_16_c2 / sp.pi) / sp.Rational(alpha_gr_c2 / sp.pi)
assert ratio_2pn == F(32, 15)
print(f"  Exact 2PN Eq.(16) (eb=Rs/b): {I_16_1}*eb + ({alpha_16_c2})*eb^2, ratio={ratio_2pn}")

# High-precision mpmath quadrature (30 dps)
def alpha_gr_mp(bval):
    bm = mp.mpf(bval)
    # Solve u0^2 (1 - u0) = 1/b^2 on physical branch u0 in (0, 2/3)
    u0 = mp.mpf(1) / bm
    for _ in range(50):
        u0 -= (u0**2 * (1 - u0) - 1 / bm**2) / (2 * u0 - 3 * u0**2)
    def integrand(s):
        return 2 / mp.sqrt(2 - s**2 - u0 * (3 - 3 * s**2 + s**4))
    return 2 * mp.quad(integrand, [0, 1]) - mp.pi

def alpha_16_mp(bval):
    bm = mp.mpf(bval)
    # Solve u0^2 (1 - 2*u0) = 1/b^2 on physical branch u0 in (0, 1/3)
    u0 = mp.mpf(1) / bm
    for _ in range(50):
        u0 -= (u0**2 * (1 - 2 * u0) - 1 / bm**2) / (2 * u0 - 6 * u0**2)
    def integrand(s):
        u = u0 * (1 - s**2)
        return 2 * mp.sqrt(1 - 2 * u) / mp.sqrt(2 - s**2 - 2 * u0 * (3 - 3 * s**2 + s**4))
    return 2 * mp.quad(integrand, [0, 1]) - mp.pi

c2_gr_1000 = (alpha_gr_mp(1000) - mp.mpf(2) / 1000) * 1000**2
c2_16_1000 = (alpha_16_mp(1000) - mp.mpf(2) / 1000) * 1000**2
print(
    f"  b=1000 Rs check: GR c2={float(c2_gr_1000):.6f} (15pi/16={float(15*mp.pi/16):.6f}); "
    f"Eq.(16) c2={float(c2_16_1000):.6f} (2pi={float(2*mp.pi):.6f})"
)

# Finite box weak-field integral symbolically:
# d/dy ( y / (b sqrt(b^2 + y^2)) ) = b / (b^2 + y^2)^(3/2)
yy, Yb, bb = sp.symbols("yy Yb bb", positive=True)
anti = yy / (bb * sp.sqrt(bb**2 + yy**2))
assert sp.simplify(sp.diff(anti, yy) - bb / (bb**2 + yy**2) ** sp.Rational(3, 2)) == 0
box_factor = sp.simplify(anti.subs(yy, Yb) - anti.subs(yy, -Yb))
print(f"  Finite-box weak-field integral: Rs * ({box_factor}) = (2*Rs/b) * Y/sqrt(b^2+Y^2)")

print("  Deflection table (deg), Y_box = 25 Rs:")
for bval in (6, 8, 10, 15, 25, 40, 50):
    aw = mp.degrees(mp.mpf(2) / bval)
    ag = mp.degrees(alpha_gr_mp(bval))
    a16 = mp.degrees(alpha_16_mp(bval))
    abox = aw * 25 / mp.sqrt(bval**2 + 25**2)
    frac = 100 * 25 / mp.sqrt(bval**2 + 25**2)
    print(
        f"    b/Rs={bval:2d}: GR_weak={float(aw):6.3f}, GR_exact={float(ag):6.3f}, "
        f"Eq16_eik={float(a16):6.3f} (diff={float(a16-ag):+6.3f}), Weak_box={float(abox):6.3f} ({float(frac):5.2f}%)"
    )

print("\n== 4. Auxiliary checks (p. 5 resistivity, p. 8 Sun R/Rs, N^3 vs N^4 scaling) ==", flush=True)
rho_lit = F(182, 10) * 10**6
rho_std = F(182, 10) * 10**4
print(f"  Resistivity ratio (18.2 MOhm*m / 18.2 MOhm*cm): {rho_lit / rho_std}")
c_light = 299792458.0
R_sun = 6.957e8
GM_iau2015 = 1.3271244e20
Rs_iau = 2 * GM_iau2015 / c_light**2
Rs_codata = 2 * 6.67430e-11 * 1.98847e30 / c_light**2
print(f"  Sun R/Rs (IAU 2015 GM_sun): {R_sun / Rs_iau:.1f}")
print(f"  Sun R/Rs (CODATA 2018 G * 1.98847e30): {R_sun / Rs_codata:.1f}")
print(f"  Runtime 10 min * (1000/100)^3 = {float(F(10, 60) * 1000):.2f} h (> 80 h)")

print("\n== 5. Rattle/AnTT lap9_step_scaled static contract arithmetic check ==", flush=True)
U32_MAX = 2**32 - 1
def check_contract(u_c, card_sum, diag_sum, p, q):
    assert 0 <= u_c <= 65535 and 0 <= card_sum <= 262140 and 0 <= diag_sum <= 262140
    assert 1 <= q <= 10922 and 0 <= p and 10 * p <= 3 * q
    den = 6 * q
    assert 0 < den <= U32_MAX
    assert 20 * p <= den <= U32_MAX
    w_c = den - 20 * p
    assert 0 <= w_c <= U32_MAX
    s_nb = 4 * card_sum + diag_sum
    assert 0 <= 4 * card_sum <= U32_MAX and 0 <= s_nb <= U32_MAX
    t1 = w_c * u_c
    t2 = p * s_nb
    assert 0 <= t1 <= U32_MAX and 0 <= t2 <= U32_MAX
    assert 0 <= t1 + t2 <= U32_MAX and 0 <= 3 * q <= U32_MAX
    num = t1 + t2 + 3 * q
    assert 0 <= num <= U32_MAX
    res = num // den
    rhs = 6 * q * u_c + p * (4 * card_sum + diag_sum) + 3 * q
    sub = 20 * p * u_c
    assert res * den + sub <= rhs < (res + 1) * den + sub
    return res

assert check_contract(0, 40, 80, 3, 10) == 12
assert check_contract(0, 2, 2, 3, 10) == 1
assert check_contract(65535, 262140, 262140, 3276, 10922) == 65535
max_num_10922 = 6 * 10922 * 65535 + 3 * 10922
max_num_10923 = 6 * 10923 * 65535 + 3 * 10923
assert max_num_10922 == 4294672386 <= U32_MAX < max_num_10923 == 4295065599
assert 6 * 10 == 60
assert 6 * 10 * 0 + 3 * (4 * 40 + 80) + 3 * 10 == 750
assert 12 * 60 + 30 == 750 and 750 + 30 == 13 * 60
print(f"  lap9_step_scaled: hand(0,40,80,3,10)=12, tie(0,2,2,3,10)=1, max_edge=65535")
print(f"  u32 threshold: q=10922 -> {max_num_10922} <= {U32_MAX} < {max_num_10923} (q=10923)")
print(f"  Worst-case p*s_nb at q=10922, p=3276: {3276 * 5 * 262140} <= {U32_MAX}")
print("  AnTT witnesses verified: den 10 = 60, rhs_num = 750, 720 <= 750 < 780.")
print(f"\nALL INDEPENDENT CHECKS PASSED in {time.monotonic() - t0:.2f}s.")
