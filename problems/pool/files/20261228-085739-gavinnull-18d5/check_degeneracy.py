# Independent check of Biesiada & Harikumar, Universe 7 (2021) 502, eqs. (3)-(6), (21), (22).
# Requires sympy and mpmath. Run: python check_degeneracy.py
import sympy as sp
import mpmath as mp

y = sp.symbols('y', positive=True)
s = sp.sqrt(y**2 + 4)

# 1. Point lens: eq. (4) images, eq. (5) magnifications, r = |mu+/mu-|
xp, xm = (y + s) / 2, (y - s) / 2
mu = lambda x: 1 / (1 - x**-4)
r = sp.simplify(-mu(xp) / mu(xm))          # mu- < 0, so |mu+/mu-| = -mu+/mu-
print("1. r(y) - ((s+y)/(s-y))^2 =", sp.simplify(sp.radsimp(r - ((s + y) / (s - y))**2)))
q = (s + y) / (s - y)                       # sqrt(r)
print("   (r-1)/sqrt(r) - y*s =", sp.simplify(sp.radsimp(q - 1 / q - y * s)))

# 2. Distances cancel in eq. (3) for a point lens: psi(theta) = thetaE^2 ln|theta|,
#    thetaE^2 = 4GM/c^2 * Dls/(Dl Ds)  (eq. 1)
G, M, c, zl, Dl, Ds, Dls, x = sp.symbols('G M c z_l D_l D_s D_ls x', positive=True)
thE2 = 4 * G * M / c**2 * Dls / (Dl * Ds)
T = lambda xx: (1 + zl) / c * Dl * Ds / Dls * thE2 * ((xx - y)**2 / 2 - sp.log(sp.Abs(xx)))
dt = sp.simplify(T(xm) - T(xp))
F6 = y * s / 2 + sp.log((s + y) / (s - y))
eq6 = 4 * G * M * (1 + zl) / c**3 * F6
vals = {G: 1, M: 1, c: 1, zl: sp.Rational(13, 10)}
print("2. distances present in T(x-)-T(x+):", any(d in dt.free_symbols for d in (Dl, Ds, Dls)),
      "; max |[T(x-)-T(x+)] - eq.(6)| over y in {0.1,0.5,1.5,3,10} (40 digits):",
      max(abs(sp.N((dt - eq6).subs(vals).subs(y, yv), 40)) for yv in (sp.Rational(1, 10), sp.Rational(1, 2), sp.Rational(3, 2), 3, 10)))

# 3. eq. (6) rewritten in r gives eq. (22): Delta t = (2 G M(1+z)/c^3) [(r-1)/sqrt(r) + ln r]
rr = q**2
eq22_dt = 2 * G * M * (1 + zl) / c**3 * ((rr - 1) / sp.sqrt(rr) + sp.log(rr))
print("3. max |eq.(6) - eq.(22) form| over y in {0.1,0.5,1.5,3,10} (40 digits):",
      max(abs(sp.N((eq6 - eq22_dt).subs(vals).subs(y, yv), 40)) for yv in (sp.Rational(1, 10), sp.Rational(1, 2), sp.Rational(3, 2), 3, 10)))

# 4. r(y) strictly increasing, r(0)=1, r->inf  => r determines y uniquely
print("4. dr/dy =", sp.factor(sp.simplify(sp.diff(((s + y) / (s - y))**2, y))),
      "; r(0) =", sp.limit(((s + y) / (s - y))**2, y, 0), "; r(inf) =", sp.limit(((s + y) / (s - y))**2, y, sp.oo))

# 5. exact case y = 3/2
y0 = sp.Rational(3, 2)
print("5. y=3/2: x+ =", xp.subs(y, y0), " x- =", xm.subs(y, y0), " mu+ =", sp.nsimplify(mu(xp).subs(y, y0)),
      " mu- =", sp.nsimplify(mu(xm).subs(y, y0)), " r =", sp.nsimplify(r.subs(y, y0)))
print("   F6(3/2) =", sp.nsimplify(F6.subs(y, y0)), "; bracket22(16)/2 =", sp.Rational(15, 8) + sp.log(16) / 2)

# 6. numeric degeneracy: (M_l, z_l) pairs with equal M_l(1+z_l) give identical (Delta t, r)
mp.mp.dps = 30
Tsun = mp.mpf('1.32712440018e20') / mp.mpf(299792458)**3   # G Msun / c^3 [s]
def obs(Ml, zl_, yy):
    S = mp.sqrt(yy**2 + 4)
    dtv = 4 * Tsun * Ml * (1 + zl_) * (yy * S / 2 + mp.log((S + yy) / (S - yy)))
    return dtv, ((S + yy) / (S - yy))**2
def invert(dtv, rv):
    return dtv / (2 * Tsun) / ((rv - 1) / mp.sqrt(rv) + mp.log(rv))   # eq. (22), in Msun
print("6. G Msun/c^3 =", mp.nstr(Tsun, 10), "s")
for Ml, z in [(1e6, 1), (2e6, 0), (5e5, 3), (4e5, 4)]:
    d, rv = obs(mp.mpf(Ml), mp.mpf(z), mp.mpf('0.3'))
    print("   M_l=%.1e z_l=%g: dt=%s s r=%s  -> eq.(22) M_l(1+z_l)=%s" % (Ml, z, mp.nstr(d, 15), mp.nstr(rv, 15), mp.nstr(invert(d, rv), 15)))

# 7. negative controls
d, rv = obs(mp.mpf(1e6), mp.mpf(1), mp.mpf('0.3'))
print("7. control: (r-1)/r instead of (r-1)/sqrt(r) ->", mp.nstr(d / (2 * Tsun) / ((rv - 1) / rv + mp.log(rv)), 10), "(should be 2e6)")
print("   control: signed r = mu+/mu- = -r -> sqrt(r) =", mp.sqrt(-rv), "(complex; eq. 22 needs |mu+/mu-|)")
print("   control: (1+z_s), z_s=2, instead of (1+z_l) -> ", mp.nstr(invert(d, rv) / 3, 10), "Msun for M_l (true 1e6)")

# 8. eq. (21): chirp law d(omega)/dt = (192/5) Mc^{5/3} (omega/2)^{11/3}, geometric units (Mc in seconds)
w, Mc, D = sp.symbols('omega M_c Delta_t', positive=True)
dwdt = sp.Rational(192, 5) * Mc**sp.Rational(5, 3) * (w / 2)**sp.Rational(11, 3)
wb = sp.simplify(dwdt * D / 2)                      # omega_b = (omega1 - omega2)/2 ~ (1/2) (d omega/dt) Delta t
print("8. omega_b to first order =", wb, "; equals (96/5)(w/2)^(11/3) Mc^(5/3) Dt:",
      sp.simplify(wb - sp.Rational(96, 5) * (w / 2)**sp.Rational(11, 3) * Mc**sp.Rational(5, 3) * D) == 0)
# exponent of seconds: [omega]=s^-1, [Mc]=s, [Dt]=s
for p in (1, sp.Rational(5, 3)):
    print("   seconds exponent of (w/2)^(11/3) Mc^%s Dt = %s (need -1)" % (p, -sp.Rational(11, 3) + p + 1))
# frame: observed omega_o = omega_s/(1+z_s), t_o = t_s (1+z_s)
z = sp.symbols('z_s', positive=True)
wo = sp.symbols('omega_o', positive=True)
lhs = dwdt.subs(w, wo * (1 + z)) / (1 + z)**2          # d omega_o / d t_o
print("   d(omega_o)/d(t_o) / [(192/5)(Mc(1+z))^(5/3)(omega_o/2)^(11/3)] =",
      sp.simplify(lhs / (sp.Rational(192, 5) * (Mc * (1 + z))**sp.Rational(5, 3) * (wo / 2)**sp.Rational(11, 3))))

# 9. recompute specific numbers quoted in the record under review (independent code)
d16 = 4 * Tsun * mp.mpf(2e6) * (mp.mpf(15) / 8 + mp.log(4))
print("9. M_z=2e6 Msun, y=3/2: dt =", mp.nstr(d16, 17), "s")
F1 = mp.mpf('2.1') / (4 * Tsun * mp.mpf(2e6))
yf = mp.findroot(lambda t: t * mp.sqrt(t**2 + 4) / 2 + mp.log((mp.sqrt(t**2 + 4) + t) / (mp.sqrt(t**2 + 4) - t)) - F1, mp.mpf('0.03'))
Sf = mp.sqrt(yf**2 + 4)
rf = ((Sf + yf) / (Sf - yf))**2
print("   Fig.1 (M_l=1e6, z_l=1, dt=2.1 s): y =", mp.nstr(yf, 12), " r =", mp.nstr(rf, 12), " r^(1/4)-r^(-1/4) =", mp.nstr(rf**0.25 - rf**-0.25, 12))
Mc_src = (mp.mpf(30) * 20)**mp.mpf('0.6') / mp.mpf(50)**mp.mpf('0.2')
Mt = Mc_src * 3 * Tsun                                # (1+z_s) Mc in seconds, z_s = 2
print("   chirp mass (30,20) =", mp.nstr(Mc_src, 12), "Msun; printed/derived omega_b = Mt^(-2/3) =", mp.nstr(Mt**(-mp.mpf(2) / 3), 10),
      "; (1+z_s)^(5/3) =", mp.nstr(mp.mpf(3)**(mp.mpf(5) / 3), 10))
