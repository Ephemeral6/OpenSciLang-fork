"""Independent check of legacy-699c1130c17f (Li et al. 2022 HESS 26:3691, Eqs. 1-4).
Self-written; FAO-56 (Allen et al. 1998) Eqs. 6, 8, 11, 13 for Delta, gamma, e0(T)."""
import sympy as sp, itertools, random, math
import mpmath as mpm
mpm.mp.dps = 200

T, R, u, V, g, RH = sp.symbols('T R u V gamma RH', real=True)
e0 = 0.6108*sp.exp(17.27*T/(T + 237.3))                 # FAO-56 Eq. 11
Delta = 4098*e0/(T + 237.3)**2                            # FAO-56 Eq. 13
den = Delta + g*(1 + 0.34*u)
rad = 0.408*Delta*R/den
aero = g*900/(T + 273)*u*V/den
pet_direct = rad + aero                       # annual Rn put straight into Eq. (2)
pet_annualised = 365*(0.408*Delta*(R/365)/den + aero)    # daily Eq. 6 x 365 days, constant weather
gam0 = 0.665e-3*101.3                          # FAO-56 Eq. 8 at sea-level pressure
base = {T: 25, R: 3000, u: 3, V: 2}

def ev(expr, gam=gam0, **kw):
    s = dict(base); s[g] = gam
    s.update({ {'T':T,'R':R,'u':u,'V':V}[k]: v for k, v in kw.items()})
    return float(expr.subs(s))

out = []
P = out.append
P("== CE1: Eq. (2) with annual fluxes ==")
P(f"gamma (FAO-56 Eq. 8, P=101.3 kPa) = {gam0:.6f} kPa/degC ; Delta(25 C) = {float(Delta.subs(T,25)):.6f}")
for gam in (gam0, 0.0665, 0.066, 0.067):
    d, a = ev(pet_direct, gam), ev(pet_annualised, gam)
    P(f"gamma={gam:.6f}: direct={d:.4f} mm/yr  annualised={a:.4f} mm/yr  "
      f"rad={ev(rad,gam):.4f}  aero(direct)={ev(aero,gam):.4f}  aero ratio={ev(pet_annualised-rad,gam)/ev(aero,gam):.6f}")
# which gamma reproduces the record's 718.71 / 2076.65 ?
for target, expr in ((718.71, pet_direct), (2076.65, pet_annualised)):
    f = sp.lambdify(g, expr.subs(base) - target)
    lo, hi = 0.05, 0.08
    for _ in range(80):
        mid = (lo + hi)/2
        lo, hi = (mid, hi) if f(lo)*f(mid) > 0 else (lo, mid)
    P(f"gamma reproducing {target}: {lo:.6f}  (pressure {lo/0.665e-3:.2f} kPa)")

P("\n== CE1: temperature derivatives (VPD fixed) ==")
for gam in (gam0, 0.0665):
    for name, expr in (("direct", pet_direct), ("annualised", pet_annualised)):
        an = float(sp.diff(expr, T).subs({**base, g: gam}))
        h = 1e-4
        fd = (ev(expr, gam, T=25 + h) - ev(expr, gam, T=25 - h))/(2*h)
        P(f"gamma={gam:.6f} {name:10s}: dPET/dT1 analytic={an:+.4f}  central diff={fd:+.4f} mm/yr/degC")
P("== CE1: fixed relative humidity (RH from T=25 C, VPD=2 kPa) ==")
es25 = float(e0.subs(T, 25)); rh = (es25 - 2)/es25
P(f"e0(25)={es25:.6f} kPa, RH={rh:.6f}")
for gam in (gam0, 0.0665):
    for name, expr in (("direct", pet_direct), ("annualised", pet_annualised)):
        e_rh = expr.subs(V, e0*(1 - rh))
        an = float(sp.diff(e_rh, T).subs({T: 25, R: 3000, u: 3, g: gam}))
        P(f"gamma={gam:.6f} {name:10s}: dPET/dT (fixed RH) = {an:+.4f} mm/yr/degC")
# positive control: FAO-56 Chapter 4, Example 18 (Uccle, 6 July): Rn-G=13.28 MJ m-2 d-1, Tmean=16.9, u2=2.078,
# es-ea=0.589, gamma=0.0666 -> printed ET0 = 3.88 mm/day (Delta printed 0.122)
ex = {T: 16.9, R: 13.28, u: 2.078, V: 0.589, g: 0.0666}
P(f"FAO-56 Example 18 positive control: Delta={float(Delta.subs(T,16.9)):.4f} (printed 0.122), "
  f"rad={float(rad.subs(ex)):.3f} (printed 2.81), aero={float(aero.subs(ex)):.3f} (printed 1.07), "
  f"ET0={float(pet_direct.subs(ex)):.3f} mm/day (printed 3.88)")

P("\n== CE2: Fu equation (1) ==")
def fu(P_, PET, w, inject=False):
    P_, PET, w = mpm.mpf(P_), mpm.mpf(PET), mpm.mpf(w)
    x = PET/P_
    return P_*(1 + x - (1 + x**w)**(w if inject else 1/w))
for w in (1, 0.5, -1):
    P(f"P=PET=1000, omega={w}: ET={mpm.nstr(fu(1000,1000,w),12)}")
import mpmath as mpm
mpm.mp.dps = 200
def scan(inject=False):
    res = {}
    xs = [mpm.mpf(10)**(mpm.mpf(k)/10) for k in range(-30, 31)]
    for w in [-5, -1, -0.3, 0.2, 0.5, 0.9, 1.0, 1.0001, 1.1, 1.5, 2.6, 5, 20]:
        ok = all(0 < fu(1, x, w, inject) < min(1, x) for x in xs)
        res[w] = ok
    return res
r = scan(); P("0<ET<min(P,PET) on x in [1e-3,1e3]: " + ", ".join(f"w={k}:{'Y' if v else 'n'}" for k, v in r.items()))
ri = scan(True); P("[inject exponent w instead of 1/w] : " + ", ".join(f"w={k}:{'Y' if v else 'n'}" for k, v in ri.items()))

P("\n== CE3: Eq. (4) contributions ==")
n = 5
E = sp.symbols('E1:6'); Ectl = sp.symbols('Ectl')
def C(i, Es, nn=n, inject=False):
    m = (nn - 1) if inject else (nn - 2)
    return (sum(Es[k] for k in range(nn) if k != i) - m*Es[i])/(nn - 1)
for k in range(n):
    Es = list(E); Es[k] = Ectl
    lhs = C(k, Es); rhs = sum(C(i, Es) for i in range(n)) - Ectl
    lhs_b = C(k, Es, inject=True); rhs_b = sum(C(i, Es, inject=True) for i in range(n)) - Ectl
    P(f"k={k+1}: simplify(C_k - (sum C - E_CTL)) = {sp.simplify(lhs - rhs)} ; injected (n-1): {sp.simplify(lhs_b - rhs_b)}")
random.seed(7)
vals = [round(random.uniform(-3, 3), 3) for _ in range(4)]; ectl = 1.234
Es = vals[:2] + [ectl] + vals[2:]
Cs = [float(C(i, Es)) for i in range(n)]
P(f"numeric example (factor 3 constant, E_sim_3=E_CTL={ectl}, others {vals}): C={['%.4f'%c for c in Cs]}, "
  f"C_3={Cs[2]:.4f}, sum C - E_CTL = {sum(Cs)-ectl:.4f}")
P(f"sum_i C_i = sum_i E_sim_i/(n-1) check: {sum(Cs):.6f} vs {sum(Es)/(n-1):.6f}")
print("\n".join(out))
