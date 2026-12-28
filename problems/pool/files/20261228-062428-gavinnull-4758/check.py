# Independent check of Moffat (2025), Axioms 14(6):440, Eqs. (64)-(67), (76)-(82)
# at R_r = r_s = 2GM, xi > 0 (beta ~ 1, |a| ratio ~ 1 as in Eqs. (81)-(82)).
# Units: c = 1 with G kept (paper, end of Sec. 1), so GM and xi are lengths.
# Requires sympy and mpmath. Run: python -I check.py
import sympy as sp
import mpmath as mp

GM, xi, Rr = sp.symbols('GM xi R_r', positive=True)
rs = 2*GM
alpha = 1 - 2*GM/(Rr + sp.I*xi)                       # Eq. (64)
ar = sp.simplify(sp.re(sp.expand_complex(alpha)))
ai = sp.simplify(sp.im(sp.expand_complex(alpha)))
print('alpha_r (general)  =', ar, ' | Eq.(66) diff:', sp.simplify(ar - (1 - 2*GM*Rr/(Rr**2 + xi**2))))
print('alpha_i (general)  =', ai, ' | Eq.(67) diff:', sp.simplify(ai - 2*GM*xi/(Rr**2 + xi**2)))
ar_h = sp.simplify(ar.subs(Rr, rs)); ai_h = sp.simplify(ai.subs(Rr, rs))
print('at R_r=2GM: alpha_r =', ar_h, '(Eq.(79) states 0)')
print('at R_r=2GM: alpha_i =', ai_h)
absal = sp.simplify(sp.sqrt(ar_h**2 + ai_h**2))
print('|alpha| =', absal, ' | Eq.(79) final diff:', sp.simplify(absal - xi/sp.sqrt(4*GM**2 + xi**2)))
print('|alpha| if alpha_r=0 taken literally =', ai_h)
z = absal**sp.Rational(-1, 2) - 1
print('(1+z)^4 - (1+(rs/xi)^2) =', sp.simplify((1 + z)**4 - (1 + (rs/xi)**2)))
print('(1+z) - ((4GM^2+xi^2)/xi^2)^(1/4) =', sp.simplify((1 + z) - ((4*GM**2 + xi**2)/xi**2)**sp.Rational(1, 4)))

mp.mp.dps = 30
def cases(GMv, xiv):
    rsv = 2*GMv
    al = 1 - 2*GMv/(mp.mpc(rsv, xiv))
    zs = abs(al)**-0.5 - 1                                   # real scalar
    ztot = mp.sqrt(al)**-1 - 1                               # Eq.(76), principal branch, a-ratio=1, beta=1
    z80 = mp.sqrt((4*GMv**2 + xiv**2)/xiv**2) - 1            # Eq.(80) literal last form
    z82 = mp.sqrt((4*GMv**2 + xiv**2)/xiv) - 1               # Eq.(82) literal
    return al, zs, ztot, z80, z82

print('\nNumeric cases (GM, xi in a chosen length unit):')
for GMv, xiv in [(0.5, 0.1), (0.5, 0.01), (0.5, 1.0), (0.5, 10.0), (1.0, 0.2), (1000.0, 200.0)]:
    al, zs, ztot, z80, z82 = cases(mp.mpf(GMv), mp.mpf(xiv))
    rsv = 2*GMv
    print(f'GM={GMv:g} xi={xiv:g} r_s/xi={rsv/xiv:g}: alpha={mp.nstr(al,10)} |alpha|={mp.nstr(abs(al),10)}')
    print(f'   z_scalar={mp.nstr(zs,12)} (1+z)^4={mp.nstr((1+zs)**4,15)} 1+(rs/xi)^2={mp.nstr(1+(mp.mpf(rsv)/xiv)**2,15)}')
    print(f'   |z_tot| complex={mp.nstr(abs(ztot),12)}  z_tot={mp.nstr(ztot,10)}  Eq80 literal={mp.nstr(z80,10)}  Eq82 literal={mp.nstr(z82,10)}')

# triangle inequality: |W-1| >= |W|-1, equality iff W real >= 1; at the horizon arg(alpha) = atan(r_s/xi) != 0
for x in [mp.mpf('0.01'), mp.mpf('0.1'), mp.mpf(1), mp.mpf(10)]:
    al = 1 - 1/mp.mpc(1, x)   # r_s = 1, xi = x
    print(f'xi/r_s={mp.nstr(x,3)}: arg(alpha)={mp.nstr(mp.arg(al),8)} atan(r_s/xi)={mp.nstr(mp.atan(1/x),8)}  |z_tot|-z_scalar={mp.nstr(abs(mp.sqrt(al)**-1-1)-(abs(al)**-0.5-1),8)}')

# Unit-change test with physical values: M = 10 Msun, xi = 1e-3 r_s, lengths in m, km, cm
c = mp.mpf(299792458); GMsun = mp.mpf('1.32712440018e20')
rs_m = 2*10*GMsun/c**2
print('\nM=10 Msun r_s =', mp.nstr(rs_m, 8), 'm')
for name, s in [('m', 1), ('km', mp.mpf('1e-3')), ('cm', 100)]:
    a = rs_m*s; x = a*mp.mpf('1e-3')
    print(f'  unit={name}: scalar={mp.nstr(((a*a+x*x)/(x*x))**0.25-1,8)} Eq80={mp.nstr(mp.sqrt((a*a+x*x)/(x*x))-1,8)} Eq82={mp.nstr(mp.sqrt((a*a+x*x)/x)-1,8)}')
print('  r_s(1 Msun) =', mp.nstr(2*GMsun/c**2, 8), 'm;  pi*GM/c^3 (10 Msun) =', mp.nstr(mp.pi*10*GMsun/c**3, 8), 's')
print('  integer examples: 2953^2+1 =', 2953**2+1, ' z =', mp.nstr(mp.mpf(2953**2+1)**0.25-1, 8),
      ';  2*65535^2 =', 2*65535**2, '; u32 max', 2**32-1)

# Side items of the record (Sec. 2): Eq.(4) derivative, R(2GM), Eq.(13) vs standard Kruskal F
a = mp.mpf(1)  # 2GM = 1
R4 = lambda z: z*mp.sqrt(1-a/z) + a*mp.log((mp.sqrt(z)+mp.sqrt(z-a))/mp.sqrt(a))
print('\nEq.(4): max |dR/dzeta - 1/sqrt(f)| over test points =',
      mp.nstr(max(abs(mp.diff(R4, z) - 1/mp.sqrt(1-a/z)) for z in [mp.mpc(3,.5), mp.mpc(.4,.7), mp.mpc(-2,1.5), mp.mpc(10,.01)]), 5))
print('Eq.(4): R(2GM) =', R4(mp.mpc(1, 0)), '; log-term at zeta=2GM =', mp.log((mp.sqrt(1)+0)/1))
print('Eq.(4): R(1e-12 i) =', mp.nstr(R4(mp.mpc(0, mp.mpf('1e-12'))), 10), '; i*pi*GM =', mp.nstr(mp.pi*a/2, 10), 'i')
GMv = mp.mpf('0.5'); kap = 1/(4*GMv)
for r in [mp.mpf('1.5'), mp.mpf(3)]:
    f = 1 - 2*GMv/r
    rstar = r + 2*GMv*mp.log(abs(r/(2*GMv) - 1))
    Fdef = f/(kap**2*mp.exp(2*kap*rstar))         # from -f du dv = -F dU dV with U=-e^{-k u}, V=e^{k v}
    Fstd = 32*GMv**3/r*mp.exp(-r/(2*GMv))
    F13 = 4/kap**2*f*mp.exp(-r/(2*GMv))
    print(f'Eq.(13) r={mp.nstr(r,3)} (2GM=1): F_def={mp.nstr(Fdef,8)} F_std={mp.nstr(Fstd,8)} F_Eq13={mp.nstr(F13,8)}')

# negative control: purely real alpha in (0,1) -> |z_tot| equals scalar
al = mp.mpf('0.25'); print('\nneg. control real alpha=0.25: scalar', abs(al)**-0.5-1, ' |z_tot|', abs(mp.sqrt(al)**-1-1))
# dimension check: same physics (r_s/xi = 10) in two length units
print('unit test r_s/xi=10: Eq82 literal with GM=0.5,xi=0.1 ->', mp.nstr(cases(mp.mpf(0.5), mp.mpf(0.1))[4], 8),
      '; with GM=1000,xi=200 ->', mp.nstr(cases(mp.mpf(1000), mp.mpf(200))[4], 8),
      '; scalar ->', mp.nstr(cases(mp.mpf(0.5), mp.mpf(0.1))[1], 10), mp.nstr(cases(mp.mpf(1000), mp.mpf(200))[1], 10))
