"""Independent check: periodic collinear cracks (half-length c, period 2b),
energy, single-crack limit, and size scaling of failure stress.
Plane stress per unit thickness; E' = E.  Run: python -I check.py"""
import numpy as np
import sympy as sp
import mpmath as mp

# 1) Symbolic: energy from K for periodic row, K = sigma*sqrt(2b tan(pi c/2b))
s, b, c, E, cc, Gc, lam = sp.symbols('sigma b c E cc G_c lambda', positive=True)
K2 = s**2 * 2*b*sp.tan(sp.pi*cc/(2*b))
# two tips per crack, dW/dc = 2 K^2/E
W = sp.integrate(2*K2/E, (cc, 0, c))
W = sp.simplify(W)
print("W(c) =", W)
Wk = -(8*b**2/sp.pi)*(s**2/E)*sp.log(sp.cos(sp.pi*c/(2*b)))
print("W - [-(8b^2/pi)(s^2/E) log cos(pi c/2b)] =", sp.simplify(W - Wk))
lim = sp.limit(Wk, b, sp.oo)
print("b->oo limit:", lim, " Griffith pi c^2 s^2/E diff:", sp.simplify(lim - sp.pi*c**2*s**2/E))

# 2) Literal review eq.(3) argument pi*b/(2c): sign of cos for b/c in (1,3)
for r in [1.5, 2.0, 2.5, 3.5]:
    print("b/c=%.1f  cos(pi b/2c)=%.6f" % (r, np.cos(np.pi*r/2)))

# 3) Numerical SIE (Gauss-Chebyshev) for periodic row -> F = K/(sigma sqrt(pi c))
def F_sie(c_over_b, N=80):
    i = np.arange(1, N+1); k = np.arange(1, N)
    si = np.cos(np.pi*(2*i-1)/(2*N)); rk = np.cos(np.pi*k/N)
    p = 2.0/c_over_b  # normalized period 2b/c
    u = rk[:, None] - si[None, :]
    A = (np.pi/p)/np.tan(np.pi*u/p)/N
    A = np.vstack([A, np.ones(N)/N]); rhs = np.r_[-np.ones(N-1), 0.0]
    psi = np.linalg.solve(A, rhs)
    coef = np.polynomial.chebyshev.chebfit(si, psi, N-1)
    return abs(np.polynomial.chebyshev.chebval(1.0, coef))

def F_exact(cb):
    return np.sqrt((2/(np.pi*cb))*np.tan(np.pi*cb/2))

print("c/b   F_SIE        F_tan        rel.diff")
for cb in [1e-6, 0.1, 0.3, 0.5, 0.7, 0.9]:
    a, e = F_sie(cb), F_exact(cb)
    print("%.6g  %.10f  %.10f  %.2e" % (cb, a, e, a/e-1))

# 4) Scaling: geometric similarity c->lam c, b->lam b, fixed E, G_c
mp.mp.dps = 30
def sig_f(cv, bv, Ev=1.0, Gcv=1.0):  # G = K^2/E = G_c
    return mp.sqrt(Ev*Gcv/(2*bv*mp.tan(mp.pi*cv/(2*bv))))
def slope(f, lams=(1, 10, 100, 1000)):
    xs = [mp.log(l) for l in lams]; ys = [mp.log(f(l)) for l in lams]
    return [(ys[j+1]-ys[j])/(xs[j+1]-xs[j]) for j in range(len(xs)-1)]
for cb in [0.01, 0.5, 0.9]:
    print("c/b=%g  G=G_c criterion slopes:" % cb,
          [mp.nstr(v, 20) for v in slope(lambda l: sig_f(l*cb, l*1.0))])
# controls: fixed total energy W = A_c (J/m) -> slope -1; fixed stress -> 0
def sig_W(cv, bv, Ev=1.0, Ac=1.0):
    return mp.sqrt(Ac*Ev/(-(8*bv**2/mp.pi)*mp.log(mp.cos(mp.pi*cv/(2*bv)))))
print("control, fixed total energy W=A_c slopes:",
      [mp.nstr(v, 20) for v in slope(lambda l: sig_W(l*0.5, l*1.0))])
print("control, fixed critical stress slopes:",
      [mp.nstr(v, 20) for v in slope(lambda l: mp.mpf(3))])
# 5) Recompute tabulated values (r = c/d, d = 2b, so c/b = 2r)
print("energy ratio W/(pi c^2 s^2/E), c=1:")
for bv in [2, 10, 100, 1000]:
    R = -(8*bv**2/mp.pi)*mp.log(mp.cos(mp.pi/(2*bv)))/mp.pi
    print("  b=%d ratio=%s  with c^2 prefactor=%s" % (bv, mp.nstr(R, 7), mp.nstr(R/bv**2, 7)))
print("r=c/d  F_tan  F_eq6  rel  F_eq8")
for r in [0.05, 0.1, 0.2, 0.3, 0.4, 0.45]:
    Ft = F_exact(2*r); F6 = 1/(1-np.pi**2/6*r*r); F8 = 1/(1+np.pi**2/2*r*r)
    print("  %.2f %.4f %.4f %+.2f%% %.4f" % (r, Ft, F6, (F6/Ft-1)*100, F8))
KIc = 1.0
for l in [1, 2, 4, 10]:
    cv = 0.005*l; sf = KIc/(F_exact(0.5)*np.sqrt(np.pi*cv))
    print("  lam=%d F=%.4f sigma_f=%.5f MPa sigma_f*sqrt(lam)=%.5f" % (l, F_exact(0.5), sf, sf*np.sqrt(l)))
for dv in [0.040, 0.020, 0.0125]:
    Fv = F_exact(2*0.005/dv)
    print("  c=5mm d=%.1fmm F=%.4f sigma_f=%.3f MPa" % (dv*1e3, Fv, KIc/(Fv*np.sqrt(np.pi*0.005))))
# symbolic exponent
sf = sp.sqrt(E*Gc/(2*b*sp.tan(sp.pi*c/(2*b))))
print("sigma_f(lam c, lam b)/sigma_f(c,b) =",
      sp.simplify(sf.subs({c: lam*c, b: lam*b}, simultaneous=True)/sf))
