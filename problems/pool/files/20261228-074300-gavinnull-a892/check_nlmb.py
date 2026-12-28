"""Independent checks of Eq.(2), (3), (19) of Shi, Liu, Sun, Mathematics 2026, 14(21), 4081.
Notation: f~ means f evaluated at (-t,-x) with the same real spectral parameter, no conjugation.
"""
import numpy as np
import sympy as sp

t, x = sp.symbols('t x', real=True)
u = sp.Function('u')
mu = sp.Function('mu')
eta = sp.Function('eta')

# ---- C1: RHS of the eta equation in (2) is even under (t,x)->(-t,-x)
def R(tt, xx):
    return -sp.Rational(1, 2) * (u(-tt, -xx) * mu(tt, xx) + u(tt, xx) * mu(-tt, -xx))

c1 = sp.simplify(R(-t, -x) - R(t, x))
print('C1  R(-t,-x)-R(t,x) =', c1)

# ---- C2: d/dt[eta(t,x)+eta(-t,-x)] using eta_t = R
# chain rule: d/dt eta(-t,-x) = -(eta_t)(-t,-x) = -R(-t,-x)
dE = R(t, x) - R(-t, -x)
print('C2  d/dt[eta+eta~] = R - R~ =', sp.simplify(dE))
# control without decay: u=mu=0, eta=const c solves (2) but is even and not odd
cc = sp.Symbol('c', nonzero=True)
print('C2  control u=mu=0, eta=c: residuals', [0 - 0, 0 + 0 - cc * 0, sp.diff(cc, t) - R(t, x).subs({u(-t, -x): 0, u(t, x): 0})],
      '; eta+eta~ =', 2 * cc)

# ---- C3: eta==0 => mu_t + 2 i lam mu = 0 => |mu(t)| constant for real lam
lam = sp.Symbol('lambda', real=True)
c = sp.Symbol('c')
mu1 = sp.Function('mu1')  # mu at fixed x, as a function of t
muSol = sp.dsolve(sp.Eq(sp.diff(mu1(t), t) + 2 * sp.I * lam * mu1(t), 0), mu1(t))
print('C3  mu with eta=0:', muSol, '; |mu|^2 =', sp.simplify(sp.Abs(sp.exp(-2 * sp.I * lam * t)) ** 2))

# ---- C5: zero curvature of Lax pair (3) with point mass m(s)=w*delta(s-s0)
U0, Ut, m0, mt, e0, et, Om, w, s0, L = sp.symbols('u0 ut0 mu0 mut0 eta0 etat0 Omega w s0 lambda_')
I = sp.I
s3 = sp.Matrix([[1, 0], [0, -1]])
Q = sp.Matrix([[0, -U0], [Ut, 0]])
F = sp.Matrix([[e0, m0], [mt, -e0]])
G = w * F / (4 * (s0 - L))
Umat = -I * L * s3 + Q / 2
Vmat = I * L * s3 - Q / 2 - I * G
# time derivatives implied by system (2) at the point mass s0, and by chain rule for ~ quantities
eta_t = -sp.Rational(1, 2) * (Ut * m0 + U0 * mt)
mu_t = -2 * I * s0 * m0 + e0 * U0
mut_t = -(-2 * I * s0 * mt + et * Ut)          # d/dt mu(-t,-x) = -(mu_t)(-t,-x)
Ft = sp.Matrix([[eta_t, mu_t], [mut_t, -eta_t]])
# (Q_t + Q_x) entries: (1,2) = -(u_t+u_x) = -Omega w mu0 ; (2,1) = u~_t+u~_x = -Omega w mu~
QtQx = sp.Matrix([[0, -Om * w * m0], [-Om * w * mt, 0]])
Z = QtQx / 2 + I * w * Ft / (4 * (s0 - L)) + (Umat * Vmat - Vmat * Umat)
Z = Z.applyfunc(lambda e: sp.factor(sp.simplify(e)))
print('C5  zero-curvature residual Z11, Z22 =', Z[0, 0], Z[1, 1])
# what the residual requires
print('C5  (2,1) entry numerator:', sp.factor(sp.numer(sp.together(Z[1, 0]))))
print('C5  (1,2) entry numerator:', sp.factor(sp.numer(sp.together(Z[0, 1]))))
print('C5  with Omega=0          :', [sp.factor(sp.simplify(Z[i, j].subs(Om, 0))) for i, j in [(0, 1), (1, 0)]])
print('C5  with Omega=1, et=-e0  :', [sp.factor(sp.simplify(Z[i, j].subs({Om: 1, et: -e0}))) for i, j in [(0, 1), (1, 0)]])
print('C5  with Omega=1, et=-e0, w=0:', [sp.simplify(Z[i, j].subs({Om: 1, et: -e0, w: 0})) for i, j in [(0, 1), (1, 0)]])
print('C5  with Omega=1, et=-e0, mu0=mu0~=0:', [sp.simplify(Z[i, j].subs({Om: 1, et: -e0, m0: 0, mt: 0})) for i, j in [(0, 1), (1, 0)]])

# ---- C6: conditional Bloch invariant eta^2 + mu mu~
inv_t = 2 * e0 * eta_t + mu_t * mt + m0 * mut_t
print('C6  d/dt(eta^2+mu mu~) =', sp.factor(sp.expand(inv_t)))

# ---- C4: one-soliton (19), s = t - x
def u19(s, m1, mh1, n1, nh1, a1, ah1):
    num = -ah1 * (m1 - mh1 + 1j * (n1 - nh1)) * np.exp(2 * (-1j * m1 - 1j * mh1 + n1 + nh1) * s)
    den = a1 * ah1 * np.exp(2 * (nh1 - 1j * mh1) * s) + np.exp(2 * (n1 - 1j * m1) * s)
    return num / den, den

ss = sp.Symbol('s', real=True)
p = dict(m1=1.5, mh1=1.4, n1=1.1, nh1=-2.0)
# symbolic: u(t,x)=f(t-x) => u_t+u_x = 0 identically
f = sp.Function('f')
print('C4  u_t+u_x for u=f(t-x):', sp.simplify(sp.diff(f(t - x), t) + sp.diff(f(t - x), x)))
s = np.linspace(-15, 15, 300001)
for a1, ah1 in [(1, 1), (-1, -1), (1, -1), (-1, 1)]:
    uu, den = u19(s, a1=a1, ah1=ah1, **p)
    print('C4  a1=%2d ah1=%2d  min|den|=%.3e  max|u|=%.6g  |u(-15)|=%.2e |u(15)|=%.2e' % (
        a1, ah1, np.abs(den).min(), np.abs(uu).max(), abs(uu[0]), abs(uu[-1])))
# exact denominator at s=0 for a1*ah1=-1
uu0, den0 = u19(np.array([0.0]), a1=1, ah1=-1, **p)
print('C4  a1*ah1=-1: den(0)=', den0[0])
# random parameter scan: a1*ah1=1 never singular, a1*ah1=-1 always zero at s=0
rng = np.random.default_rng(1)
mind = []
for _ in range(2000):
    m1, mh1 = rng.uniform(-3, 3, 2)
    n1 = rng.uniform(0.05, 3); nh1 = -rng.uniform(0.05, 3)
    _, den = u19(np.linspace(-10, 10, 20001), m1, mh1, n1, nh1, 1, 1)
    mind.append(np.min(np.abs(den) / np.maximum(np.exp(2 * n1 * np.linspace(-10, 10, 20001)), np.exp(2 * nh1 * np.linspace(-10, 10, 20001)))))
print('C4  scan a1*ah1=1: min normalised |den| over 2000 random params =', min(mind))
uu, _ = u19(s, a1=1, ah1=1, **p)
k = np.argmax(np.abs(uu))
print('C4  Fig.1 params: peak |u| = %.8f at t-x = %.4f ; |u(0)| = %.6f (paper text: 1.67)' % (abs(uu[k]), s[k], abs(u19(np.array([0.0]), a1=1, ah1=1, **p)[0][0])))
# closed form |u|^2 = |c|^2 exp(4(n1+nh1)s) / (2 exp(2(n1+nh1)s) (cosh(2(n1-nh1)s) + cos(2(m1-mh1)s)))
cf = (0.1 ** 2 + 3.1 ** 2) / 2 * np.exp(-1.8 * s) / (np.cosh(6.2 * s) + np.cos(0.2 * s))
print('C4  max rel. diff |u|^2 vs 4.81 exp(-1.8s)/(cosh 6.2s + cos 0.2s) on |s|<=5:',
      np.max(np.abs(np.abs(uu) ** 2 - cf)[np.abs(s) <= 5] / cf[np.abs(s) <= 5]))

# ---- non-decaying single-mode case (Omega=0, u=1, lambda=0): mu=c cos t, eta=-c sin t
cs = sp.Symbol('c')
muS = cs * sp.cos(t); etaS = -cs * sp.sin(t)
print('S2  residuals mu-eq, eta-eq:', sp.simplify(sp.diff(muS, t) - etaS * 1),
      sp.simplify(sp.diff(etaS, t) + sp.Rational(1, 2) * (1 * muS + 1 * muS.subs(t, -t))),
      '; eta+eta~ =', sp.simplify(etaS + etaS.subs(t, -t)), '; eta^2+mu mu~ =', sp.simplify(etaS ** 2 + muS * muS.subs(t, -t)))

# ---- algebraic identities used in the record's uncompiled drafts
a, b, mm_, n, Ls, uu_, ub, nu_, et_ = sp.symbols('a b m n L u ub nu eta')
print('D1 ', sp.expand(b * mm_ + a * n - (a * n + b * mm_)) == 0)
print('D2 ', sp.expand(2 * et_ * (ub * mm_ + uu_ * nu_) - 2 * ((uu_ * et_ - 2 * Ls * mm_) * nu_ + mm_ * (2 * Ls * nu_ + ub * et_))) == 0)
