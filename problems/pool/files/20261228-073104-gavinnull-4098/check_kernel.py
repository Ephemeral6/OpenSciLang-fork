# Independent check of the N=1 discrete-time heat kernel (Abadias & Alvarez 2022, eqs. (5),(6),(12)-(14), Prop. 1)
# and of a bounded-grid implicit-Euler mass budget. Exact arithmetic (sympy / Fraction).
import sympy as sp
from fractions import Fraction as F

x, t, h, xi = sp.symbols('x t h xi', positive=True)
s = sp.symbols('s', positive=True)

def G_from_5(n):
    # eq. (5) for N=1, x>0: (1/(h^n Gamma(n))) int_0^oo e^{-t/h} t^{n-1} (4 pi t)^{-1/2} e^{-x^2/(4t)} dt
    I = sp.integrate(sp.exp(-t/h) * t**(n-1) * (4*sp.pi*t)**sp.Rational(-1, 2) * sp.exp(-x**2/(4*t)), (t, 0, sp.oo), conds='none')
    return sp.simplify(I / (h**n * sp.gamma(n)))

def G_from_6(n):
    nu = sp.Rational(2*n - 1, 2)
    return 2/(sp.gamma(n)*sp.sqrt(4*sp.pi*h)) * (x/(2*sp.sqrt(h)))**nu * sp.besselk(nu, x/sp.sqrt(h))

NMAX = 8
G = {}
print("n | P_n(s) with G_n = h^{-1/2} P_n(s) e^{-s}, s=|x|/sqrt(h) | (5)==(6) | mass | 2nd moment | FT")
for n in range(1, NMAX + 1):
    g6 = sp.simplify(sp.expand_func(G_from_6(n)).rewrite(sp.exp))
    g6 = sp.simplify(g6)
    if n <= 4:
        g5 = G_from_5(n)
        same = max(abs(complex(sp.N((g5 - g6).subs({x: xv, h: hv0}), 30))) for xv in (sp.Rational(1, 7), 1, 3) for hv0 in (sp.Rational(1, 3), 2)) < 1e-25
    else:
        same = 'skip'
    if n <= 8:  # numeric quadrature of (5) directly
        import mpmath as _m
        _m.mp.dps = 30
        gl = sp.lambdify((x, h), g6, 'mpmath')
        q = lambda xv, hv0: _m.quad(lambda tt: _m.exp(-tt/hv0)*tt**(n-1)*(4*_m.pi*tt)**-0.5*_m.exp(-xv**2/(4*tt)), [0, 1, _m.inf])/(hv0**n*_m.gamma(n))
        same = (same, max(abs(q(xv, hv0) - gl(xv, hv0)) for xv in (_m.mpf('0.3'), _m.mpf(2)) for hv0 in (_m.mpf('0.5'), _m.mpf(3))))
    P = sp.simplify((g6 * sp.sqrt(h) * sp.exp(x/sp.sqrt(h))).subs(x, s*sp.sqrt(h)))
    P = sp.expand(P)
    G[n] = g6
    mass = sp.simplify(2*sp.integrate(g6, (x, 0, sp.oo)))
    m2 = sp.simplify(2*sp.integrate(x**2*g6, (x, 0, sp.oo)))
    ft = sp.simplify(2*sp.integrate(g6*sp.cos(xi*x), (x, 0, sp.oo), conds='none'))
    ft_ok = sp.simplify(ft - 1/(1 + h*xi**2)**n) == 0
    print(n, '|', P, '|', same, '|', mass, '|', m2, '(2nh=', 2*n*h, ') |', ft_ok)

print("Prop 1(iv): (G_n - G_{n-1})/h - G_n'' == 0 for x>0")
for n in range(2, NMAX + 1):
    print(n, sp.simplify((G[n] - G[n-1])/h - sp.diff(G[n], x, 2)))
# n=1 control: (G_1 - delta)/h = G_1'' holds only distributionally; pointwise for x>0: G_1/h - G_1''
print("control n=1 pointwise x>0, G_1/h - G_1'' =", sp.simplify(G[1]/h - sp.diff(G[1], x, 2)))
# negative control: wrong kernel argument |x|/h instead of |x|/sqrt(h)
bad = 2/(sp.sqrt(4*sp.pi*h)) * (x/(2*sp.sqrt(h)))**sp.Rational(1, 2) * sp.besselk(sp.Rational(1, 2), x/h)
print("negative control mass with K(|x|/h):", sp.simplify(2*sp.integrate(sp.expand_func(bad).rewrite(sp.exp), (x, 0, sp.oo))))

# Duhamel mass budget from (12)/(14): M_n = int f + h sum_{j=1}^n int g(jh,.)
# Concrete: f = 1_{[-1,1]}, g(t,x) = (1+t) e^{-x^2} (mass (1+t) sqrt(pi)); h = 1/3
hv = sp.Rational(1, 3)
y = sp.symbols('y', real=True)
def conv_mass(Gn, fy, lo, hi):
    # int_R (G_n * f)(x) dx = int G_n * int f by Fubini; compute directly via double integral on symbolic kernel
    return sp.simplify(sp.integrate(Gn, (x, 0, sp.oo))*2 * sp.integrate(fy, (y, lo, hi)))
for n in range(1, 5):
    Gs = {k: G[k].subs(h, hv) for k in range(1, n + 1)}
    Mc = conv_mass(Gs[n], 1, -1, 1)
    Mp = 0
    for j in range(1, n + 1):
        Mp += hv * conv_mass(Gs[n - j + 1], (1 + j*hv)*sp.exp(-y**2), -sp.oo, sp.oo)
    target = 2 + hv*sum((1 + j*hv)*sp.sqrt(sp.pi) for j in range(1, n + 1))
    print("Duhamel n=%d: M_n=%s target=%s equal=%s" % (n, sp.radsimp(sp.simplify(Mc + Mp)), sp.simplify(target), sp.simplify(Mc + Mp - target) == 0))

# Direct (non-Fubini) check of mass conservation by numeric convolution, n=3, h=1/3, f = indicator [-1,1]
import mpmath as mp
mp.mp.dps = 30
G3 = sp.lambdify(x, G[3].subs(h, hv), 'mpmath')
def u3(xx):
    return mp.quad(lambda yy: G3(abs(xx - yy)) if xx != yy else G3(mp.mpf('1e-40')), [-1, min(max(xx, -1), 1), 1])
tot = mp.quad(u3, [-mp.inf, -1, 0, 1, mp.inf])
print("numeric int (G_3 * 1_[-1,1]) dx =", mp.nstr(tot, 20), "(expect 2)")

# Bounded-grid extension (not in paper): implicit Euler, (I - r L) u^{k+1} = u^k + dt*g, r = dt/dx^2
def solve(A, b):
    n = len(b); A = [row[:] for row in A]; b = b[:]
    for i in range(n):
        p = next(r for r in range(i, n) if A[r][i] != 0)
        A[i], A[p] = A[p], A[i]; b[i], b[p] = b[p], b[i]
        for r in range(n):
            if r != i and A[r][i] != 0:
                fct = A[r][i] / A[i][i]
                A[r] = [a - fct*c for a, c in zip(A[r], A[i])]; b[r] -= fct*b[i]
    return [b[i]/A[i][i] for i in range(n)]

M = 7; r = F(3, 2); dt = F(1, 10)
u0 = [F(k*k % 5, 3) for k in range(M)]
gsrc = [F(1, 2) if k == 3 else F(0) for k in range(M)]
# Neumann via zero boundary flux (cell-centred finite volume): row i: u_i - r*(flux_{i+1/2} - flux_{i-1/2})
def mat(kind, uL=F(0), uR=F(0)):
    A = [[F(0)]*M for _ in range(M)]; rhs_add = [F(0)]*M
    for i in range(M):
        A[i][i] = F(1)
        for j in (i - 1, i + 1):
            if 0 <= j < M:
                A[i][i] += r; A[i][j] -= r
            elif kind == 'D':  # Dirichlet ghost value uL/uR at the node outside, unit spacing
                A[i][i] += r; rhs_add[i] += r*(uL if j < 0 else uR)
    return A, rhs_add
for kind in ('N', 'D'):
    u = u0[:]; ok = True
    for k in range(5):
        uL, uR = F(k + 1), F(-2)
        A, add = mat(kind, uL, uR)
        unew = solve(A, [u[i] + dt*gsrc[i] + add[i] for i in range(M)])
        dS = sum(unew) - sum(u)
        src = dt*sum(gsrc)
        bnd = r*((uL - unew[0]) + (uR - unew[-1])) if kind == 'D' else F(0)
        ok &= (dS == src + bnd)
        u = unew
    print("grid", kind, "sum change == dt*sum(g) + boundary net input every step:", ok)

# Record's general coefficient formula E1 vs my polynomials (n<=8), and C^1 at 0: P_n'(0) == P_n(0) for n>=2
from math import factorial as fac
for n in range(1, NMAX + 1):
    P = sp.Poly(sp.expand((G[n]*sp.sqrt(h)*sp.exp(x/sp.sqrt(h))).subs(x, s*sp.sqrt(h))), s)
    mine = [P.coeff_monomial(s**i) for i in range(n)]
    e1 = [0]*n
    for k in range(n):
        e1[n-1-k] = sp.Rational(fac(n-1+k), fac(k)*fac(n-1-k)*2**k) / (fac(n-1)*2**n)
    print("E1 n=%d match=%s  P'(0)-P(0)=%s" % (n, mine == e1, mine[1] - mine[0] if n > 1 else 'n/a'))
# Reproduce record's specific Dirichlet numbers with my solver: u0=[0,0,1,3,0,2,0], r=1/2, zero outside values, g=0
r = F(1, 2); dt = F(0); u = [F(0), F(0), F(1), F(3), F(0), F(2), F(0)]; gsrc = [F(0)]*M
for kind in ('N', 'D'):
    u = [F(0), F(0), F(1), F(3), F(0), F(2), F(0)]; out = []
    for k in range(4):
        A, add = mat(kind)
        unew = solve(A, u[:]); out.append(str(sum(unew) - sum(u))); u = unew
    print("grid", kind, "dSum n=1..4:", out)
