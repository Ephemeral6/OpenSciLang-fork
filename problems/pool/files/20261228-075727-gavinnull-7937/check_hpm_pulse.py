# Independent check: first HPM step for D_t^{alpha,rho} u = K u_xx with a Gaussian initial pulse.
# HPM (Sene & Fall 2019, eqs 15-23): u0 = f, u_n = K^n tau_n f^(2n), tau_n = (t^rho/rho)^(n alpha)/Gamma(1+n alpha).
import sympy as sp
import mpmath as mp

x, A, l, K, tau1, kap, s = sp.symbols('x A ell K tau1 kappa s', positive=True)
f = A*sp.exp(-x**2/l**2)
u01 = f + K*tau1*sp.diff(f, x, 2)            # tau1 = (t^rho/rho)^alpha / Gamma(1+alpha)
g = sp.simplify((u01/(A*sp.exp(-x**2/l**2))).subs(K, kap*l**2/tau1))
print("C1 (u0+u1)/(A exp(-x^2/l^2)) =", sp.expand(g))   # expect 1 - 2 kappa + 4 kappa x^2/l^2
h = sp.exp(-s)*(1 - 2*kap + 4*kap*s)        # s = x^2/l^2 >= 0
dh = sp.factor(sp.diff(h, s))
print("C1 dh/ds =", dh, "; stationary s* =", sp.solve(sp.diff(h, s), s))
print("C1 h(0) =", h.subs(s, 0), "; h(s*) =", sp.simplify(h.subs(s, (6*kap-1)/(4*kap))), "; lim s->oo =", sp.limit(h, s, sp.oo))

# numeric scan: inf over x of u0+u1, A=1.3, l=0.7 (arbitrary), vs min(A(1-2kappa),0)
mp.mp.dps = 30
Av, lv = mp.mpf('1.3'), mp.mpf('0.7')
def val(xx, k):
    q = (xx/lv)**2
    return Av*mp.e**(-q)*(1 - 2*k + 4*k*q)
for k in ['0', '0.1', '1/6', '0.3', '0.49', '0.5', '0.51', '0.75', '2']:
    kv = mp.mpf(sp.Rational(k).p)/sp.Rational(k).q
    grid = [mp.mpf(i)/400*6*lv for i in range(0, 4001)]   # x in [0, 60 l]; even function
    m = min(val(xx, kv) for xx in grid)
    pred = min(Av*(1 - 2*kv), 0)
    print(f"C1 kappa={k:>5}: grid min={mp.nstr(m, 12):>16}  predicted inf={mp.nstr(pred, 12):>16}  negative={m < 0}")
print("C1 kappa=3/4 symbolic value at x=0:", sp.simplify(A*h.subs({s: 0, kap: sp.Rational(3, 4)})))

# C2 mass
print("C2 int_R u1 dx =", sp.simplify(sp.integrate(K*tau1*sp.diff(f, x, 2), (x, -sp.oo, sp.oo))))
xs = sp.symbols('xs', real=True)
f1 = sp.exp(-(xs - 1)**2)
half = sp.integrate(sp.diff(f1, xs, 2), (xs, 0, sp.oo))
fp0 = sp.diff(f1, xs).subs(xs, 0)
print("C2 shifted Gaussian (A=l=1, x0=1): int_0^oo f'' dx =", sp.simplify(half), "=", sp.N(half, 12),
      "; f'(0) =", fp0, "=", sp.N(fp0, 12))

# C3 series at x=0, A=l=K=rho=1: term_n = f^(2n)(0) t^(n alpha)/Gamma(1+n alpha), f^(2n)(0) = (-1)^n (2n)!/n!
X = sp.symbols('X')
print("C3 f^(2n)(0) check n=0..5:", [sp.diff(sp.exp(-X**2), X, 2*n).subs(X, 0) for n in range(6)],
      "vs", [(-1)**n*sp.factorial(2*n)/sp.factorial(n) for n in range(6)])
def term(n, a, t):
    return (-1)**n*mp.factorial(2*n)/mp.factorial(n)*mp.mpf(t)**(n*a)/mp.gamma(1 + n*a)
for t in ['0.2', '0.25', '0.3']:
    tv = mp.mpf(t)
    S = mp.nsum(lambda n: term(int(n), 1, tv), [0, mp.inf]) if tv <= mp.mpf('0.25') else None
    absS = mp.fsum(abs(term(n, 1, tv)) for n in range(0, 4001))
    print(f"C3 alpha=1 t={t}: |term_100|={mp.nstr(abs(term(100,1,tv)),6)} |term_1000|={mp.nstr(abs(term(1000,1,tv)),6)}"
          f" sum|terms| to n=4000={mp.nstr(absS,8)} sum={mp.nstr(S,12) if S is not None else 'n/a'}"
          f" closed form 1/sqrt(1+4t)={mp.nstr(1/mp.sqrt(1+4*tv),12)}")
for a in ['0.5', '0.9']:
    av = mp.mpf(a)
    for t in ['0.01', '0.1']:
        print(f"C3 alpha={a} t={t}: |term_n| n=10,50,200,1000:",
              [mp.nstr(abs(term(n, av, t)), 5) for n in (10, 50, 200, 1000)])

# C3 asymptotics: |term_{n+1}/term_n| = (2n+2)(2n+1)/(n+1) * t^a * Gamma(1+n a)/Gamma(1+(n+1) a) ~ 4 n^(1-a) t^a / a^a
def logterm(n, a, t):
    return mp.loggamma(2*n+1) - mp.loggamma(n+1) + n*a*mp.log(t) - mp.loggamma(1 + n*a)
for (a, t) in [('0.5', '0.01'), ('0.9', '0.01'), ('0.9', '0.001')]:
    av, tv = mp.mpf(a), mp.mpf(t)
    nstar = (av**av/(4*tv**av))**(1/(1-av))   # n where asymptotic ratio reaches 1
    print(f"C3 alpha={a} t={t}: asymptotic ratio=1 near n~{mp.nstr(nstar,4)};",
          "log10|term_n| at n=1e3,1e6,1e9,1e12,1e16,1e20,1e24:",
          [mp.nstr(logterm(mp.mpf(10)**e, av, tv)/mp.log(10), 6) for e in (3, 6, 9, 12, 16, 20, 24)])

# S-checks of side findings reported in the record's attachment
t_ = sp.symbols('t', positive=True)
print("S-thresholds Gamma(1+a)/2 for a=0.5,0.75,1:", [mp.nstr(mp.gamma(1+mp.mpf(a))/2, 7) for a in ('0.5', '0.75', '1')])
print("S-D1 grid edge s=20, A=1: kappa=0 ->", mp.nstr(mp.e**-20, 4), "; kappa=1/4 ->", mp.nstr(mp.e**-20*(mp.mpf(1)/2+20), 4))
# Eq (25) at alpha=rho=1: E_1(z)=exp(z), so u = e^x e^t - 1 = Eq (28)
kk = sp.Symbol('k', integer=True, nonnegative=True)
print("S-A E_1(t) - exp(t) =", sp.simplify(sp.summation(t_**kk/sp.gamma(kk + 1), (kk, 0, sp.oo)) - sp.exp(t_)))
for (xv, tv) in [(0, 0.1), (0.4, 0.1), (1, 0.5), (2, 1)]:
    E1 = mp.nsum(lambda k: mp.mpf(tv)**k/mp.gamma(k+1), [0, mp.inf])
    print(f"S-A x={xv} t={tv}: Eq25={mp.nstr(mp.e**xv*E1-1, 15)} Eq28={mp.nstr(mp.e**(xv+tv)-1, 15)}")
# Table 1: alpha=rho=1, t=0.1; partial sums of Eq (24)
mp.mp.dps = 20
for xv in ['0', '0.1', '0.2', '0.3', '0.4']:
    X0, T0 = mp.mpf(xv), mp.mpf('0.1')
    ue = mp.e**(X0+T0) - 1
    u3 = mp.e**X0*(1 + T0 + T0**2/2) - 1            # u0+u1+u2
    u4 = mp.e**X0*(1 + T0 + T0**2/2 + T0**3/6) - 1  # u0+..+u3
    print(f"S-B x={xv}: uexact={mp.nstr(ue,8)} u0..u2={mp.nstr(u3,8)} err={mp.nstr(ue-u3,4)} | u0..u3={mp.nstr(u4,8)} err={mp.nstr(ue-u4,4)}")
# Section 5, alpha=rho=1, x-independent: u' = u(1-u), u(0)=1/2 -> logistic
logi = 1/(1+sp.exp(-t_))
e43 = sp.Rational(1, 4) + sp.exp(t_)/4 - t_**3/48
print("S-E logistic Taylor:", sp.Poly(sp.series(logi, t_, 0, 6).removeO(), t_).all_coeffs()[::-1])
print("S-E Eq(43)  Taylor:", sp.Poly(sp.series(e43, t_, 0, 6).removeO(), t_).all_coeffs()[::-1])
print("S-E logistic ODE residual:", sp.simplify(sp.diff(logi, t_) - logi*(1-logi)))
for tv in [0.1, 1, 3, 5]:
    print(f"S-E t={tv}: Eq43={float(e43.subs(t_, tv)):.6f} logistic={float(logi.subs(t_, tv)):.6f}")
# paper's own Eqs (36),(39) at alpha=rho=1: u0+u1+u2 and the coefficient of t^3 in h(t), Eq (42)
a1 = sp.Integer(1)
h3 = sp.gamma(1+2*a1)/(4*sp.gamma(1+a1)**2)/sp.gamma(1+3*a1)
print("S-E Eq(42) t^3 coefficient at alpha=1:", h3, "(Eq 43 prints 1/48)")
up, uu1 = sp.symbols('p u1')
src = sp.expand((sp.Rational(1, 2) + up*uu1)*(1 - sp.Rational(1, 2) - up*uu1))
print("S-E p^1 coefficient of u(1-u) with u=1/2+p*u1:", src.coeff(up, 1), "; Eq (37) uses u1(1-u1)")
# Yasmin (Symmetry 2023) Eq (29), N=1, xi=0, vartheta=0: Theta0+Theta1 = (1+e^0)(1 + (1-w))
for w in ['0.4', '0.8', '1']:
    print(f"S-F w={w}: Theta0+Theta1 = {2*(1 + (1 - float(w))):.4f} vs initial 2")
# D3 in the record's parametrisation tau = K t^alpha (rho=1): log10|term_k| = log10((2k)!/k! tau^k / Gamma(1+k alpha))
for (a, tau) in [(0.5, 0.01), (0.9, 0.2), (1.0, 0.2)]:
    print(f"S-D3 alpha={a} tau={tau}:", [f"k={k}:{mp.nstr((mp.loggamma(2*k+1)-mp.loggamma(k+1)-mp.loggamma(1+k*a)+k*mp.log(tau))/mp.log(10), 6)}" for k in (10, 100, 1000, 10**4, 10**6)])
for tv in [sp.Rational(1, 5), sp.Rational(3, 10)]:
    S40 = sum(sp.binomial(2*k, k)*(-tv)**k for k in range(41))
    print(f"S-D3 alpha=1 t={tv}: S40={float(S40):.6g} exact={float(1/sp.sqrt(1+4*tv)):.6f}")

# C4 control: rho-Laplace (eq 5) of (t^rho/rho)^alpha/Gamma(1+alpha) equals s^(-1-alpha) (used in eqs 19-20)
for (a, r, sv) in [(0.5, 1.0, 1.3), (0.7, 0.6, 2.0), (0.3, 1.5, 0.8)]:
    a, r, sv = mp.mpf(a), mp.mpf(r), mp.mpf(sv)
    I = mp.quad(lambda t: mp.e**(-sv*t**r/r)*(t**r/r)**a/mp.gamma(1+a)*t**(r-1), [0, 1, mp.inf])
    print(f"C4 rho-Laplace alpha={a} rho={r} s={sv}: quad={mp.nstr(I,15)} s^(-1-alpha)={mp.nstr(sv**(-1-a),15)}")
