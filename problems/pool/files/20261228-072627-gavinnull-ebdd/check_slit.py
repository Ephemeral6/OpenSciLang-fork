"""Independent check of the straight-slit two-phase viscous front (Processes 2025, 13(11), 3527, Sec. 2.1, Eqs. (6)-(8)).

Written from the paper, not from the record's program (which is not attached).
Parts: (A) symbolic integration of Eq. (6); (B) exact worked example;
(C) bracket from a rationalised root with integer square roots vs. an integer-grid
bisection on F(k/N) <= tau (the integer comparison A(k) <= B stated in the record,
reimplemented here); (D) ODE control and negative controls.
Run: python -I check_slit.py
"""
import random
from fractions import Fraction as Fr
from math import isqrt

import sympy as sp
from scipy.integrate import solve_ivp

# ---------- (A) symbolic ----------
l, t, L, H, sig, c, mw, mn = sp.symbols('l t L H sigma c mu_w mu_n', positive=True)
K = sig * H * c / 6                      # Eq. (6): sigma c/H = (6/H^2) [mw l + mn (L-l)] dl/dt
implicit = sp.integrate(mw * l + mn * (L - l), (l, 0, l)) - K * t   # = 0
a = mw - mn
eq7_rhs = -1 + sp.sqrt(1 + a * sig * H * c / (3 * mn**2 * L**2) * t)
l_eq7 = eq7_rhs * mn * L / a
print('A1 Eq.(7) root satisfies integrated Eq.(6):', sp.simplify(implicit.subs(l, l_eq7)) == 0)
l_rat = 2 * K * t / (mn * L + sp.sqrt(mn**2 * L**2 + 2 * a * K * t))
print('A2 rationalised root equals Eq.(7) root:', sp.simplify(sp.radsimp(l_rat - l_eq7)) == 0)
lim = sp.limit(l_eq7.subs(mw, mn + sp.Symbol('e')), sp.Symbol('e'), 0)
print('A3 limit mw->mn:', sp.simplify(lim), '| Eq.(8):', sig * H * c * t / (6 * mn * L),
      sp.simplify(lim - sig * H * c * t / (6 * mn * L)) == 0)
tf = sp.solve(implicit.subs(l, L), t)[0]
print('A4 fill time t_f =', sp.factor(tf))
x, lam, tau = sp.symbols('x lambda tau', positive=True)
Fx = sp.expand(sp.simplify((implicit + K * t).subs(l, x * L) / (mn * L**2)).subs(mw, lam * mn))
print('A5 F(x) =', Fx, '; tau = K t/(mn L^2) =', K * t / (mn * L**2),
      '; F(1) =', sp.factor(Fx.subs(x, 1)), "; F'(x) =", sp.diff(Fx, x))
print('A6 radicand at t_f (mu_w<mu_n allowed):',
      sp.factor(sp.expand(mn**2 * L**2 + 2 * a * K * tf)))

# ---------- (B) worked example, exact decimals ----------
P = dict(H=Fr('0.001'), L=Fr('0.1'), sig=Fr('0.06'), c=Fr('0.5'), mw=Fr('0.003'), mn=Fr('0.001'))
def tau_of(tsec, p=P):
    return p['sig'] * p['H'] * p['c'] * tsec / (6 * p['mn'] * p['L']**2)
lam_e = P['mw'] / P['mn']
print('B1 lambda =', lam_e, ' tau(0.5 s) =', tau_of(Fr('0.5')))
tauf = (1 + lam_e) / 2
print('B2 tau_fill =', tauf, ' t_fill [s] =', tauf / tau_of(Fr(1)))

# ---------- (C) brackets ----------
def F_grid_le(a_, b_, c_, d_, k, N):
    """F(k/N) <= c/d with lambda=a/b, integer only: d[b k(2N-k) + a k^2] <= 2 b c N^2."""
    A = d_ * (b_ * k * (2 * N - k) + a_ * k * k)
    B = 2 * b_ * c_ * N * N
    return A, B, A <= B

def grid_bisect(a_, b_, c_, d_, bits):
    N = 1 << bits
    if Fr(c_, d_) > Fr(b_ + a_, 2 * b_):
        return None
    lo, hi = 0, N
    if F_grid_le(a_, b_, c_, d_, hi, N)[2] and F_grid_le(a_, b_, c_, d_, hi, N)[0] == F_grid_le(a_, b_, c_, d_, hi, N)[1]:
        return N, N, N
    if F_grid_le(a_, b_, c_, d_, 0, N)[0] == F_grid_le(a_, b_, c_, d_, 0, N)[1]:
        return 0, 0, N
    while hi - lo > 1:
        m = (lo + hi) // 2
        A, B, ok = F_grid_le(a_, b_, c_, d_, m, N)
        if A == B:
            return m, m, N
        if ok:
            lo = m
        else:
            hi = m
    return lo, hi, N

def root_bracket(a_, b_, c_, d_, bits, guard=40):
    """x = 2 tau / (1 + sqrt(1 + 2 (lambda-1) tau)); sqrt bracketed by integer isqrt."""
    lamf, tauf_ = Fr(a_, b_), Fr(c_, d_)
    R = 1 + 2 * (lamf - 1) * tauf_          # >= lambda^2/... >0 on the domain
    S = 1 << (bits + guard)
    num = R.numerator * R.denominator * S * S
    s_lo = Fr(isqrt(num), R.denominator * S)
    s_hi = s_lo + Fr(1, R.denominator * S)
    if s_lo * s_lo == R:
        s_hi = s_lo
    x_hi = 2 * tauf_ / (1 + s_lo)
    x_lo = 2 * tauf_ / (1 + s_hi)
    N = 1 << bits
    # floor/ceil of N x when both bounds agree
    kf_lo, kf_hi = (x_lo * N).__floor__(), (x_hi * N).__floor__()
    kc_lo, kc_hi = (x_lo * N).__ceil__(), (x_hi * N).__ceil__()
    if kf_lo != kf_hi or kc_lo != kc_hi:
        return None   # undecided at this guard precision
    return kf_lo, kc_lo, x_lo, x_hi

print('C0 example lambda=3, tau=1/4, bits=8 grid:', grid_bisect(3, 1, 1, 4, 8),
      ' root:', root_bracket(3, 1, 1, 4, 8)[:2], ' exact x =', float((sp.sqrt(2) - 1) / 2))

random.seed(20261227)
cases, mism, undec, rejects, exact_hits, maxAB = 0, 0, 0, 0, 0, 0
edge = []
for a_ in (1, 1024):
    for b_ in (1, 1024):
        for d_ in (1, 1024):
            edge.append((a_, b_, 0, d_))
            # largest admissible c <= 1024 with c/d <= (1+a/b)/2
            cmax = min(1024, (d_ * (a_ + b_)) // (2 * b_))
            edge.append((a_, b_, cmax, d_))
pool = edge + [(random.randint(1, 1024), random.randint(1, 1024), random.randint(0, 1024),
                random.randint(1, 1024)) for _ in range(20000)]
pool += [(q, q, random.randint(0, 1024), random.randint(1024 // 2, 1024)) for q in range(1, 300)]  # lambda=1
for (a_, b_, c_, d_) in pool:
    for bits in (1, 8, 16):
        g = grid_bisect(a_, b_, c_, d_, bits)
        if g is None:
            rejects += 1
            continue
        cases += 1
        klo, khi, N = g
        for k in {klo, khi}:
            A, B, _ = F_grid_le(a_, b_, c_, d_, k, N)
            maxAB = max(maxAB, A, B)
        # also worst case bound for any k in [0,N]
        maxAB = max(maxAB, d_ * (b_ * N * N + a_ * N * N))
        r = root_bracket(a_, b_, c_, d_, bits)
        if r is None:
            undec += 1
            continue
        kf, kc = r[0], r[1]
        if klo == khi:
            exact_hits += 1
        if (klo, khi) != (kf, kc):
            mism += 1
            if mism < 5:
                print('  mismatch', (a_, b_, c_, d_, bits), g, r)
        if a_ == b_ and Fr(klo, N) != Fr(c_, d_) and not (Fr(klo, N) <= Fr(c_, d_) <= Fr(khi, N)):
            mism += 1
print(f'C1 grid vs root brackets: {cases} admissible cases, {mism} mismatches, {undec} undecided, '
      f'{rejects} rejected (tau>tau_fill), {exact_hits} exact hits (width 0)')
print('C2 max integer seen incl. worst-case A bound:', maxAB, '<= 2^53:', maxAB <= 2**53, ' 2^53 =', 2**53)
print('C3 tau=tau_fill, lambda=3/1 (c/d=2/1), bits=16:', grid_bisect(3, 1, 2, 1, 16),
      '; lambda=1/3, tau_fill=2/3, bits=16:', grid_bisect(1, 3, 2, 3, 16),
      '; tau slightly above (2/1+1/1024):', grid_bisect(3, 1, 2049, 1024, 16))
print('C4 lambda=1, tau=5/16, bits=4:', grid_bisect(7, 7, 5, 16, 4), ' (expect exact 5/16 -> k=5)')

# ---------- (D) ODE control and negative controls ----------
p = {k: float(v) for k, v in P.items()}
def rhs(_t, y):
    lv = y[0]
    return [p['sig'] * p['c'] / p['H'] / (6 / p['H']**2 * (p['mw'] * lv + p['mn'] * (p['L'] - lv)))]
sol = solve_ivp(rhs, (0, 0.5), [0.0], rtol=1e-12, atol=1e-15)
x_ode = sol.y[0, -1] / p['L']
print('D1 ODE (Eq. 6) l(0.5 s)/L =', x_ode, ' closed form =', float((sp.sqrt(2) - 1) / 2),
      ' in [53/256,54/256]:', 53 / 256 <= x_ode <= 54 / 256)
sol4 = solve_ivp(rhs, (0, 4.0), [0.0], rtol=1e-12, atol=1e-15)
print('D2 ODE l(4 s)/L =', sol4.y[0, -1] / p['L'], ' (expect 1, fill)')
# negative control 1: half-gap misreading (H -> H/2 in Eq. 6) changes tau by 1/2
x_half = float(sp.nsolve(x + x**2 - sp.Rational(1, 8), x, 0.1))
print('N1 if H were the half-gap: x =', x_half, ' in bracket:', 53 / 256 <= x_half <= 54 / 256)
# negative control 2: dropping the factor 2 in B changes the bracket
N = 256
lo = max(k for k in range(N + 1) if (k * (2 * N - k) + 3 * k * k) <= 1 * N * N // 4)
print('N2 B without factor 2 gives k =', lo, '(not 53)')
