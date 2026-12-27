"""Independent check of Table 1 (AIMS Math 11(12):40300, DOI 10.3934/math.20261551).
System (2.1): x'=y, y'=z, z'=-k x-(k+mu) y-(1+mu) z + c cos x, with k=1.8, c=-7.
Usage: python check_table1.py [analytic|sim|slope|all]
"""
import sys
import numpy as np
import mpmath as mp
from scipy.optimize import brentq
from scipy.integrate import solve_ivp

mp.mp.dps = 30
K, C = 1.8, -7.0

PAPER = {
    'x': [-1.2449339717, 2.1595289202, 3.5574461484],
    'mu1': 1.5311474060, 'l1_1': -0.00695613,
    'mu3': 0.7881032455, 'l1_3': -0.04819782,
}
TABLE = [  # eq, mu, Apred, Anum, Tpred, Tnum
    ('E1', 1.5291474, 0.221758, 0.221757, 3.443646, 3.443645),
    ('E1', 1.5261474, 0.350630, 0.350625, 3.445258, 3.445261),
    ('E1', 1.5211474, 0.495866, 0.495854, 3.447949, 3.447959),
    ('E3', 0.7851032, 0.150868, 0.150719, 3.908296, 3.908297),
    ('E3', 0.7800000, 0.247951, 0.247319, 3.912869, 3.912883),
]


def roots(k=K, c=C):
    f = lambda x: k * x - c * mp.cos(x)
    out = []
    grid = np.linspace(-10, 10, 4001)
    for a, b in zip(grid[:-1], grid[1:]):
        if float(f(a)) * float(f(b)) < 0:
            out.append(mp.findroot(f, (a, b), solver='anderson'))
    return out


def jac(x, mu, k=K, c=C):
    return np.array([[0, 1, 0], [0, 0, 1], [-k - c * np.sin(x), -(k + mu), -(1 + mu)]], float)


def mu_hopf_numeric(x, k=K, c=C):
    def g(mu):
        ev = np.linalg.eigvals(jac(x, mu, k, c))
        cx = ev[np.abs(ev.imag) > 1e-12]
        return cx.real.max()
    return brentq(g, 1e-6, 5.0, xtol=1e-15, rtol=1e-15)


def l1_kuznetsov(A, Bf, Cf, q=None, drop2iw=False):
    """Kuznetsov (Elements of Applied Bifurcation Theory, eq. 3.20) first Lyapunov coefficient.
    q=None -> eigenvector of unit Euclidean norm; <p,q> = conj(p).q = 1."""
    ev, V = np.linalg.eig(A)
    if q is None:
        i = np.argmax(ev.imag)
        q = V[:, i] / np.linalg.norm(V[:, i])
    w = ((A @ q)[np.argmax(abs(q))] / q[np.argmax(abs(q))]).imag
    evT, W = np.linalg.eig(A.T)
    p = W[:, np.argmin(np.abs(evT + 1j * w))]
    p = p / np.conj(np.vdot(p, q))
    assert abs(np.vdot(p, q) - 1) < 1e-12
    qb = np.conj(q)
    t1 = np.vdot(p, Cf(q, q, qb))
    t2 = -2 * np.vdot(p, Bf(q, np.linalg.solve(A, Bf(q, qb))))
    t3 = 0 if drop2iw else np.vdot(p, Bf(qb, np.linalg.solve(2j * w * np.eye(len(A)) - A, Bf(q, q))))
    return (t1 + t2 + t3).real / (2 * w), w


def paper_coeffs(x, k=K, c=C, inj=None):
    """Formulas (2.26), (3.2), (3.9), (3.27)-(3.32) as printed."""
    sn = c * np.sin(x)
    mun = (-(k + 1) + np.sqrt((k + 1) ** 2 + 4 * sn)) / 2
    a = 1 + mun
    w2 = k + mun
    w = np.sqrt(w2)
    B2 = -c * np.cos(x)
    B3 = sn
    if inj == 'B2sign':
        B2 = -B2
    if inj == 'B3sign':
        B3 = -B3
    num = B2 ** 2 * (a ** 2 + 8 * w2) + a * B3 * w2 * (a ** 2 + 4 * w2)
    Rec1 = -num / (16 * a * w2 * (a ** 2 + w2) * (a ** 2 + 4 * w2))
    Imc1 = -(B2 ** 2 * (5 * a ** 2 + 26 * w2) + 3 * a * B3 * w2 * (a ** 2 + 4 * w2)) / (
        48 * w ** 3 * (a ** 2 + w2) * (a ** 2 + 4 * w2))
    alpha = -(a + w2) / (2 * (a ** 2 + w2))
    wprime = -mun * w / (2 * (a ** 2 + w2))
    den = (a ** 2 + w2) if inj == 'den' else (a + w2)
    mu2 = -num / (8 * a * w2 * den * (a ** 2 + 4 * w2))
    T2 = -(Imc1 + mu2 * wprime) / w
    l1 = 4 * Rec1 / (w * (1 + w2 + w2 ** 2))
    return dict(mun=mun, a=a, w=w, B2=B2, B3=B3, Rec1=Rec1, Imc1=Imc1, alpha=alpha,
                wprime=wprime, mu2=mu2, mu2r=-Rec1 / alpha, T2=T2, l1=l1)


def predictions(xn, mu, inj=None):
    P = paper_coeffs(xn, inj=inj)
    eps2 = (mu - P['mun']) / P['mu2']
    T2 = -P['T2'] if inj == 'Tsign' else P['T2']
    Ta = 2 * np.pi / P['w'] * (1 + T2 * eps2)          # (3.34) as printed
    Tb = 2 * np.pi / (P['w'] * (1 - T2 * eps2))        # 2*pi/Omega, Omega from (3.34)
    return 2 * np.sqrt(eps2), Ta, Tb


def ops(P):
    Bf = lambda u, v: np.array([0, 0, P['B2'] * u[0] * v[0]], complex)
    Cf = lambda u, v, w: np.array([0, 0, P['B3'] * u[0] * v[0] * w[0]], complex)
    return Bf, Cf


def analytic():
    print('== 1. equilibria (mpmath, 30 digits) ==')
    rs = roots()
    for r, pv in zip(rs, PAPER['x']):
        print(f'  x = {mp.nstr(r, 15)}  paper {pv}  diff {float(r) - pv:.2e}')
    xs = [float(r) for r in rs]
    for x in xs:
        print(f'  d_n = k + c sin x = {K + C*np.sin(x):+.6f}')
    print('== 2. Hopf points: numeric eigenvalue crossing vs (2.26) vs paper ==')
    for idx, key in ((0, 'mu1'), (2, 'mu3')):
        mnum = mu_hopf_numeric(xs[idx])
        P = paper_coeffs(xs[idx])
        print(f'  E{idx+1}: numeric {mnum:.12f}  (2.26) {P["mun"]:.12f}  paper {PAPER[key]:.10f}'
              f'  diff(numeric-paper) {mnum - PAPER[key]:.2e}')
    print('== 3. positive control for the Kuznetsov l1 code ==')
    s = -0.3
    A0 = np.array([[0, -1, 0], [1, 0, 0], [0, 0, -1.0]])
    B0 = lambda u, v: np.zeros(3, complex)
    # C(u,v,w) = sum of third derivatives of f=s*(x^2+y^2)*(x,y,0): d3(x^3)=6, d3(x y^2)=2 per ordering
    def C0(u, v, w):
        c1 = s * (6 * u[0]*v[0]*w[0] + 2 * (u[0]*v[1]*w[1] + u[1]*v[0]*w[1] + u[1]*v[1]*w[0]))
        c2 = s * (6 * u[1]*v[1]*w[1] + 2 * (u[1]*v[0]*w[0] + u[0]*v[1]*w[0] + u[0]*v[0]*w[1]))
        return np.array([c1, c2, 0], complex)
    l1c, _ = l1_kuznetsov(A0, B0, C0)
    print(f'  control: l1 = {l1c:.12f}, expected 2s/omega = {2*s:.12f}')
    print('== 4. first Lyapunov coefficient: Kuznetsov (unit |q|) vs (3.32) vs paper ==')
    for idx, key in ((0, 'l1_1'), (2, 'l1_3')):
        P = paper_coeffs(xs[idx])
        A = jac(xs[idx], P['mun'])
        Bf, Cf = ops(P)
        l1k, wk = l1_kuznetsov(A, Bf, Cf)
        l1q, _ = l1_kuznetsov(A, Bf, Cf, q=np.array([1, 1j * wk, -wk ** 2]))
        l1d, _ = l1_kuznetsov(A, Bf, Cf, drop2iw=True)
        print(f'  E{idx+1}: Kuznetsov unit-q l1 = {l1k:.10f}; (3.32) = {P["l1"]:.10f}; paper {PAPER[key]};'
              f' rel diff(K vs paper) {(l1k-PAPER[key])/abs(PAPER[key]):.2e}')
        print(f'        Kuznetsov with q=(1,iw,-w^2): {l1q:.10f}; 4 Re c1/w from (3.27) = {4*P["Rec1"]/P["w"]:.10f}')
        print(f'        mu2 via (3.29) {P["mu2"]:.10f}; via -Re c1/alpha {P["mu2r"]:.10f}; T2 {P["T2"]:.8f}')
        print(f'        [inj e] drop 2iw term: l1 = {l1d:.10f}, rel diff {(l1d-PAPER[key])/abs(PAPER[key]):.2e}')
    print('== 5. Table 1 predicted columns ==')
    print('  eq  mu         A_pred(me) table     dA       T(3.34 printed) T(2pi/Omega) table     dTa      dTb')
    for eq, mu, Ap, An, Tp, Tn in TABLE:
        xn = xs[0] if eq == 'E1' else xs[2]
        A_, Ta, Tb = predictions(xn, mu)
        print(f'  {eq}  {mu:.7f}  {A_:.7f}  {Ap:.6f}  {A_-Ap:+.1e}  {Ta:.7f}       {Tb:.7f}    {Tp:.6f}  {Ta-Tp:+.1e}  {Tb-Tp:+.1e}')
    print('  -- same, but mu = mu_n - delta exactly (delta = 0.002, 0.005, 0.010, 0.003; last row mu=0.78 literal) --')
    deltas = [0.002, 0.005, 0.010, 0.003, None]
    for (eq, mu, Ap, An, Tp, Tn), dl in zip(TABLE, deltas):
        xn = xs[0] if eq == 'E1' else xs[2]
        mun = paper_coeffs(xn)['mun']
        mu_e = mu if dl is None else mun - dl
        A_, Ta, Tb = predictions(xn, mu_e)
        print(f'  {eq}  {mu_e:.10f}  {A_:.7f}  {Ap:.6f}  {A_-Ap:+.1e}  {Ta:.7f}       {Tb:.7f}    {Tp:.6f}  {Ta-Tp:+.1e}  {Tb-Tp:+.1e}')
    print('== 6. error injection on predictions (max |diff| vs table, tolerance 5e-7) ==')
    for inj in ('den', 'B2sign', 'B3sign', 'Tsign', 'x2'):
        dA = dT = 0.0
        for eq, mu, Ap, An, Tp, Tn in TABLE:
            xn = xs[0] if eq == 'E1' else xs[2]
            if inj == 'x2':
                xn = xs[1]
            with np.errstate(invalid='ignore'):
                A_, Ta, Tb = predictions(xn, mu, inj=None if inj == 'x2' else inj)
            dA = max(dA, abs(A_ - Ap)) if np.isfinite(A_) else np.inf
            dT = max(dT, abs(Tb - Tp)) if np.isfinite(Tb) else np.inf
        print(f'  {inj:7s}: max|dA| {dA:.3e}  max|dT| {dT:.3e}  detected={max(dA, dT) > 5e-6}')
    return xs


def rhs(mu, c=C, k=K):
    def f(t, u):
        x, y, z = u
        return [y, z, -k * x - (k + mu) * y - (1 + mu) * z + c * np.cos(x)]
    return f


def measure(mu, x0, t_trans, t_win=600.0, c=C, method='DOP853'):
    f = rhs(mu, c)
    kw = dict(method=method, rtol=1e-10, atol=1e-12, max_step=0.2)
    sol = solve_ivp(f, (0, t_trans), x0, **kw)
    u0 = sol.y[:, -1]
    ev = lambda t, u: u[1]
    sol2 = solve_ivp(f, (0, t_win), u0, events=ev, **kw)
    te = sol2.t_events[0]
    xe = sol2.y_events[0][:, 0]
    ze = sol2.y_events[0][:, 2]
    mx, mn = ze < 0, ze > 0
    A = xe[mx].max() - xe[mn].min()
    T = np.mean(np.diff(te[mx]))
    h = te < t_win / 2
    A1 = xe[h & mx].max() - xe[h & mn].min()
    A2 = xe[~h & mx].max() - xe[~h & mn].min()
    return A, T, A2 - A1


def sim(xs):
    print('== 7. direct numerical integration (own code, settings of p.12) ==')
    print('  eq  mu         IC        A_num(me) table     dA       T_num(me) table     dT       half-window drift')
    for i, (eq, mu, Ap, An, Tp, Tn) in enumerate(TABLE):
        xn = xs[0] if eq == 'E1' else xs[2]
        ttr = 15400.0 if i == 0 else 4600.0
        for tag, x0 in (('near-eq', [xn + 0.01, 0.0, 0.0]), ('on-pred', [xn + Ap / 2, 0.0, 0.0])):
            A_, T_, dr = measure(mu, x0, ttr)
            print(f'  {eq}  {mu:.7f}  {tag:8s}  {A_:.6f}  {An:.6f}  {A_-An:+.1e}  {T_:.6f}  {Tn:.6f}  {T_-Tn:+.1e}  {dr:+.1e}', flush=True)
    eq, mu, Ap, An, Tp, Tn = TABLE[3]
    for ttr in (4600.0, 24600.0, 64600.0):
        A_, T_, dr = measure(mu, [xs[2] + 0.01, 0, 0], ttr)
        print(f'  E3 mu=0.7851032 near-eq IC, transient {ttr:.0f}: A {A_:.7f} (table {An}) T {T_:.7f} drift {dr:+.1e}', flush=True)
    eq, mu, Ap, An, Tp, Tn = TABLE[2]
    A_, T_, dr = measure(mu, [xs[0] + Ap / 2, 0, 0], 4600.0, method='Radau')
    print(f'  method change Radau, E1 mu=1.5211474: A {A_:.6f} (table {An}) T {T_:.6f} (table {Tn})', flush=True)
    A_, T_, dr = measure(mu, [xs[0] + Ap / 2, 0, 0], 4600.0, c=-6.99)
    print(f'  [inj g] c=-6.99, E1 mu=1.5211474: A {A_:.6f} dA {A_-An:+.1e}  T {T_:.6f} dT {T_-Tn:+.1e}', flush=True)


def slope(xs):
    print('== 8. formula-free estimate of mu2 from amplitude scaling ==')
    for idx in (0, 2):
        xn = xs[idx]
        P = paper_coeffs(xn)
        rows = []
        for d in (0.004, 0.002, 0.001):
            mu = P['mun'] - d
            # relaxation rate of the amplitude ~ 2|alpha'|*delta: use a transient of 60/delta time units
            A_, T_, dr = measure(mu, [xn + np.sqrt(-d / P['mu2']), 0, 0], 60.0 / d)
            r = (A_ / 2) ** 2 / (-d)
            rows.append((d, r))
            print(f'  E{idx+1} mun-mu={d}: (A/2)^2/(mu-mun) = {r:.6f}  drift {dr:+.1e}', flush=True)
        ref = 1 / P['mu2']
        (d1, r1), (d2, r2) = rows[1], rows[2]
        r0 = r2 + (r2 - r1) * d2 / (d1 - d2)
        cq = np.polyfit([r[0] for r in rows], [r[1] for r in rows], 2)
        print(f'  E{idx+1}: (3.29) gives 1/mu2 = {ref:.6f}; smallest-delta value rel diff {(r2-ref)/abs(ref):.2e};'
              f' linear extrapolation {r0:.6f} (rel {(r0-ref)/abs(ref):.2e}); quadratic fit at 0 {cq[-1]:.6f}'
              f' (rel {(cq[-1]-ref)/abs(ref):.2e})', flush=True)


if __name__ == '__main__':
    what = sys.argv[1] if len(sys.argv) > 1 else 'all'
    xs = analytic()
    if what == 'slopeonly':
        slope(xs); sys.exit()
    if what in ('sim', 'all'):
        sim(xs)
    if what in ('slope', 'all'):
        slope(xs)
