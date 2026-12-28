"""Rigorous admissibility of the minorant family (Arb interval branch and bound).

Free orbits (r <= RFREE): for the representative X with form M, prove
    F(s,al,be) = g(s, r cos al) - e(al,be)^T M e(al,be) > 0   on [0,rho] x [0,pi] x [0,2pi],
where g(s,c) = K(q, q+2sc+s^2) (2c+s)^2 + w'(q) = phi_X(s e)/s^2.  Then v^T M v <= phi_X(v) for |v|<=rho.
Analytic bonds (RFREE < r <= RFIX and the tail): check (r-rho)^2 >= 1.41 (so w''' >= 0 and K(q,.)
is nondecreasing on the range) and K_lo < 0.
"""
import sys, time
from flint import arb, ctx
from rig import *

def dDn(n, q, y):
    return sum((-j * (n + 1 - j) / (q ** (n + 2 - j) * y ** (j + 1)) for j in range(1, n + 1)), arb(0))
def mono(fun, n, q, y):
    """enclosure of fun(n,q,.) over the ball y using monotonicity in y > 0 (D_n is decreasing,
    dD_n/dy is increasing): evaluate at both endpoints and take the union."""
    lo, hi = arb(y.lower()), arb(y.upper())
    if not lo > 0:
        return arb('nan')
    return fun(n, q, lo).union(fun(n, q, hi))

def Kbox(q, y):
    return mono(Dn, 6, q, y) - 2 * mono(Dn, 3, q, y)
def Kyf(q, y):
    return mono(dDn, 6, q, y) - 2 * mono(dDn, 3, q, y)

def frame(X):
    r = (X[0] * X[0] + X[1] * X[1] + X[2] * X[2]).sqrt()
    Xh = [x / r for x in X]
    w0 = [arb(0), arb(0), arb(1)] if abs(float(Xh[2].mid())) < 0.9 else [arb(1), arb(0), arb(0)]
    p1 = [Xh[1] * w0[2] - Xh[2] * w0[1], Xh[2] * w0[0] - Xh[0] * w0[2], Xh[0] * w0[1] - Xh[1] * w0[0]]
    n1 = (p1[0] * p1[0] + p1[1] * p1[1] + p1[2] * p1[2]).sqrt(); p1 = [x / n1 for x in p1]
    p2 = [Xh[1] * p1[2] - Xh[2] * p1[1], Xh[2] * p1[0] - Xh[0] * p1[2], Xh[0] * p1[1] - Xh[1] * p1[0]]
    return r, [Xh, p1, p2]

def local(M, F):
    return [[sum((F[i][a] * M[a][b] * F[j][b] for a in range(3) for b in range(3)), arb(0)) for j in range(3)] for i in range(3)]

def ball(lo, hi):
    # padded so that the ball surely contains [lo, hi] despite float rounding of mid/rad
    return arb((lo + hi) / 2, pad(lo, hi))

def pad(lo, hi):
    # half-width plus 4 ulps of the endpoints: covers rounding of the float midpoint and width
    return (hi - lo) / 2 * (1 + 1e-12) + 4 * 2.3e-16 * max(abs(lo), abs(hi)) + 1e-300

def check_orbit(b, M, rho_f, maxboxes=2_000_000):
    qf = qfrac(*b); q = arb(qf.numerator) / qf.denominator
    X = xvec(*b)
    r, F = frame(X)
    Ml = local(M, F)
    wq = wp(q)
    stack = [(0.0, rho_f, 0.0, 3.14159265358979323846 * 1.0000001, 0.0, 2 * 3.14159265358979323846 * 1.0000001)]
    n = 0; minlo = 1e9
    def Fval(s, al, be, deriv):
        ca, sa, cb, sb = al.cos(), al.sin(), be.cos(), be.sin()
        c = r * ca
        y = q + 2 * s * c + s * s
        K = Kbox(q, y); L = 2 * c + s
        Q2 = Ml[1][1] * cb * cb + 2 * Ml[1][2] * cb * sb + Ml[2][2] * sb * sb
        Q1 = Ml[0][1] * cb + Ml[0][2] * sb
        eMe = Ml[0][0] * ca * ca + 2 * ca * sa * Q1 + sa * sa * Q2
        if not deriv:
            return K * L * L + wq - eMe
        Ky = Kyf(q, y)
        gs = Ky * (2 * c + 2 * s) * L * L + 2 * K * L
        gc = Ky * 2 * s * L * L + 4 * K * L
        Fs = gs
        Fa = -r * sa * gc - (-2 * Ml[0][0] * ca * sa + 2 * (ca * ca - sa * sa) * Q1 + 2 * sa * ca * Q2)
        Fb = -(2 * ca * sa * (-Ml[0][1] * sb + Ml[0][2] * cb) + sa * sa * (-2 * Ml[1][1] * cb * sb + 2 * Ml[1][2] * (cb * cb - sb * sb) + 2 * Ml[2][2] * sb * cb))
        return Fs, Fa, Fb
    while stack:
        s0, s1, a0, a1, b0, b1 = stack.pop()
        n += 1
        if n > maxboxes:
            return False, n, minlo
        s = ball(s0, s1); al = ball(a0, a1); be = ball(b0, b1)
        Fnaive = Fval(s, al, be, False)
        Fs, Fa, Fb = Fval(s, al, be, True)
        hw = [pad(s0, s1), pad(a0, a1), pad(b0, b1)]
        # centred form: F(box) in F(mid) + sum dF(box) * [-w, w]
        Fm = Fval(arb((s0 + s1) / 2), arb((a0 + a1) / 2), arb((b0 + b1) / 2), False)
        Fc = Fm + Fs * arb(0, hw[0]) + Fa * arb(0, hw[1]) + Fb * arb(0, hw[2])
        if Fnaive > 0 or Fc > 0:
            minlo = min(minlo, max(float(Fnaive.lower()), float(Fc.lower())))
            continue
        ws = [float(abs(Fs).upper()) * hw[0], float(abs(Fa).upper()) * hw[1], float(abs(Fb).upper()) * hw[2]]
        i = ws.index(max(ws))
        if i == 0:
            m = (s0 + s1) / 2; stack += [(s0, m, a0, a1, b0, b1), (m, s1, a0, a1, b0, b1)]
        elif i == 1:
            m = (a0 + a1) / 2; stack += [(s0, s1, a0, m, b0, b1), (s0, s1, m, a1, b0, b1)]
        else:
            m = (b0 + b1) / 2; stack += [(s0, s1, a0, a1, b0, m), (s0, s1, a0, a1, m, b1)]
    return True, n, minlo

if __name__ == '__main__':
    jf = sys.argv[1]; RFIX = float(sys.argv[2]); which = sys.argv[3] if len(sys.argv) > 3 else 'all'
    delta, rho, fam, orbits = family(jf, RFIX)
    # rho_f: a float >= rho (we check the larger box [0, rho_f])
    rho_f = float(rho.upper()) * (1 + 1e-12)
    print('delta', delta, 'rho <=', rho_f, flush=True)
    if which in ('all', 'free'):
        ok_all = True
        for o in orbits:
            t0 = time.time()
            ok, n, ml = check_orbit(tuple(o['rep']), o['_M'], rho_f)
            ok_all &= ok
            print('orbit', o['rep'], 'size', o['size'], 'eta', o['eta'], 'PASS' if ok else 'FAIL', 'boxes', n, 'min lower %.3e' % ml, '%.0fs' % (time.time() - t0), flush=True)
        print('free orbits admissible:', ok_all, flush=True)
    if which in ('all', 'fixed'):
        ok = True; cnt = 0
        thr = arb('1.41')   # 1.41^3 > 2.8, so w''' >= 0 on [1.41, oo)
        for (b, X, M, kind) in fam:
            if kind != 'fixed':
                continue
            qf = qfrac(*b); q = arb(qf.numerator) / qf.denominator; r = q.sqrt()
            Klo = Kf(q, (r - rho) ** 2)
            cnt += 1
            if not ((r - rho) ** 2 > thr and Klo < 0):
                ok = False; print('analytic condition fails', b)
        print('analytic bonds checked', cnt, 'conditions hold:', ok, '(tail r>RFIX: (r-rho)^2>1.41 and K_lo<0 since K_lo<=K0<0 for q>1.21)', flush=True)
