"""Rigorous point lower bounds (Arb balls, python-flint) for layer-decoupled
upper bounds at a given three-atom configuration in Bai coordinates.

Spec (JSON, decimal strings, read as exact rationals):
  a, b, m, h = [h1, h2, h3], p = [[x, y] x3]  (fractional shifts),
  z3 = [x, y]          exhibited shift for the same-coset layer at height H,
  z2 = [[x, y] x3]     (optional) exhibited shifts for the three n=2 layers.
-2E = C0 + (2/3) sum_i sum_n C(sigma_{i,n}, eta_{i,n}); C(z, L) = sum_y w(|z-y|^2 + L^2),
w(s) = 2 s^-3 - s^-6.  We bound from below
  U2 = C0 + (2/3) sum_{i, n != 3} C(actual) + 2 C(z3, H)          (n=3 layer maximised alone)
  U1 = U2 with the three n=2 terms replaced by C(z2_i, h_i + h_{i+1})   (if z2 given)
Any bound that replaces the n=3 term (resp. the n=2 and n=3 terms) by its maximum over shifts
satisfying only that layer's own distance constraints is >= U2 (resp. U1), provided the
exhibited shifts satisfy those constraints; the program checks min squared distance >= b for z3
and >= the configuration's own minimum squared distance for z2.
Omitted terms (in-plane window |i|,|j| > K, layers above LMAX) have squared distance
> 2^(-1/3), where w > 0, so truncated sums are lower bounds.
Usage: python3 cert_obs2.py spec.json [K] [LMAX]
"""
import sys, json, math
from fractions import Fraction as F
from flint import arb, ctx

ctx.prec = 128


def A(q):
    q = F(q)
    return arb(q.numerator) / q.denominator


def w(s):
    s3 = 1 / (s * s * s)
    return 2 * s3 - s3 * s3


def floor_str(x, n=9):
    m, e = arb(x.lower()).mid().man_exp()
    q = F(int(m)) * F(2) ** int(e)
    t = math.floor(q * 10 ** n)
    sgn = '-' if t < 0 else ''
    t = abs(t)
    return '%s%d.%0*d' % (sgn, t // 10 ** n, n, t % 10 ** n)


ROWS = [('0.0457', '0.0457'), ('0.06855', '0.01713'), ('0.01951', '0.07804'), ('0.08015', '0.002'), ('0.002', '0.10019')]


def nf_check(ux, vx, vy, p, h):
    """rigorous: is the point outside N_F (all five 156d group-b rows) under the
    natural correspondence with the FCC(110) writing at D0 = 0.971230848?"""
    import numpy as np
    D0 = arb(971230848) / 10 ** 9
    s2 = arb(2).sqrt()
    sx = sum((A(q[0]) for q in p), arb(0)); sy = sum((A(q[1]) for q in p), arb(0))
    H = sum((A(t) for t in h), arb(0))
    w = [sx * ux + sy * vx, sy * vy, H]
    B = [[ux, vx, w[0]], [arb(0), vy, w[1]], [arb(0), arb(0), w[2]]]
    Bi = [[1 / D0, arb(0), -1 / D0], [arb(0), 1 / (s2 * D0), -1 / D0], [arb(0), arb(0), 2 / (3 * D0)]]
    T = [[sum((B[i][k] * Bi[k][j] for k in range(3)), arb(0)) for j in range(3)] for i in range(3)]
    Tf = np.array([[float(T[i][j].mid()) for j in range(3)] for i in range(3)])
    U, sv, Vt = np.linalg.svd(Tf)
    sig_lb = arb(0)
    for r in range(3):
        x = [arb(repr(float(t))) for t in Vt[r]]
        Tx = [sum((T[i][j] * x[j] for j in range(3)), arb(0)) for i in range(3)]
        ratio = (sum((t * t for t in Tx), arb(0)) / sum((t * t for t in x), arb(0))).sqrt()
        dev = abs(ratio - 1).lower()
        if arb(dev) > sig_lb:
            sig_lb = arb(dev)
    cart = lambda qx, qy: [qx * ux + qy * vx, qy * vy]
    t1 = cart(A(p[0][0]), A(p[0][1])) + [A(h[0])]
    t2 = cart(A(p[0][0]) + A(p[1][0]), A(p[0][1]) + A(p[1][1])) + [A(h[0]) + A(h[1])]
    e1 = [t1[i] - w[i] / 3 for i in range(3)]
    e2 = [t2[i] - 2 * w[i] / 3 for i in range(3)]
    nrm = lambda v: abs(sum((t * t for t in v), arb(0))).sqrt()  # abs keeps the ball nonnegative
    tau = max([nrm(e1), nrm(e2), nrm([e1[i] - e2[i] for i in range(3)])], key=lambda t: float(t.mid()))
    taus = [nrm(e1), nrm(e2), nrm([e1[i] - e2[i] for i in range(3)])]
    outs = []
    for sr, tr in ROWS:
        out = bool(sig_lb > arb(sr)) or any(bool(t > arb(tr)) for t in taus)
        outs.append(out)
    print('N_F check: sigma_hat >= %s (float sv %s), tau_hat = %s; outside rows %s; outside N_F: %s' % (
        sig_lb.str(8, radius=False), np.round(sv, 6), tau.str(8), outs, all(outs)))
    return all(outs)


def main():
    spec = json.load(open(sys.argv[1]))
    K = int(sys.argv[2]) if len(sys.argv) > 2 else 20
    LMAX = F(sys.argv[3]) if len(sys.argv) > 3 else F(15)
    a, b, m = F(spec['a']), F(spec['b']), F(spec['m'])
    h = [F(t) for t in spec['h']]
    p = [(F(x), F(y)) for x, y in spec['p']]
    z3 = tuple(F(t) for t in spec['z3'])
    z2 = [tuple(F(t) for t in zz) for zz in spec['z2']] if 'z2' in spec else None
    ux = A(a).sqrt()
    vx = A(m) / ux
    vy = (A(b) - A(m) * A(m) / A(a)).sqrt()
    H = sum(h)
    W2 = arb(2) ** (arb(-1) / 3)
    assert 0 <= m <= a / 2 and a <= b

    def C(z, L, own=False):
        zx, zy = A(z[0] % 1), A(z[1] % 1)
        tot = arb(0)
        mn = None
        L2 = A(L) * A(L)
        for i in range(-K, K + 1):
            for j in range(-K, K + 1):
                if own and i == 0 and j == 0 and z == (0, 0):
                    continue
                X = (zx - i) * ux + (zy - j) * vx
                Y = (zy - j) * vy
                s = X * X + Y * Y + L2
                tot += w(s)
                if mn is None or s.upper() < mn.upper():
                    mn = s
        return tot, mn

    # window check: for z in [0,1)^2 and |j| > K, |Y| >= K vy; for |j| <= K, |i| > K,
    # |X| >= K ux - (K+1) vx >= (K-1) ux / 2 (as vx = m/sqrt(a) <= ux/2).
    assert (K * vy) ** 2 > W2 and ((K - 1) * ux / 2) ** 2 > W2
    c0, _ = C((F(0), F(0)), F(0), own=True)
    tot_other = arb(0)
    acts = {}
    nmax = 0
    minsep = None
    for i in range(3):
        sx, sy = F(0), F(0)
        eta = F(0)
        n = 0
        while True:
            n += 1
            j = (i + n - 1) % 3
            if eta + h[j] > LMAX:
                break
            sx += p[j][0]; sy += p[j][1]
            eta += h[j]
            val, mn = C((sx, sy), eta)
            acts[(i, n)] = (val, mn, (sx % 1, sy % 1), eta)
            if n % 3 != 0 and (minsep is None or mn.upper() < minsep.upper()):
                minsep = mn
        nmax = max(nmax, n - 1)
    assert A(LMAX) ** 2 > W2
    third2 = arb(2) / 3
    true_lb = c0 + third2 * sum((acts[k][0] for k in acts), arb(0))
    rest2 = c0 + third2 * sum((acts[k][0] for k in acts if k[1] != 3), arb(0))
    c3, mn3 = C(z3, H)
    U2 = rest2 + 2 * c3
    print('spec: a=%s b=%s m=%s h=%s p=%s; K=%d, LMAX=%s' % (spec['a'], spec['b'], spec['m'], spec['h'], spec['p'], K, LMAX))
    print('H^2 - b = %s' % (A(H) ** 2 - A(b)).str(10))
    print('configuration min inter-layer squared distance (n != 3k, within window) = %s' % minsep.str(10))
    print('C0 >= %s' % floor_str(c0))
    for i in range(3):
        for n in (1, 2, 3):
            v, mn, s, eta = acts[(i, n)]
            print('  actual i=%d n=%d shift=(%s, %s) L=%s : C >= %s' % (i, n, float(s[0]), float(s[1]), float(eta), floor_str(v)))
    print('true -2E >= %s' % floor_str(true_lb))
    print('n=3 layer at exhibited shift %s: C >= %s (actual C >= %s); min squared distance %s >= b: %s' % (
        [str(t) for t in z3], floor_str(c3), floor_str(acts[(0, 3)][0]), mn3.str(10), bool(mn3 >= A(b))))
    assert mn3 >= A(b)
    # validity of the point: a point of the N=3 small-gap region used by the covering
    sep_ok = bool(minsep >= arb('0.735')) and A(a) >= arb('0.735')
    red_ok = all(bool(acts[k][1] >= A(b)) for k in acts if k[1] % 3 == 0)
    print('checks: min h = %s <= 0.54: %s; all squared distances >= 0.735: %s; same-coset vectors >= b: %s' % (
        float(min(h)), min(h) <= F(54, 100), sep_ok, red_ok))
    assert min(h) <= F(54, 100) and sep_ok and red_ok
    nf_check(ux, vx, vy, p, h)
    thr = arb('17.222')
    print('U2 >= %s ; U2 - 17.222 >= %s ; %s' % (floor_str(U2), floor_str(U2 - thr), 'EXCEEDS 17.222' if U2 > thr else 'not proved'))
    if z2:
        U1 = c0 + third2 * sum((acts[k][0] for k in acts if k[1] not in (2, 3)), arb(0)) + 2 * c3
        for i in range(3):
            L = h[i] + h[(i + 1) % 3]
            v, mn = C(z2[i], L)
            ok = bool(mn >= minsep)
            print('n=2 layer i=%d at exhibited shift %s: C >= %s; min squared distance %s >= config min: %s' % (
                i, [str(t) for t in z2[i]], floor_str(v), mn.str(10), ok))
            assert ok
            U1 = U1 + third2 * v
        print('U1 >= %s ; U1 - 17.222 >= %s ; %s' % (floor_str(U1), floor_str(U1 - thr), 'EXCEEDS 17.222' if U1 > thr else 'not proved'))


if __name__ == '__main__':
    main()
