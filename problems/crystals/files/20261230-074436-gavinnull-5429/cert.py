"""Rigorous lower bounds, at one rational outer point G = (a,b,m,h,h'), for
  MB(G)    = C0 + [coupled near pair] + 2 M_b(H) + Bai's Fourier tail (n>=1 layers via R(L))
  Mstar(G) = C0 + [coupled near pair] + 2 M_b(H) + explicit far layers (n = 1..4, rest omitted)
Every maximum is bounded below by the value at one explicit rational shift whose admissibility
is checked in exact rational arithmetic; sums use python-flint arb balls (lower endpoints).
Usage: python cert.py spec.json
spec.json: {"G": ["a","b","m","h","hp"] (decimal strings), "choice": 1 or 2,
            "shifts": {"h": [x,y], "hD": [x,y], "hp": [x,y], "hpD": [x,y], "H": [x,y],
                       "far": {"1h": [x,y], ...}}}   (shifts are decimal strings, plane coordinates)
"""
import sys, json
from fractions import Fraction as F
import flint
from flint import arb, fmpq

flint.ctx.prec = 200
W = 24
TH = F(17222, 1000)


def fq(x):
    x = F(x)
    return fmpq(x.numerator, x.denominator)


def Q(a, b, m, X, Y):
    return a * X * X + 2 * m * X * Y + b * Y * Y


def w_arb(s):
    s = arb(fq(s))
    s3 = s * s * s
    return 2 / s3 - 1 / (s3 * s3)


def layer_lb(G, z, L, dmin, D=None):
    """lower bound for C(z, L) after exact admissibility checks; returns (arb lower, min sq dist)"""
    a, b, m = G[0], G[1], G[2]
    x, y = F(z[0]), F(z[1])
    assert 0 <= x <= 1 and 0 <= y <= 1
    L2 = L * L
    if D is not None:
        sz = Q(a, b, m, x - F(1, 2), y - F(1, 2))
        assert 4 * sz >= D, 'D test fails'
    tot = arb(0)
    mind = None
    for i in range(-W, W + 1):
        for j in range(-W, W + 1):
            s = Q(a, b, m, x - i, y - j) + L2
            mind = s if mind is None or s < mind else mind
            tot += w_arb(s)
    assert mind >= dmin, 'separation fails'
    # outside the window Q >= (3/4) a W^2 > 0.794, where w > 0: omitting them lowers the sum
    assert F(3, 4) * a * W * W > F(794, 1000)
    return tot, mind


def C0_lb(G):
    a, b, m = G[0], G[1], G[2]
    tot = arb(0)
    for i in range(-W, W + 1):
        for j in range(-W, W + 1):
            if i or j:
                tot += w_arb(Q(a, b, m, F(i), F(j)))
    return tot


def bai_R_lb(L, b, AP):
    i = (32 * L * L / b).__floor__()
    i = min(max(i, 16), 256)
    x = 2 * arb.pi() * (arb(fq(F(i, 32)))).sqrt()
    f = (-x).exp() * (arb.pi() / 8).sqrt() * x ** arb(1.5) * (1 + 15 / (8 * x) + 105 / (128 * x * x))
    pref = arb.pi() * (1 + 8 * f / (1 - 6 * (-x).exp()))
    return pref / (AP * arb(fq(L)) ** 4)


def _exact(e):
    man, ex = e.man_exp()
    man, ex = int(man), int(ex)
    return F(man) * 2 ** ex if ex >= 0 else F(man, 2 ** -ex)


def lower(x, d=9):
    """decimal string <= the lower endpoint of the ball x (outward rounding)"""
    q = _exact(x.lower()) * 10 ** d
    n = q.numerator // q.denominator
    return '%s%d.%0*d' % ('-' if n < 0 else '', abs(n) // 10 ** d, d, abs(n) % 10 ** d)


def upper(x, d=9):
    """decimal string >= the upper endpoint of the ball x (outward rounding)"""
    q = _exact(x.upper()) * 10 ** d
    n = -((-q.numerator) // q.denominator)
    return '%s%d.%0*d' % ('-' if n < 0 else '', abs(n) // 10 ** d, d, abs(n) % 10 ** d)


def main():
    spec = json.load(open(sys.argv[1]))
    G = [F(t) for t in spec['G']]
    a, b, m, h, hp = G
    H = h + hp
    rho = a * b * (a + b - 2 * m) / (4 * (a * b - m * m))
    checks = [F(72, 100) <= a <= b <= 2, 0 <= m <= a / 2, 0 <= h <= F(54, 100), h <= hp <= F(130, 100),
              h * h + rho >= F(72, 100), H * H >= b - rho]
    print('outer constraints (a<=b, m<=a/2, h<=0.54, h<=h\'<=1.30, h^2+rho>=0.72, H^2>=b-rho):', checks)
    assert all(checks)
    D = max(F(0), b - H * H)
    print('H^2-b = %.9f, D = %.9f' % (float(H * H - b), float(D)))
    sh = spec['shifts']
    d72 = F(72, 100)
    C0 = C0_lb(G)
    if spec['choice'] == 1:
        n1, m1 = layer_lb(G, sh['hD'], h, d72, D)
        n2, m2 = layer_lb(G, sh['hp'], hp, d72)
        lab = 'M_D(h) + M(h\')'
    else:
        n1, m1 = layer_lb(G, sh['h'], h, d72)
        n2, m2 = layer_lb(G, sh['hpD'], hp, d72, D)
        lab = 'M(h) + M_D(h\')'
    nH, mH = layer_lb(G, sh['H'], H, b)
    AP = arb(fq(a * b - m * m)).sqrt()
    tail = arb(0)
    for n in range(1, 6):
        tail += bai_R_lb(n * H + h, b, AP) + bai_R_lb(n * H + hp, b, AP)
    for n in range(2, 7):
        tail += 2 * bai_R_lb(n * H, b, AP)
    tail += 10 * bai_R_lb(6 * H, b, AP)
    far = arb(0)
    for key, z in sh.get('far', {}).items():
        n, kind = int(key[0]), key[1:]
        L = n * H + (h if kind == 'h' else hp if kind == 'hp' else 0)
        assert kind in ('h', 'hp', 'H') and (kind != 'H' or n >= 2)
        v, md = layer_lb(G, z, L, F(0))
        assert md > F(794, 1000)
        far += 2 * v if kind == 'H' else v
    print('C0                >= %s' % lower(C0))
    print('%-17s >= %s  (min sq dist %.6f, %.6f)' % (lab, lower(n1 + n2), float(m1), float(m2)))
    print('2 M_b(H)          >= %s  (min sq dist %.6f >= b = %.6f)' % (lower(2 * nH), float(mH), float(b)))
    print('Bai tail (R(L))   >= %s' % lower(tail))
    print('far layers (expl) >= %s  (%d layers, others omitted: all their sq distances > 0.794)' % (lower(far), len(sh.get('far', {}))))
    MB = C0 + n1 + n2 + 2 * nH + tail
    Ms = C0 + n1 + n2 + 2 * nH + far
    thr = arb(fq(TH))
    print('MB(G)    >= %s   certified MB > 17.222: %s;  certified 17.222 - MB(G) <= %s'
          % (lower(MB), MB > thr, upper(thr - MB)))
    print('Mstar(G) >= %s' % lower(Ms))


if __name__ == '__main__':
    main()
