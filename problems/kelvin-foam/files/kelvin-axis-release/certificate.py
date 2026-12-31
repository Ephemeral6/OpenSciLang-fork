"""Certificate for kelvin-axis-release. Python 3.9+, standard library only.
Run in a checkout with the preceding entry's intervals.py available.
"""
from fractions import Fraction as Q
from math import comb, lcm
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"kelvin-axis-barrier"))
from intervals import Box, along  # noqa: E402

N = 48
D = Q("1.000273806028826")
S = Q("1.732050807568877")
guard = Q(1, 10**6)


def crossing():
    c = Box("0.711981107398511806995615", "0.711981107398511806995616")
    a, b = Q("1.00027380602882577"), Q("1.00027380602882579")
    assert S*S < 3 < (S+Q(1, 10**15))**2
    assert max(abs(D-a), abs(D-b)) < Q(1, 10**14)
    for d, w in [(a, Box("0.11000531316308498484")),
                 (b, Box("0.11000531316308492590"))]:
        R = c*Box(d**3).sqrt()
        F = along(R, w)-d*along(c, Box(0))
        slope = 2*along(R, w, True)/(1-3*w)
        if d == a:
            assert F.l > 0
        else:
            # A tangent in p bounds the whole segment of length 1/12.
            assert F.h+max(abs(slope.l), abs(slope.h))/12 < 0
        print("Tested", d, "F endpoints", float(F.l), float(F.h),
              "slope abs bound", float(max(abs(slope.l), abs(slope.h))))


def add(a, b):
    c = [0]*max(len(a), len(b))
    for i, v in enumerate(a):
        c[i] += v
    for i, v in enumerate(b):
        c[i] += v
    return c


def mul(a, b):
    c = [0]*(len(a)+len(b)-1)
    for i, u in enumerate(a):
        for j, v in enumerate(b):
            c[i+j] += u*v
    return c


def power(a, b, n):
    return [comb(n, i)*a**(n-i)*b**i for i in range(n+1)]


def moments():
    # Polynomials are coefficient lists in ascending degree.
    L = [[2], [2, 2]]
    for _ in range(2, N+1):
        L.append(add(mul([2, 2], L[-1]), mul([-1, 6, -9], L[-2])))
    for n in range(N+1):
        coord = add(mul([8*3**n], power(1, 1, n)),
                    mul([4*6**n], power(1, -1, n)))
        diag = add(L[n], mul([2], power(3, -1, n)))
        yield [Q(c, 6**n) for c in add(coord, mul([6*S*2**n], diag))]


def bernstein(poly, a, b):
    # Coefficients in degree N on [a,b]. Horner substitution w=a+(b-a)y.
    den = lcm(a.denominator, b.denominator)
    low, step = int(a*den), int((b-a)*den)
    scale = lcm(*(c.denominator for c in poly))
    sub = [int(poly[-1]*scale)]
    for coeff in reversed(poly[:-1]):
        scale *= den
        sub = mul(sub, [low, step])
        sub[0] += int(coeff*scale)
    ratios = [Q(v, comb(N, j)) for j, v in enumerate(sub)]
    m = lcm(*(v.denominator for v in ratios))
    ints = [int(m*v) for v in ratios]
    return [Q(sum(comb(i, j)*v for j, v in enumerate(ints) if j <= i),
              scale*m) for i in range(N+1)]


def tensor(terms):
    # Exact outer products. Clear denominators before the dense loops.
    scale = 1
    packed = []
    for xs, ws in terms:
        a = lcm(*(x.denominator for x in xs))
        b = lcm(*(w.denominator for w in ws))
        scale = lcm(scale, a*b)
        packed.append(([int(x*a) for x in xs], [int(w*b) for w in ws], a*b))
    table = [[0]*(N+1) for _ in range(N+1)]
    for xs, ws, denom in packed:
        for row, x in zip(table, xs):
            y = x*(scale//denom)
            for j, w in enumerate(ws):
                row[j] += y*w
    return Q(min(map(min, table)), scale), Q(max(map(max, table)), scale)


def test(name, x0, x1, lo, hi, endpoint, slope, direction, polys):
    # H(d^(3/2)*r,w)-d H(r,endpoint), or twice its x derivative.
    one = [Q(1)]*(N+1)
    terms = []
    if not slope:
        terms.append(([(1-D)*(12+24*S)]*(N+1), one))
    for n in range(1, N+1):
        a = Q(comb(2*n, n), (2*n-1)*4**n)
        degree = n-1 if slope else n
        factor = 2*n*a if slope else -a
        wpoly = bernstein(polys[n], lo, hi)
        end = sum(v*endpoint**i for i, v in enumerate(polys[n]))
        for stretch, coeff, row in [(D**3, factor*(D**3 if slope else 1), wpoly),
                                    (Q(1), -D*factor*end, one)]:
            xs = bernstein(power(1, -stretch, degree), x0, x1)
            terms.append(([v*coeff for v in xs], row))
    low, high = tensor(terms)
    print(name, float(low), float(high))
    assert (low > guard if direction > 0 else high < -guard)


def main():
    if not __debug__:
        raise RuntimeError("Run without -O")
    crossing()
    # Independent interior checks on the basis conversion, including a
    # polynomial with positive endpoint values and a negative interior.
    neg = bernstein([1, -8, 8], Q(0), Q(1))
    assert neg[0] == neg[-1] == 1 and min(neg) < 0
    polys = list(moments())
    assert polys[0] == [12+24*S] and polys[1] == [8+16*S, 0]
    for n, poly in enumerate(polys):
        # w = 1/9 gives sqrt(8w(1-w)) = 8/9.
        row = bernstein(poly, Q(0), Q(1, 3))
        interior = sum(comb(N, j)*v*2**(N-j) for j, v in enumerate(row))/3**N
        assert interior == (8*Q(5, 9)**n+4*Q(8, 9)**n
                            +6*S*(Q(2, 27)**n+Q(2, 3)**n+2*Q(26, 27)**n))
        assert poly[0] == 8*Q(1, 2)**n+4+12*S*(1+Q(1, 3)**n)
        assert sum(v*Q(1, 3)**j for j, v in enumerate(poly)) == (
            12*Q(2, 3)**n+6*S*(int(n == 0)+3*Q(8, 9)**n))
    assert 120*Q(16, 25)**N/Q(9, 25)+Q(1, 10**9) < guard
    test("left derivative", Q(".36"), Q(".508"), Q(0), Q(1, 3),
         Q(1, 3), True, 1, polys)
    test("right derivative", Q(".506"), Q(".56"), Q(".03"), Q(1, 3),
         Q(0), True, -1, polys)
    test("right value", Q(".506"), Q(".56"), Q(0), Q(".03"),
         Q(0), False, -1, polys)


if __name__ == "__main__":
    main()
