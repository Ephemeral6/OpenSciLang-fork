"""All-path lower bound at the switch. Python 3.9+, standard library.
Outward integer arithmetic at 36 decimal places. No floating-point tests.
"""
from fractions import Fraction as Q
from math import isqrt

M = 10**36


class I:
    def __init__(self, lo, hi=None):
        self.a = lo
        self.b = lo if hi is None else hi
        assert self.a <= self.b

    def __add__(self, v):
        v = interval(v)
        return I(self.a+v.a, self.b+v.b)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.b, -self.a)

    def __sub__(self, v):
        return self+(-v)

    def __rsub__(self, v):
        return v+(-self)

    def __mul__(self, v):
        v = interval(v)
        p = [self.a*v.a, self.b*v.a, self.a*v.b, self.b*v.b]
        return I(min(p)//M, -((-max(p))//M))

    __rmul__ = __mul__

    def __truediv__(self, v):
        v = interval(v)
        assert v.a > 0
        return self*I(M*M//v.b, -((-M*M)//v.a))

    def __rtruediv__(self, v):
        return interval(v)/self

    def sqrt(self):
        assert self.a >= 0
        return I(isqrt(M*self.a), isqrt(M*self.b)+1)


def interval(x):
    if isinstance(x, I):
        return x
    x = Q(x)
    return I(x.numerator*M//x.denominator, -((-x.numerator*M)//x.denominator))


r = I(interval(".711981107398511806995615").a,
      interval(".711981107398511806995616").b)
d = interval("1.00008108660013138")
w = interval(".181802888884777824")
k = interval(".985935145144067761")
X = d*d*d*r*r
s = interval(3).sqrt()
baseline = 8*((1+r*r)/2).sqrt()+12*(2+r*r).sqrt()+(4+12*s)*r
normals = [(4, (1, 0, 0)), (4, (0, 1, 0)), (4, (0, 0, 1))]
normals += [(6*s, (1/s, i/s, j/s)) for i in (-1, 1) for j in (-1, 1)]


def dot(u, v):
    return sum(a*b for a, b in zip(u, v))


def lower_at(t, d=d, w=w, k=k):
    X = d*d*d*r*r
    t = interval(t)
    den = (2*(1+t*t)).sqrt()
    a, b = (1+t)/den, (1-t)/den
    g, z = (1-w).sqrt(), w.sqrt()
    axis, m, n = (a*g, b*g, z), (b, -a, 0), (a*z, b*z, -g)
    C = A = B = E = interval(0)
    for weight, normal in normals:
        u, i, j = [dot(normal, p) for p in (axis, m, n)]
        ratio = weight/(u*u+X*(k*i*i+j*j/k)).sqrt()
        C += ratio*u*u
        A += ratio*i*i
        B += ratio*i*j
        E += ratio*j*j
    determinant = A*E-B*B*(k+2+1/k)/4
    gap = C+2*X*determinant.sqrt()-d*baseline
    return Q(gap.a, M)


def prove(left, params=()):
    right = Q(1, 3)
    stack = [(left, right, lower_at(left, *params), lower_at(right, *params))]
    leaves = 0
    smallest = None
    while stack:
        a, b, va, vb = stack.pop()
        assert min(va, vb) > 0
        low = min(va, vb)-1000*(b-a)**2
        if low > 0:
            leaves += 1
            smallest = low if smallest is None else min(smallest, low)
        else:
            mid = (a+b)/2
            value = lower_at(mid, *params)
            stack.extend([(a, mid, va, value), (mid, b, value, vb)])
    print("Subintervals", leaves, "certified positive margin", float(smallest))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    assert s.a*s.a < 3*M*M < s.b*s.b
    assert (interval(-2)*I(-M, 3*M)).a == -6*M
    assert X.a > 50*M//100 and X.b < 51*M//100
    prove(Q(0))
