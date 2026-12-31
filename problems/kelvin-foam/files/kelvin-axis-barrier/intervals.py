"""Rational enclosures of two local changes and a minimax area penalty.
Uses Python 3.9+ standard library. All endpoints and tests are exact.
"""
from fractions import Fraction as Q
from math import isqrt


class Box:
    def __init__(self, low, high=None):
        self.l = Q(low)
        self.h = self.l if high is None else Q(high)
        assert self.l <= self.h

    def __add__(self, other):
        b = box(other)
        return Box(self.l+b.l, self.h+b.h)

    __radd__ = __add__

    def __neg__(self):
        return Box(-self.h, -self.l)

    def __sub__(self, other):
        return self+(-other)

    def __rsub__(self, other):
        return other+(-self)

    def __mul__(self, other):
        b = box(other)
        values = [x*y for x in (self.l, self.h) for y in (b.l, b.h)]
        return Box(min(values), max(values))

    __rmul__ = __mul__

    def __truediv__(self, other):
        b = box(other)
        assert b.l > 0
        return self*Box(1/b.h, 1/b.l)

    def __rtruediv__(self, other):
        return box(other)/self

    def sqrt(self):
        scale = 10**55

        def lower(v):
            return isqrt(v.numerator*scale**2//v.denominator)
        return Box(Q(lower(self.l), scale), Q(lower(self.h)+1, scale))


def box(v):
    return v if isinstance(v, Box) else Box(v)


root3 = Box(3).sqrt()


def endpoints(r):
    m = 1-r*r

    def first(x):
        return m/(2*(r*r+m*x).sqrt())

    def second(x):
        v = r*r+m*x
        return -m*m/(4*v*v.sqrt())
    e = (8*(first(0)-first(Q(1, 2))) +
         8*root3*(first(0)-first(Q(2, 3))) +
         32*root3/3*second(Q(2, 3)))
    h = (-4*second(Q(1, 3))-9*root3*(first(Q(1, 9))-first(1))
         -8*root3/3*second(Q(1, 9)))
    return e, h


def along(r, w, derivative=False):
    m = 1-r*r
    a = (1-w)/2
    b = (8*w*(1-w)).sqrt()
    v1, v2 = (2-w+b)/3, (2-w-b)/3

    def f(x):
        return (r*r+m*x).sqrt()
    if not derivative:
        return 8*f(a)+4*f(w)+6*root3*(f(v1)+f(v2)+2*f(w/3))

    def fp(x):
        return m/(2*f(x))
    db = 4*(1-2*w)/b
    return (4*(fp(w)-fp(a))
            + 2*root3*((db-1)*fp(v1)-(db+1)*fp(v2)+2*fp(w/3)))


def change(name, digits, fun):
    denominator = 10**len(digits)
    n = int(digits)
    a, b = Q(n, denominator), Q(n+1, denominator)
    assert fun(Box(a)).l > 0 and fun(Box(b)).h < 0
    print(name, "positive at 0."+digits, "negative at 0."+str(n+1))
    return Box(a, b)


def main():
    if not __debug__:
        raise RuntimeError("Run without -O")
    # Check both directions of interval multiplication and radical rounding.
    test = Box(-5, 2)*Box(-3, 4)
    assert (test.l, test.h) == (-20, 15)
    assert root3.l**2 < 3 < root3.h**2
    def b_test(r):
        t = 1+2*r*r
        return t*t*t-36*r*r*(1+r)*(1+r)
    b = change("b slope test", "154823956086120568", b_test)
    h = change("h slope", "601482530039786781", lambda r: endpoints(r)[1])
    e = change("e slope", "747412242508460556", lambda r: endpoints(r)[0])
    c = change("H(h)-H(e)", "711981107398511806995615",
               lambda r: along(r, Box(Q(1, 3)))-along(r, Box(0)))
    assert b.h < h.l < h.h < c.l < c.h < e.l
    # Local slope signs at the crossing are opposite.
    assert endpoints(c)[0].l > 0 and endpoints(c)[1].h < 0
    w = change("dH/dw", "110811243381474170",
               lambda w: along(c, w, derivative=True))
    value = 100*(along(c, w)/along(c, Box(0))-1)
    assert Q("0.00501612725969") < value.l <= value.h < Q("0.00501612725970")
    print("Relative increase (%) strictly between 0.00501612725969 and 0.00501612725970")


if __name__ == "__main__":
    main()
