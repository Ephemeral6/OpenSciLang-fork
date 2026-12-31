"""Whole-rectangle bounds for a volume-preserving split-transverse path.
Python 3.9+, standard library and the sibling kelvin-axis-barrier utility.
"""
from fractions import Fraction as Q
from functools import lru_cache
from math import isqrt
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"kelvin-axis-barrier"))
from intervals import Box, root3  # noqa: E402

d = Q("1.000082")
scale = 10**22


def rt(v, up):
    assert v >= 0
    return Q(isqrt(v.numerator*scale**2//v.denominator)+int(up), scale)


def point(X, w, k, up):
    # Upper or lower H with the two opposite radical signs combined.
    t = X/k
    u = (1-w+X*k+t*w)/2
    v = w+t*(1-w)
    z = (v+2*X*k)/3
    b = (2-w+t*(1+w))/3
    c = 8*w*(1-w)*(1-t)**2/9
    pair = rt(2*(b+rt(b*b-c, up)), up)
    return 8*rt(u, up)+4*rt(v, up)+6*rt(Q(3), up)*(pair+2*rt(z, up))


@lru_cache(None)
def target(x, j):
    return d*point(x, j, Q(1), False)


def certify(left, right, j):
    @lru_cache(None)
    def excess(x, w):
        return point(x*d**3, w, Q(".97") + Q(".09")*w, True)-target(x, j)

    stack = [(left, right, Q(0), Q(1, 3))]
    leaves = 0
    highest = None
    while stack:
        a, b, lo, hi = stack.pop()
        vals = [excess(x, w) for x in (a, b) for w in (lo, hi)]
        assert max(vals) < 0
        bound = max(vals)+10*((b-a)**2+(hi-lo)**2)
        if bound < 0:
            leaves += 1
            highest = bound if highest is None else max(highest, bound)
        elif b-a >= hi-lo:
            m = (a+b)/2
            stack.extend([(a, m, lo, hi), (m, b, lo, hi)])
        else:
            m = (lo+hi)/2
            stack.extend([(a, b, lo, m), (a, b, m, hi)])
    print("endpoint", j, "leaves", leaves, "distinct corners",
          excess.cache_info().currsize, "upper bound", float(highest))


def hessian():
    # At w=1/3, k=1 use individual projection squares v(w).
    # Rows hold weight, v, v', v'', and squared projection on (1,-1,0)/sqrt(2).
    r = Box("0.711981107398511806995615", "0.711981107398511806995616")
    X = r*r
    w = Q(1, 3)
    L = (Box(8*w*(1-w))).sqrt()
    Lp = 4*(1-2*w)/L
    Lpp = (-8-Lp*Lp)/L
    rows = [(8, w, Q(-1, 2), 0, Q(1, 2)), (4, w, 1, 0, 0),
            (12*root3, w/3, Q(1, 3), 0, Q(2, 3))]
    for sign in (-1, 1):
        rows.append((6*root3, (2-w+sign*L)/3, (sign*Lp-1)/3, sign*Lpp/3, 0))
    A = B = C = Box(0)
    for weight, v, vp, vpp, m in rows:
        n = 1-v-m
        y = (v+X*(1-v)).sqrt()
        yw, yk = (1-X)*vp, X*(m-n)
        # yw and yk are derivatives of the radicand.
        def term(z, p, q):
            return weight*(z/(2*y)-p*q/(4*y*y*y))
        A += term((1-X)*vpp, yw, yw)
        B += term(X*vp, yw, yk)
        C += term(2*X*n, yk, yk)
    det = A*C-B*B
    print("Hww, Hwk, Hkk, determinant", *(float(i.l) for i in (A, B, C, det)))
    assert A.l > Q(".26") and det.l > Q("1.70")


def main():
    if not __debug__:
        raise RuntimeError("Run without -O")
    hessian()
    assert Q(".506917097292411") < Q(".711981107398511806995615")**2
    assert Q(".711981107398511806995616")**2 < Q(".506917097292412")
    # Negative control near the switch. The same axial allowance with k=1 fails.
    x = Q(".5069170972924113")
    assert point(x*d**3, Q(".11"), Q(1), False) > d*max(
        point(x, w, Q(1), True) for w in (Q(0), Q(1, 3)))
    certify(Q(".36"), Q(".506917097292412"), Q(1, 3))
    certify(Q(".506917097292411"), Q(".56"), Q(0))


if __name__ == "__main__":
    main()
