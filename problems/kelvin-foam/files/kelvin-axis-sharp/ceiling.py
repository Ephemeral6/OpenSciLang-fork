"""Uniform ceiling for diagonal turns, using the sibling split.py.
Python 3.9+, run with -B as described in the entry.
"""
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"kelvin-axis-split"))
from split import point  # noqa: E402

D = Q("1.00008108660013139")
alpha = Q("0.03093955784950583")


def chord(a, b, length):
    # Maximize (1-t)a + tb + 40 length^2 t(1-t) on [0,1].
    h = 40*length**2
    if abs(b-a) >= h:
        return max(a, b)
    return a+(b-a+h)**2/(4*h)


def prove(left, right, j, start=Q(0), stop=Q(1, 3), error=Q(0)):
    corners = 0

    @lru_cache(None)
    def bound(x):
        nonlocal corners
        target = D*point(x, j, Q(1), False)

        def val(w):
            nonlocal corners
            corners += 1
            return point(D**3*x, w, 1-alpha*(1-3*w), True)-target+error

        a, b = start, stop
        va, vb = val(a), val(b)
        stack = [(a, b, va, vb)]
        high = max(va, vb)
        worst = None
        while stack:
            lo, hi, vl, vh = stack.pop()
            assert high < 0
            v = chord(vl, vh, hi-lo)
            if v <= high/2:
                worst = v if worst is None else max(worst, v)
            else:
                m = (lo+hi)/2
                vm = val(m)
                high = max(high, vm)
                stack.extend([(lo, m, vl, vm), (m, hi, vm, vh)])
        return worst

    stack = [(left, right)]
    peak = None
    while stack:
        a, b = stack.pop()
        v = chord(bound(a), bound(b), b-a)
        if v < 0:
            peak = v if peak is None else max(peak, v)
        else:
            m = (a+b)/2
            stack.extend([(a, m), (m, b)])
    print("j", j, "x nodes", bound.cache_info().currsize,
          "points", corners, "certified F upper", float(peak))
    assert peak < 0


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    assert chord(-1, -1, Q(1)) == 9  # Both endpoints negative is insufficient.
    assert chord(-1, -2, Q(1, 10)) == -1
    prove(Q(".36"), Q(".711981107398511806995616")**2, Q(1, 3))
    prove(Q(".711981107398511806995615")**2, Q(".56"), Q(0))
