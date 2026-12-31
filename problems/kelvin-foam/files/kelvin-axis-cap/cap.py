"""Exact transverse limits needed to attain the optimal axial cap.
Python 3.9+, standard library. Keep the prior entries as sibling folders.
"""
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"kelvin-axis-sharp"))
from match import H, Jet, endpoint, contract, magnitude, span, iv, r, M
from ceiling import chord, point

D = Q("1.00008108660013138")
K = Q(".98593514514406776")
X1, X2 = Q(".506916"), Q(".506918")
W1, W2 = Q(".18175"), Q(".18185")


def prove(left, right, j, end):
    count = 0

    @lru_cache(None)
    def upper(x):
        nonlocal count
        target = D*point(x, j, Q(1), False)

        def sample(w):
            nonlocal count
            count += 1
            return point(D**3*x, w, K, True)-target+Q("1e-12")

        a, b = Q(0), end
        va, vb = sample(a), sample(b)
        stack = [(a, b, va, vb)]
        highest_sample = max(va, vb)
        bound = None
        while stack:
            a, b, va, vb = stack.pop()
            assert highest_sample < 0
            v = chord(va, vb, b-a)
            if v <= highest_sample/2:
                bound = v if bound is None else max(bound, v)
            else:
                c = (a+b)/2
                vc = sample(c)
                highest_sample = max(highest_sample, vc)
                stack.extend([(a, c, va, vc), (c, b, vc, vb)])
        return bound

    stack = [(left, right)]
    high = None
    while stack:
        l, h = stack.pop()
        b = chord(upper(l), upper(h), h-l)
        if b < 0:
            high = b if high is None else max(high, b)
        else:
            c = (l+h)/2
            stack.extend([(l, c), (c, h)])
    print(j, upper.cache_info().currsize, count, float(high))
    assert high < -Q("1e-11")


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    d, w, k = contract()
    assert magnitude(d-iv(D)) < Q("1e-16") and magnitude(k-iv(K)) < Q("1e-16")
    assert iv(W1).b < w.a <= w.b < iv(W2).a
    low, high = (k/d).sqrt(), 1/(d*k).sqrt()
    for name, v in [("min length", low), ("max length", high),
                    ("symmetric percentage", 100*(1-low))]:
        unit = 10**19
        print(name, v.a//unit, -((-v.b)//unit), "in units of 1e-17")
    assert M-low.b > high.b-M
    assert iv(".992902414891429").b < low.a <= low.b < iv(".992902414891430").a
    assert iv("1.007066661313045").b < high.a <= high.b < iv("1.007066661313046").a
    # Controls: a symmetric allowance of 0.70% fails, 0.71% suffices.
    assert low.b < iv(".993").a and low.a > iv(".9929").b
    assert high.b < iv("1.0071").a

    def F(x, v, j):
        return H(Jet(d*d*d)*x, v, Jet(k))-Jet(d)*endpoint(x, j)

    xb, wb = span(X1, X2), span(W1, W2)
    assert xb.a < (r*r).a <= (r*r).b < xb.b
    conc = F(Jet(r*r), Jet(wb, 1), 0).q
    left = F(Jet(xb, 1), Jet(wb), 1).p
    right = F(Jet(xb, 1), Jet(wb), 0).p
    print("Local signs", conc.b/M, left.a/M, right.b/M)
    assert conc.b < 0 and left.a > 0 and right.b < 0

    prove(Q(".36"), X1, Q(1, 3), W2)
    prove(X2, Q(".56"), Q(0), W2)
    prove(X1, Q(".711981107398511806995616")**2, Q(1, 3), W1)
    prove(Q(".711981107398511806995615")**2, X2, Q(0), W1)


if __name__ == "__main__":
    main()
