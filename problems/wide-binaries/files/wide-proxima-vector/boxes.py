"""Rational enclosures for the invariant r dot v in pc km/s.
Ranges are rounding/reading boxes on centers, never confidence intervals.
"""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import sys

from space import write

PL, PH = F("3.14159"), F("3.14160")
K = F("149597870.7")/31557600


def tab(mode, width):
    # Integer inputs in units of the last printed digit.
    ans = []
    for signs in product((1, -1), repeat=3):
        lo, hi = F(0), F(0)
        for x, v, sign in zip([-5622, -198, -2785], [-99, 173, 187], signs):
            terms = [(x+i)*(v+j)*sign/10**8 for i, j in product([-width, width], repeat=2)]
            lo, hi = lo+min(terms), hi+max(terms)
        ans.append((mode+"_"+"".join("+" if s == 1 else "-" for s in signs), lo, hi))
    return ans


def conic(label, a, e, P, d):
    al, ah = map(F, a)  # au
    el, eh = map(F, e)
    l, h = map(F, P)  # yr
    dl, dh = d  # radians, delta = pi-E
    assert 0 < dl < dh < 1
    # For 0 < delta < 1, delta - delta^3/6 <= sin(delta) <= delta.
    lo = 2*PL**2*al**2*el*(dl-dl**3/6)*K/(648000*h)
    hi = 2*PH**2*ah**2*eh*dh*K/(648000*l)
    return label, lo, hi


def boxes():
    out = tab("half", F("0.5")) + tab("full", F(1))
    # T rounded to 1 kyr, and P, a, e rounded to printed precision.
    # delta + e sin(delta) = m = pi(2T/P-1) > 0
    ml = PL*(F(2*282500, 547500)-1)
    mh = PH*(F(2*283500, 546500)-1)
    # delta <= m and delta >= m/(1+e), then tighten its upper bound.
    dl = ml/(1+F(".505"))
    dh = mh/(1+F(".495")*(1-mh**2/6))
    out.append(conic("T3", [8650, 8750], [".495", ".505"], [546500, 547500], (dl, dh)))
    # Conservative boxes around points in wide-proxima-phase/panels.csv.
    dl = (180-F("175.927"))*PL/180
    dh = (180-F("175.906"))*PH/180
    out.append(conic("C1", [8653, 8656], [".49726", ".49747"], [547071, 547092], (dl, dh)))
    for name, lo, hi in out[-2:]:
        agree = [tag for tag, a, b in out[:-2] if lo <= b and hi >= a]
        assert agree == ["half_+-+", "full_+-+"]
        print(name, float(lo), float(hi), agree)
    return [dict(box=k, min_dot=float(l), max_dot=float(h), exact_min=str(l),
                 exact_max=str(h)) for k, l, h in out]


if __name__ == "__main__":
    write(Path(sys.argv[1])/"boxes.csv", boxes())
