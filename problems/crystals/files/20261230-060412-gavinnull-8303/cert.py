"""Rigorous lower bound of the decoupled small-gap majorant M* at one point.

M*(G) = C0 + max(MD(h) + M(h'), M(h) + MD(h')) + 2 M_b(H)
        + sum_{n>=1} [M(nH+h) + M(nH+h')] + 2 sum_{n>=2} M_b(nH)
(notation of mstar.py).  Every layer maximum is bounded below by its value at
one explicit admissible shift; sums are truncated to a window, and every
omitted term has squared distance > 1 where w(s) = 2 s^-3 - s^-6 > 0, so the
truncation is a lower bound.  Layers at height >= 1 that are not evaluated
are dropped (their maxima are > 0 for the same reason).
Arithmetic: parameters and shifts are exact rationals (Fraction); squared
distances are exact; admissibility (s >= 0.72, s >= b, 4 s_z >= D) is checked
exactly; w(s) and the sums use Arb balls (python-flint), and only the lower
endpoint is used.
Usage: python3 cert.py spec.json   (point and shifts in the JSON file)
"""
from fractions import Fraction as Fr
import sys

import flint
from flint import arb, fmpq

flint.ctx.prec = 200
K = 12                      # window |i|,|j| <= K around the nearest point


def F(x):
    return Fr(x)


def sqd(G, al, be, L2):
    a, b, m = G
    return a * al * al + b * be * be + 2 * m * al * be + L2


def layer_lb(G, L2, z, smin):
    """Exact admissibility check and Arb lower bound of C(z, L) = sum_y w(|y-z|^2+L^2)."""
    a, b, m = G
    x, y = z
    tot = arb(0)
    smallest = None
    for i in range(-K, K + 2):
        for j in range(-K, K + 2):
            s = sqd(G, Fr(i) - x, Fr(j) - y, L2)
            if s < smin:
                raise ValueError("inadmissible shift: s = %s < %s" % (float(s), float(smin)))
            if smallest is None or s < smallest:
                smallest = s
            t = arb(fmpq(s.numerator, s.denominator))
            tot += 2 / t ** 3 - 1 / t ** 6
    return tot, smallest


def omitted_ok(G):
    """Outside the window max(|alpha|,|beta|) >= K, so s >= (A^2/b) K^2 > 1."""
    a, b, m = G
    A2 = a * b - m * m
    return A2 / b * K * K > 1


def C0_lb(G):
    a, b, m = G
    tot = arb(0)
    for i in range(-K, K + 1):
        for j in range(-K, K + 1):
            if i == 0 and j == 0:
                continue
            s = sqd(G, Fr(i), Fr(j), Fr(0))
            assert s > 1 or s >= a          # all in-plane squared lengths >= a > 0.8
            t = arb(fmpq(s.numerator, s.denominator))
            tot += 2 / t ** 3 - 1 / t ** 6
    return tot


def sz(G, z):
    x, y = z
    return sqd(G, x - Fr(1, 2), y - Fr(1, 2), Fr(0))


def D_empty(G, L2, D, t=Fr(1, 5)):
    """Exact proof that no admissible shift (s >= 0.72) has 4 s_z >= D.
    Take z in [0,1]^2.  If max(|x-1/2|,|y-1/2|) >= t, some corner of the unit
    square is at offsets (e1,e2) with |e1|,|e2| <= 1/2 and one of them <= 1/2-t,
    so (a <= b, m >= 0) s <= b(1/4+(1/2-t)^2) + m(1/2-t) + L^2 < 0.72.
    Otherwise s_z < t^2 (a+b+2m), so 4 s_z < D."""
    a, b, m = G
    c = Fr(1, 2) - t
    return b * (Fr(1, 4) + c * c) + m * c + L2 < Fr(72, 100) and 4 * t * t * (a + b + 2 * m) <= D


def run(P, Z, out=print):
    a, b, m, h, k = [F(v) for v in P]
    G = (a, b, m)
    H = h + k
    assert Fr(72, 100) <= a <= b <= 2 and 0 <= m <= a / 2
    assert 0 <= h <= Fr(54, 100) and h <= k <= Fr(130, 100)
    rho = a * b * (a + b - 2 * m) / (4 * (a * b - m * m))
    assert h * h + rho >= Fr(72, 100) and H * H >= b - rho
    assert omitted_ok(G) and (a * b - m * m) / b * K * K > b
    D = max(Fr(0), b - H * H)
    out("point (a,b,m,h,h') = %s" % ([str(v) for v in (a, b, m, h, k)],))
    out("H^2 - b = %.6f, D = %.6f" % (float(H * H - b), float(D)))
    smin = Fr(72, 100)
    c0 = C0_lb(G)
    vals = {}
    for name, L, sm, key in (("M(h)", h, smin, "p"), ("MD(h)", h, smin, "pD"),
                             ("M(h')", k, smin, "q"), ("MD(h')", k, smin, "qD"),
                             ("M_b(H)", H, b, "H")):
        if key not in Z:
            if key in ("pD", "qD") and D_empty(G, L * L, D):
                out("%-7s D-restricted admissible set is empty (exact check, t = 1/5)" % name)
                vals[key] = "empty"
            else:
                out("%-7s no shift given (none admissible on the search grid); not used" % name)
                vals[key] = None
            continue
        z = Z[key]
        if key in ("pD", "qD"):
            assert 4 * sz(G, z) >= D, "D-condition fails"
        v, smallest = layer_lb(G, L * L, z, sm)
        vals[key] = v
        out("%-7s z=(%s, %s)  lower bound %s  (min s = %.5f)" % (name, z[0], z[1], v.str(12, radius=False), float(smallest)))
    cands = [vals["pD"] + vals["q"]] if isinstance(vals["pD"], arb) else []
    cands += [vals["p"] + vals["qD"]] if isinstance(vals["qD"], arb) else []
    pair = max(cands, key=lambda t: t.lower()) if cands else None
    rest = arb(0)
    for n in range(1, 4):
        for L, sm, wt, key in ((n * H + h, smin, 1, "h%d" % n), (n * H + k, smin, 1, "k%d" % n),
                               ((n + 1) * H, b, 2, "H%d" % (n + 1))):
            z = Z.get(key, Z["H"] if key.startswith("H") else Z["p"])
            v, _ = layer_lb(G, L * L, z, sm)
            rest += wt * v
    nod = c0 + vals["p"] + vals["q"] + 2 * vals["H"] + rest
    thr = arb(fmpq(17222, 1000))
    out("C0 lower bound      %s" % c0.str(12, radius=False))
    pstr = pair.str(12, radius=False) if pair is not None else "unavailable"
    out("pair lower bound    %s   (without D: M(h)+M(h') >= %s)" % (pstr, (vals["p"] + vals["q"]).str(12, radius=False)))
    out("2 M_b(H) lower bd   %s" % (2 * vals["H"]).str(12, radius=False))
    out("layers n=1..3 (lb)  %s" % rest.str(12, radius=False))
    total = None
    if pair is not None:
        total = c0 + pair + 2 * vals["H"] + rest
        out("M* (with D-coupling) lower bound    %.9f   exceeds 17.222: %s" % (float(total.lower()), total.lower() > thr))
    elif vals["pD"] == "empty" and vals["qD"] == "empty":
        out("M* (with D-coupling) = -infinity: both D-restricted sets are empty")
    else:
        out("M* (with D-coupling) lower bound    unavailable")
    out("M0 (no coupling)     lower bound    %.9f   exceeds 17.222: %s" % (float(nod.lower()), nod.lower() > thr))
    return total


if __name__ == "__main__":
    import json
    spec = json.load(open(sys.argv[1]))
    P = spec["point"]
    Z = {k: (Fr(v[0]), Fr(v[1])) for k, v in spec["shifts"].items()}
    run(P, Z)
