"""Independent rational cut certificates for the padded decimal bins.
No trig library or binary floating point, no imports from the other scripts.
"""
from csv import DictReader, DictWriter
from fractions import Fraction as F
from pathlib import Path
import sys


def atan_unit(q, n=21):
    terms = [F((-1)**k, (2*k+1)*q**(2*k+1)) for k in range(n+1)]
    return sorted([sum(terms[:-1]), sum(terms)])


# Machin identity. Alternating series bound pi without decimal input.
p, q = atan_unit(5), atan_unit(239)
PI = 16*p[0]-4*q[1], 16*p[1]-4*q[0]
assert F(314159, 100000) < PI[0] < PI[1] < F(314160, 100000)


def cos_small(x):
    # x in [0, pi/2]. Terms decrease after the quadratic term.
    assert 0 <= x < 2
    term = s = F(1)
    for k in range(1, 10):
        term *= -x*x/((2*k-1)*2*k)
        s += term
    return s, s+term*(-x*x)/(19*20)


def minus_cos(deg):
    # cos(180-deg), positive on (90,180). Bound both endpoints.
    assert 90 < deg < 180
    l, h = [(180-deg)*v/180 for v in PI]
    return cos_small(h)[0], cos_small(l)[1]


def certify(rows, side, target, alpha):
    # On the reflected (or original) lower side, the necessary event is
    # nu <= t. Then cos(z) - alpha >= (1-alpha*cos(z))*cos(t)
    # whenever the true e >= alpha. Count even the boundary as eligible.
    mirror = side == "high"
    t = 360-target if mirror else target
    A, B = minus_cos(t)
    n = j = k = 0
    for r in rows:
        c = int(r["count"])
        if c == 0:
            continue
        l, h = F(r["lo"]), F(r["hi"])
        if r["axis"] == "e":
            n += c * (l-F(5, 1000) < alpha)
        else:
            z = (360-h if mirror else l)-F(1, 2)
            if z >= 180:
                continue
            if z <= 90:
                j += c  # Conservative even if the inequality fails
                continue
            L, H = minus_cos(z)
            # A <= -cos(t) <= B, L <= -cos(z) <= H.
            lo = A-H-alpha+alpha*L*A
            hi = B-L-alpha+alpha*H*B
            if hi >= 0:
                j += c
                if lo < 0:
                    k += c
    assert n+j < 16000
    return dict(side=side, target=str(target), alpha=str(alpha), lower_e=n,
                possible_E=j, interval_ambiguous=k, upper_count=n+j, deficit=16000-n-j)


def main(folder):
    with (folder/"bins.csv").open() as f:
        rows = list(DictReader(f))
    for key in ("e", "E_deg"):
        assert sum(int(r["count"]) for r in rows if r["axis"] == key) == 100000
    # Fixed cuts taken from the floating point search. Their validity does
    # not require optimality of that search.
    out = [certify(rows, s, F(t), F(a)) for s, t, a in [
        ("low", "162.1", ".2745761640"), ("low", "162.3", ".2844350954"),
        ("low", "165", ".2696466952"), ("high", "188", ".2893645611"),
        ("high", "187.8", ".2400698979"), ("high", "187", ".2647172295")]]
    with (folder/"rational.csv").open("w", newline="") as f:
        w = DictWriter(f, list(out[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(out)
    print(*out, sep="\n")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
