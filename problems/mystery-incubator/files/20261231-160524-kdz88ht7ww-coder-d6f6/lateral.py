"""Local audit of https://doi.org/10.1371/journal.pone.0328737
Data: S. F. Matter, https://doi.org/10.7945/1qbt-dm02 (ODC-By 1.0).
"""
from bisect import bisect_left, bisect_right
from hashlib import sha256
from io import BytesIO
from math import comb, cos, fsum, radians, sin, sqrt
from pathlib import Path
import sys
from openpyxl import load_workbook

SHA = "ad035502429ff44f4f52957c0b2ea904b695adae295d8531b72740d88b6b547c"
EPS = 1e-12


def sums(weights):
    out = [0.]
    for w in weights:
        out = [s + d for s in out for d in (-w, w)]
    return out


def flips(scores):
    """Count signed sums >= observed and |sum| >= |observed|, including ties."""
    w = [abs(x) for x in scores if abs(x) > EPS]
    t = fsum(scores)
    k = len(w) // 2
    right = sorted(sums(w[k:]))
    ge = gt = outer = 0
    for a in sums(w[:k]):
        ge += len(right) - bisect_left(right, t - a - EPS)
        gt += len(right) - bisect_right(right, t - a + EPS)
        outer += len(right) - bisect_left(right, abs(t) - a - EPS)
    n = 2 ** len(w)
    return ge, ge - gt, min(n, 2 * outer), n


def sign_tail(hits, n):
    return sum(comb(n, i) for i in range(hits, n + 1)) / 2**n


def lateral(label, scores):
    n = len(scores)
    pos = sum(x > EPS for x in scores)
    neg = sum(x < -EPS for x in scores)
    ge, equal, two, total = flips(scores)
    loo = []
    for i in range(n):
        hits, _, _, count = flips(scores[:i] + scores[i+1:])
        loo.append(hits / count)
    print(f"{label} n={n} +/-/zero={pos}/{neg}/{n-pos-neg} T={fsum(scores):.6f} "
          f"p+={ge}/{total}={ge/total:.8g} equal={equal} p2={two}/{total}={two/total:.8g} "
          f"strict={(ge-equal)/total:.8g} mid={(ge-equal/2)/total:.8g} LOO=[{min(loo):.6g},{max(loo):.6g}] "
          f"sign(drop/loss/win)={sign_tail(pos,pos+neg):.6g}/"
          f"{sign_tail(pos,n):.6g}/{sign_tail(n-neg,n):.6g}")


def north(a):
    return sin(radians(a)) if a % 180 else 0.


def main(path):
    data = Path(path).read_bytes()
    if sha256(data).hexdigest() != SHA:
        sys.exit("SHA-256 mismatch")
    print("SHA-256 OK", SHA)
    book = load_workbook(BytesIO(data), read_only=True, data_only=True)
    rows = list(book["Data"].iter_rows(min_row=5, max_row=31, min_col=4,
                                       max_col=8, values_only=True))
    book.close()
    triples = [r for r in rows if None not in r[:3]]
    ds, ows, dn = zip(*(r[:3] for r in triples))
    cold, fall = [[(r[2], r[4]) for r in triples if r[3] == group and r[4] is not None]
                  for group in ("Cold", "Fall")]
    pre, post = zip(*cold)
    if (len(triples), len(cold), len(fall)) != (23, 10, 4):
        sys.exit("Unexpected sample sizes")
    tests = [("3DS", ds, 5.403, -1), ("OWS", ows, 5.961, -1),
             ("3DN", dn, 6.142, -1), ("cold-pre", pre, 4.199, -1),
             ("cold-post", post, 3.291, 1)]
    print("group n printed u0 u90 u270 expected_deg pole_u")
    for name, angles, printed, direction in tests:
        scale = sqrt(2 / len(angles))
        u0 = scale * fsum(cos(radians(a)) for a in angles)
        u90 = scale * fsum(map(north, angles))
        print(name, len(angles), f"{printed:.3f} {u0:.6f} {u90:.6f} {-u90:.6f}",
              180 - direction * 90, f"{direction*u90:.6f}")
        if round(u0, 3) != printed:
            sys.exit("Printed value mismatch")
    for name, angles, _, direction in tests:
        lateral(name, [direction * north(a) for a in angles])
    lateral("3DS-all", [-north(r[0]) for r in rows])
    for label, pairs in (("cold", cold), ("fall", fall)):
        lateral(label + "-change", [north(b) - north(a) for a, b in pairs])


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "44558g16s.xlsx")

