"""Independent check of a witness written by cert.py, using mpmath interval
arithmetic (outward rounding, 200 bits) instead of exact Q(sqrt3) arithmetic.
Designated unit distances are exact by the parametrisation (|c|=|c-y|=1 since
c = (sqrt3/2 cos, sqrt3/2 sin, 1/2); stereographic images are unit vectors);
here they are only checked to contain 1.  Everything else is decided by
intervals: every non-designated pair must have d^2 > LB^2, and every
non-designated distance to a centre must exclude 1 and have d^2 > (6/5)^2.
usage: python cert2.py WITNESS.json"""
import sys, json
from fractions import Fraction as F
from mpmath import iv, mp
iv.prec = 200

W = json.load(open(sys.argv[1]))
k = W["k"]; lb = F(W["lb"])
q = lambda s: iv.mpf(F(s).numerator) / iv.mpf(F(s).denominator)
r3h = iv.sqrt(iv.mpf(3)) / 2
P = [(iv.mpf(0), iv.mpf(0), iv.mpf(0)), (iv.mpf(0), iv.mpf(0), iv.mpf(1))]
for u in W["U"]:
    u = q(u); s = 1 + u * u
    P.append((r3h * (1 - u * u) / s, r3h * 2 * u / s, iv.mpf(1) / 2))
for pole, off, key in ((1, 0, "A"), (-1, 1, "B")):
    for a, b in W[key]:
        a = q(a); b = q(b); s = 1 + a * a + b * b
        P.append((2 * a / s, 2 * b / s, pole * (a * a + b * b - 1) / s + off))
n = 11 - k; M = len(P)
C = range(2, 2 + k); A = range(2 + k, 2 + k + n); B = range(2 + k + n, M)
des = {(0, 1)} | {(0, c) for c in C} | {(1, c) for c in C} | {(0, a) for a in A} | {(1, b) for b in B}
LB2 = q(str(lb * lb)); C2 = q("36/25")
ok = True; low = None
for i in range(M):
    for j in range(i + 1, M):
        d2 = sum(((P[i][t] - P[j][t]) ** 2 for t in range(3)), iv.mpf(0))
        if (i, j) in des:
            ok &= bool(1 in d2)
            continue
        ok &= bool(d2.a > LB2.b)
        if i in (0, 1):
            ok &= bool(not (1 in d2))
            ok &= bool(d2.a > C2.b)
        low = d2.a if low is None or d2.a < low else low
# display rounded down to 12 decimals, so it is a valid lower bound
print("k=%d points=%d  all checks pass: %s  (min non-designated d^2 >= %s)"
      % (k, M, ok, mp.nstr(mp.floor(mp.mpf(low) * 10 ** 12) / 10 ** 12, 12)))
