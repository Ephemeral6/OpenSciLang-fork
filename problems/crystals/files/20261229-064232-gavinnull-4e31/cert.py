"""Exact certification of exact-contact two-stars (no floating point in any verdict).

Input: a JSON line from search.py (k and parameter vector z).  The floats are
only used to choose rational parameters:
  common c_i : u_i = tan(t_i/2) rounded to a rational  ->  c = (r cos, r sin, 1/2),
               r = sqrt(3)/2, cos = (1-u^2)/(1+u^2), sin = 2u/(1+u^2)
  private a  : stereographic (p, q) from the north pole, rounded
               ->  a = (2p, 2q, p^2+q^2-1)/(1+p^2+q^2)
  private b  : from the south pole  ->  b = y + (2p, 2q, 1-p^2-q^2)/(1+p^2+q^2).
So |c| = |c-y| = |a-x| = |b-y| = 1 hold exactly.  Coordinates lie in Q(sqrt3);
every squared distance is alpha + beta*sqrt3 with alpha, beta rational and every
comparison is decided by the exact sign rule.

Checks:
  (1) the 23 designated distances are exactly 1;
  (2) no other point is at distance exactly 1 from x or from y
      (so both degrees are exactly 12 and the common count is exactly k);
  (3) every other pair has squared distance >= LB^2, LB the printed rational.
usage: python cert.py FILE.jsonl K DEN LB [OUT.json]
(the best line of K is certified; OUT.json receives the rational parameters)
"""
import sys, json, math
from fractions import Fraction as F


class Q3:
    """alpha + beta*sqrt(3), alpha, beta rational."""
    __slots__ = ("a", "b")

    def __init__(self, a, b=0):
        self.a = F(a); self.b = F(b)

    def __add__(s, o):
        o = o if isinstance(o, Q3) else Q3(o)
        return Q3(s.a + o.a, s.b + o.b)

    def __sub__(s, o):
        o = o if isinstance(o, Q3) else Q3(o)
        return Q3(s.a - o.a, s.b - o.b)

    def __mul__(s, o):
        o = o if isinstance(o, Q3) else Q3(o)
        return Q3(s.a * o.a + 3 * s.b * o.b, s.a * o.b + s.b * o.a)

    def sign(s):
        a, b = s.a, s.b
        if a >= 0 and b >= 0:
            return 0 if (a == 0 and b == 0) else 1
        if a <= 0 and b <= 0:
            return -1
        # opposite signs: compare a^2 with 3 b^2
        d = a * a - 3 * b * b
        if d == 0:
            return 0  # impossible unless a = b = 0 (sqrt3 irrational)
        return (1 if a > 0 else -1) if d > 0 else (1 if b > 0 else -1)

    def is_one(s):
        return s.a == 1 and s.b == 0

    def __float__(s):
        return float(s.a) + float(s.b) * math.sqrt(3)


def rat(v, den):
    return F(round(v * den), den)


def params(k, z, den):
    """Rational parameters: u_i for commons, (p, q) for A (north chart), B (south chart)."""
    n = 11 - k
    t = z[:k]
    va = [z[k + 3 * i:k + 3 * i + 3] for i in range(n)]
    vb = [z[k + 3 * n + 3 * i:k + 3 * n + 3 * i + 3] for i in range(n)]
    U = [rat(math.tan(ti / 2), den) for ti in t]

    def pq(v, pole):
        nv = math.sqrt(sum(c * c for c in v)); w = [c / nv for c in v]
        return (rat(w[0] / (1 - pole * w[2]), den), rat(w[1] / (1 - pole * w[2]), den))
    return U, [pq(v, 1) for v in va], [pq(v, -1) for v in vb]


def build(U, PA, PB):
    half_r3 = Q3(0, F(1, 2))
    P = [(Q3(0), Q3(0), Q3(0)), (Q3(0), Q3(0), Q3(1))]
    for u in U:
        cs = (1 - u * u) / (1 + u * u); sn = 2 * u / (1 + u * u)
        P.append((half_r3 * cs, half_r3 * sn, Q3(F(1, 2))))

    def sph(p, q, off, pole):
        # inverse stereographic chart from the pole (0,0,pole), pole = +1 or -1;
        # A points have z <= 1/2 and B points z - 1 >= -1/2, so the chart is regular
        s = 1 + p * p + q * q
        return (Q3(2 * p / s), Q3(2 * q / s), Q3(pole * (p * p + q * q - 1) / s + off))
    for p, q in PA:
        P.append(sph(p, q, 0, 1))
    for p, q in PB:
        P.append(sph(p, q, 1, -1))
    return P


def d2(p, q):
    return sum(((p[i] - q[i]) * (p[i] - q[i]) for i in range(3)), Q3(0))


def main():
    fn, k, den, lb = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), F(sys.argv[4])
    best = None
    for line in open(fn):
        d = json.loads(line)
        if d["k"] == k and (best is None or d["m"] > best["m"]):
            best = d
    n = 11 - k
    U, PA, PB = params(k, best["z"], den)
    if len(sys.argv) > 5:  # save the rational witness for the independent checker
        with open(sys.argv[5], "w") as f:
            json.dump(dict(k=k, lb=str(lb), U=[str(u) for u in U],
                           A=[[str(p), str(q)] for p, q in PA],
                           B=[[str(p), str(q)] for p, q in PB]), f, indent=0)
    P = build(U, PA, PB)
    M = len(P)
    X, Y = 0, 1
    C = set(range(2, 2 + k)); A = set(range(2 + k, 2 + k + n)); B = set(range(2 + k + n, M))
    desig = {(X, Y)} | {(X, c) for c in C} | {(Y, c) for c in C} | {(X, a) for a in A} | {(Y, b) for b in B}
    lb2 = lb * lb
    ok = True; mn = None; nunit_x = nunit_y = 0; worst = None; cmin = 9.0
    for i in range(M):
        for j in range(i + 1, M):
            D = d2(P[i], P[j])
            if (i, j) in desig:
                if not D.is_one():
                    ok = False; print("designated pair not unit", i, j)
                continue
            if i in (X, Y) and D.is_one():
                ok = False; print("extra unit neighbour", i, j)
            if i in (X, Y) and (D - F(36, 25)).sign() < 0:
                # non-designated centre distances >= 6/5: the witness also refutes
                # the windowed form for every window (r-, r+) with r+ <= 6/5
                ok = False; print("centre distance below 6/5", i, j, float(D) ** 0.5)
            if i in (X, Y):
                cmin = min(cmin, float(D) ** 0.5)
            if (D - lb2).sign() < 0:
                ok = False; print("pair below bound", i, j, float(D) ** 0.5)
            f = float(D) ** 0.5
            if mn is None or f < mn:
                mn = f; worst = (i, j)
    for j in range(M):
        if j != X and d2(P[X], P[j]).is_one():
            nunit_x += 1
        if j != Y and d2(P[Y], P[j]).is_one():
            nunit_y += 1
    ncom = sum(1 for j in range(2, M) if d2(P[X], P[j]).is_one() and d2(P[Y], P[j]).is_one())
    print("k=%d points=%d float_opt=%.10f den=%d" % (k, M, best["m"], den))
    print("exact unit neighbours: x=%d y=%d common=%d" % (nunit_x, nunit_y, ncom))
    print("float min non-designated distance of rational witness = %.10f at %s" % (mn, worst))
    print("float min non-designated distance to a centre = %.6f (certified >= 6/5)" % cmin)
    print("certified: every non-designated pair >= %s : %s" % (lb, ok and nunit_x == 12 and nunit_y == 12 and ncom == k))


if __name__ == "__main__":
    main()
