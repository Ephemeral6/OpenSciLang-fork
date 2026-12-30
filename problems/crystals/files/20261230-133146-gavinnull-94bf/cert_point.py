"""Rigorous point certificate for one 3-atom crystal (exact rationals + mpmath intervals).
Parameters x (12 floats, the parametrisation of search3.py: lattice rows
B = [[x0,0,0],[x1,x2,0],[x3,x4,x5]], atoms t0 = 0, t1 = x[6:9] B, t2 = x[9:12] B) are read
as exact binary rationals.  The program proves:
  * the exact squared successive minima a <= b of the lattice (b = smallest |v|^2 over v
    not parallel to the shortest vector u);
  * the exact smallest squared distance between distinct atoms of the whole crystal;
  * for each atom i a rigorous lower bound of W_i = sum_{x != t_i} w(|x - t_i|^2),
    w(s) = 2 s^-3 - s^-6: the sum over |x - t_i|^2 < R^2 in interval arithmetic; the
    omitted terms have s >= R^2 > 2^(-1/3), where w > 0, so they only increase W_i.
Enumeration: n = v B^-1, so |n_k| <= |v| * ||column k of B^-1||; the float bound is
enlarged by 1% and 2 (the norms are of exact rational entries, error far below that).
Usage: python cert_point.py "[x0, ..., x11]" [R]     or     python cert_point.py FILE [R]
"""
import sys, math, ast
from fractions import Fraction as Fr
import itertools
from mpmath import iv

iv.prec = 120


def main(x, R):
    x = [Fr(t) for t in x]                       # exact binary rationals
    B = [[x[0], Fr(0), Fr(0)], [x[1], x[2], Fr(0)], [x[3], x[4], x[5]]]
    vec = lambda n: [sum(n[k] * B[k][c] for k in range(3)) for c in range(3)]
    ts = [[Fr(0)] * 3, vec(x[6:9]), vec(x[9:12])]
    # inverse of the lower-triangular B (exact)
    a00, a10, a11, a20, a21, a22 = B[0][0], B[1][0], B[1][1], B[2][0], B[2][1], B[2][2]
    Bi = [[1 / a00, Fr(0), Fr(0)],
          [-a10 / (a00 * a11), 1 / a11, Fr(0)],
          [(a10 * a21 - a11 * a20) / (a00 * a11 * a22), -a21 / (a11 * a22), 1 / a22]]
    coln = [math.sqrt(sum(float(Bi[r][k]) ** 2 for r in range(3))) for k in range(3)]

    def points(rad, shift):
        """all lattice vectors v with |v + shift| <= rad (superset), as v + shift."""
        sh = [float(s) for s in shift]
        sn = math.sqrt(sum(s * s for s in sh))
        lim = [int((rad + sn) * c * 1.01) + 2 for c in coln]
        for n in itertools.product(*[range(-l, l + 1) for l in lim]):
            v = vec(n)
            yield [v[c] + shift[c] for c in range(3)]

    n2 = lambda v: v[0] * v[0] + v[1] * v[1] + v[2] * v[2]
    # successive minima (search radius sqrt(4) suffices once b < 4 is found)
    vs = sorted((n2(v), v) for v in points(2.0, [Fr(0)] * 3) if n2(v) > 0)
    a, u = vs[0]
    cross = lambda p, q: [p[1] * q[2] - p[2] * q[1], p[2] * q[0] - p[0] * q[2], p[0] * q[1] - p[1] * q[0]]
    b = next(s for s, v in vs if n2(cross(u, v)) > 0)
    assert b < 4
    # smallest squared distance between distinct atoms (radius 1 suffices: result < 1)
    dmin = min(n2(p) for i in range(3) for j in range(3)
               for p in points(1.0, [ts[j][c] - ts[i][c] for c in range(3)]) if n2(p) > 0)
    assert dmin < 1
    print(f"a = {float(a):.12f}, b = {float(b):.12f} (exact rationals; b >= 2: {b >= 2})")
    print(f"smallest squared distance = {float(dmin):.12f} (exact; > 0.735: {dmin > Fr(735, 1000)})")
    R2 = Fr(R) ** 2
    assert R2 > 1
    Ws = []
    for i in range(3):
        tot = iv.mpf(0)
        cnt = 0
        for j in range(3):
            for p in points(float(R), [ts[j][c] - ts[i][c] for c in range(3)]):
                s = n2(p)
                if s == 0 or s >= R2:
                    continue
                si = iv.mpf(s.numerator) / iv.mpf(s.denominator)
                tot += 2 / si ** 3 - 1 / si ** 6
                cnt += 1
        Ws.append(tot)
        print(f"atom {i}: {cnt} terms with s < R^2 = {R * R}; W_{i} >= {float(tot.a):.9f} (interval {tot})")
    m = (Ws[0] + Ws[1] + Ws[2]) / 3
    print(f"partial-sum average (a lower bound of W = -2E): {float(m.a):.9f}")


if __name__ == '__main__':
    arg = sys.argv[1]
    if not arg.lstrip().startswith('['):        # a file holding the list
        arg = open(arg).read()
    main(ast.literal_eval(arg), float(sys.argv[2]) if len(sys.argv) > 2 else 6.0)
