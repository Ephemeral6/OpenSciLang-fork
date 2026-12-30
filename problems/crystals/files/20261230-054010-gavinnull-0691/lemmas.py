"""Lemmas A and B (exact rational arithmetic, Fractions only).
Lattice L with lambda_1 = 1, reduced basis v1, v2, v3 (|v_i| = lambda_i),
b = |v2|^2, c = |v3|^2, f = v1.v2 (0 <= f <= 1/2).  R = E3^2/E6.
Packing: points pairwise >= 1 apart, so #{x != 0 : |x| <= r} <= (2r+1)^3 - 1 and,
by Abel summation, sum_{|x| >= r0} |x|^-6 <= S(r0) = 6 int_{r0}^oo ((2r+1)^3-1) r^-7 dr.
  (A) b >= 4: R <= (2 + S(2))^2 / 2.
  (B) b < 4, c >= 25/4: R <= (Y3 + S(5/2))^2 / Y6, Y_s sums over the plane lattice
      Zv1 + Zv2 (Gram [[1, f], [f, b]]); 2-D branch and bound over (b, f)."""
from fractions import Fraction as Fr

RSTAR = Fr(17222, 1000)


def S3(r0):
    r0 = Fr(r0)
    return 6 * (Fr(8, 3) / r0 ** 3 + Fr(12, 4) / r0 ** 4 + Fr(6, 5) / r0 ** 5)


def lemma_a():
    v = (2 + S3(2)) ** 2 / 2
    return v


M = 10
T2 = Fr(45, 100)
MS = [(m1, m2) for m1 in range(-M, M + 1) for m2 in range(-M, M + 1) if (m1, m2) != (0, 0)]


def isqrt_lo(x):
    """rational lower bound of sqrt(x), x > 0 rational."""
    from math import isqrt
    k = 10 ** 6
    return Fr(isqrt(int(x * k * k)), k)


def box2(b0, b1, f0, f1):
    # certify [[1 - T2, f], [f, b - T2]] > 0 on the box
    if not ((1 - T2) * (b0 - T2) - max(f0 * f0, f1 * f1) > 0):
        return None
    y3 = Fr(0)
    y6 = Fr(0)
    for m1, m2 in MS:
        qs = [m1 * m1 + 2 * f * m1 * m2 + b * m2 * m2 for b in (b0, b1) for f in (f0, f1)]
        qn, qx = min(qs), max(qs)
        y3 += 1 / qn ** 3
        y6 += 1 / qx ** 6
    # plane points with |m|_inf > M have |x|^2 >= T2 (M+1)^2 = rho2
    rho2 = T2 * (M + 1) ** 2
    rho = isqrt_lo(rho2)
    tail = 6 / rho2 ** 2 + Fr(24, 5) / (rho2 ** 2 * rho)
    y3 += tail
    return (y3 + S3(Fr(5, 2))) ** 2 / y6


def lemma_b():
    todo = [(1 + Fr(i, 4), 1 + Fr(i + 1, 4), Fr(j, 4), Fr(j + 1, 4)) for i in range(12) for j in range(2)]
    n_eval = n_pass = 0
    worst = Fr(0)
    while todo:
        b0, b1, f0, f1 = todo.pop()
        n_eval += 1
        v = box2(b0, b1, f0, f1)
        if v is not None and v < RSTAR:
            n_pass += 1
            worst = max(worst, v)
            continue
        if b1 - b0 >= 2 * (f1 - f0):
            bm = (b0 + b1) / 2
            todo += [(b0, bm, f0, f1), (bm, b1, f0, f1)]
        else:
            fm = (f0 + f1) / 2
            todo += [(b0, b1, f0, fm), (b0, b1, fm, f1)]
    return n_eval, n_pass, worst


if __name__ == '__main__':
    a = lemma_a()
    print('S(2)   =', S3(2), '=', float(S3(2)))
    print('S(5/2) =', S3(Fr(5, 2)), '=', float(S3(Fr(5, 2))))
    print('(A) bound R <=', a, '=', float(a), ' < 17.222:', a < RSTAR)
    ne, npass, w = lemma_b()
    print('(B) boxes evaluated', ne, 'passed', npass, 'max bound', float(w), ' < 17.222:', w < RSTAR)
