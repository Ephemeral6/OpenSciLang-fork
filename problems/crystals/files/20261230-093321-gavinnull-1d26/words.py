"""Exact check of the combinatorial facts in section 3 of Dambock's pressure.md
("Comparison of words in the two signs"), for every periodic sign word of period
p <= PMAX and separations j <= JMULT*p, plus random words of larger period.

Notation: eps_i in {+1,-1} is the hollow chosen at step i; b_i = 1[eps_i = eps_{i+1}];
m_i = (b_{i-1}+b_i)/2.  A string of j steps starting at k is 'like' iff
eps_k+...+eps_{k+j-1} = 0 mod 3.  q_{i,j} = like fraction of the j strings that
contain gap i; r_{i,j} = (1-m_i)[j even] + m_i[3|j].  rho = <|b_i - b_{i-1}|>.
Checked (exact rationals):
  (j1) q_{i,1} = r_{i,1} = 0
  (j2) q_{i,2} = r_{i,2}
  (j3) q_{i,3} <= r_{i,3} for every i, and <r_3 - q_3> = rho/2
  (j4) for j >= 4: strings whose window b_{k-1..k+j-1} is constant contribute 0, and
       (1/p) sum_S (1/j) sum_{i in S} |r_{i,j} - 1[S like]| <= #{nonconstant windows}/p <= j rho.
Usage: python3 words.py PMAX JMULT NRAND PRAND
"""
import sys
import random
from fractions import Fraction as Fr
from itertools import product


def check_word(eps, JMULT):
    p = len(eps)
    E = lambda i: eps[i % p]
    b = [1 if E(i) == E(i + 1) else 0 for i in range(p)]
    B = lambda i: b[i % p]
    m = [Fr(B(i - 1) + B(i), 2) for i in range(p)]
    rho = Fr(sum(abs(B(i) - B(i - 1)) for i in range(p)), p)
    worst4 = Fr(0)
    for j in range(1, JMULT * p + 1):
        like = [1 if sum(E(k + l) for l in range(j)) % 3 == 0 else 0 for k in range(p)]
        q = [Fr(sum(like[(i - l) % p] for l in range(j)), j) for i in range(p)]
        r = [(1 - m[i]) * (1 if j % 2 == 0 else 0) + m[i] * (1 if j % 3 == 0 else 0) for i in range(p)]
        if j == 1:
            assert all(x == 0 for x in q) and all(x == 0 for x in r), eps
        elif j == 2:
            assert q == r, eps
        elif j == 3:
            assert all(q[i] <= r[i] for i in range(p)), eps
            assert Fr(sum(r[i] - q[i] for i in range(p)), p) == rho / 2, eps
        else:
            tot = Fr(0)
            nonconst = 0
            for k in range(p):
                window = [B(k - 1 + l) for l in range(j + 1)]
                contrib = Fr(sum(abs(r[(k + l) % p] - like[k]) for l in range(j)), j)
                if len(set(window)) == 1:
                    assert contrib == 0, (eps, j, k)
                else:
                    nonconst += 1
                    assert contrib <= 1
                tot += contrib
            assert Fr(nonconst, p) <= j * rho, (eps, j)
            assert tot / p <= Fr(nonconst, p)
            if rho > 0:
                worst4 = max(worst4, tot / p / (j * rho))
    return rho, worst4


def main():
    PMAX, JMULT, NRAND, PRAND = (int(x) for x in sys.argv[1:5])
    n = 0
    w = Fr(0)
    for p in range(1, PMAX + 1):
        for eps in product((1, -1), repeat=p):
            _, w4 = check_word(list(eps), JMULT)
            w = max(w, w4)
            n += 1
    print("exhaustive: %d words, periods 1..%d, j <= %d p: all checks pass" % (n, PMAX, JMULT))
    print("  max over words/j of [string loss weight]/(j rho) = %s (must be <= 1)" % w)
    rnd = random.Random(20261230)
    w = Fr(0)
    for _ in range(NRAND):
        p = rnd.randint(PMAX + 1, PRAND)
        bias = rnd.random()
        eps = [1]
        for i in range(p - 1):  # random b-runs to get both HCP- and FCC-like stretches
            eps.append(eps[-1] if rnd.random() < bias else -eps[-1])
        _, w4 = check_word(eps, 2)
        w = max(w, w4)
    print("random: %d words, periods %d..%d, j <= 2p: all checks pass; max ratio %s" % (NRAND, PMAX + 1, PRAND, w))


if __name__ == "__main__":
    main()
