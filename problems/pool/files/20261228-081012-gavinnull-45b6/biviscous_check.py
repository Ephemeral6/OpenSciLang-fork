"""Independent check of series-parallel bi-viscous networks.

Link law: Talon & Hansen, Front. Phys. 7:225 (2020), Eq. (1), with g = -grad p >= 0:
  q = alpha*g                         if q <= qc
  q = beta*g + (1 - beta/alpha)*qc    if q >= qc
Series branch: same Q in every link, branch drop P(Q) = sum_i g_i(Q).
Parallel branches: same P, Q_total = sum_b Q_b(P).
Exact arithmetic with Fraction; float cross-check by solving Eq. (1) with brentq.
"""
import random
from fractions import Fraction as F
from scipy.optimize import brentq


def g_of_q(Q, qc, a, b):
    # inverse of Eq. (1) for one link
    return Q / a if Q <= qc else (Q - (1 - b / a) * qc) / b


def branch_P(Q, qcs, a, b):
    return sum(g_of_q(Q, c, a, b) for c in qcs)


def branch_Q(P, qcs, a, b):
    # P(Q) is piecewise linear and increasing; invert exactly
    lo = F(0)
    for c in sorted(set(qcs)) + [None]:
        if c is None or branch_P(c, qcs, a, b) >= P:
            # linear on [lo, c]: P(Q) = s*Q + t
            hi = c if c is not None else lo + 1
            p0, p1 = branch_P(lo, qcs, a, b), branch_P(hi, qcs, a, b)
            s = (p1 - p0) / (hi - lo)
            return lo + (P - p0) / s
        lo = c


def total_Q(P, branches, a, b):
    return sum(branch_Q(P, br, a, b) for br in branches)


def q_link(g, qc, a, b):
    # forward Eq. (1), g >= 0
    return a * g if a * g <= qc else b * g + (1 - b / a) * qc


def branch_Q_float(P, qcs, a, b):
    # independent route: find Q with sum of g_i = P, each g_i from q_link(g_i)=Q by brentq
    def resid(Q):
        return sum(brentq(lambda g: q_link(g, c, a, b) - Q, 0, 1e6) for c in qcs) - P
    return brentq(resid, 0, 1e6, xtol=1e-14)


def main():
    a, b = F(1), F(2)
    A = [[1, 1], [3, 3]]
    B = [[1, 3], [1, 3]]
    print("Example alpha=1 beta=2, thresholds histogram {1:2, 3:2}")
    for P in [F(1), F(2), F(3), F(4), F(5), F(6), F(8)]:
        qa, qb = total_Q(P, A, a, b), total_Q(P, B, a, b)
        fa = sum(branch_Q_float(float(P), br, 1.0, 2.0) for br in A)
        fb = sum(branch_Q_float(float(P), br, 1.0, 2.0) for br in B)
        print(f"  P={P}: Q_segregated={qa} ({fa:.12f})  Q_mixed={qb} ({fb:.12f})  diff={qa - qb}")
    # within-branch permutation
    random.seed(1)
    bad_perm = 0
    for _ in range(2000):
        n = random.randint(1, 6)
        qcs = [F(random.randint(1, 20), random.randint(1, 4)) for _ in range(n)]
        a2 = F(random.randint(1, 5)); b2 = F(random.randint(1, 10), random.randint(1, 3))
        P = F(random.randint(1, 400), 7)
        perm = qcs[:]; random.shuffle(perm)
        if branch_Q(P, qcs, a2, b2) != branch_Q(P, perm, a2, b2):
            bad_perm += 1
    print("within-branch permutation mismatches (2000 random cases):", bad_perm)
    # cross-branch redistribution, equal branch lengths
    changed = low_bad = high_bad = 0
    sign = {}
    for trial in range(1000):
        nb, nl = random.randint(2, 4), random.randint(2, 4)
        pool = [F(random.randint(1, 30), random.randint(1, 3)) for _ in range(nb * nl)]
        a2 = F(1); b2 = random.choice([F(1, 3), F(1, 2), F(2), F(5)])
        X = [pool[i * nl:(i + 1) * nl] for i in range(nb)]
        sp = sorted(pool)
        Y = [sp[i * nl:(i + 1) * nl] for i in range(nb)]  # segregated assignment
        Pmin = min(min(branch_P(min(br), br, a2, b2) for br in X), min(branch_P(min(br), br, a2, b2) for br in Y))
        Pmax = max(max(branch_P(max(br), br, a2, b2) for br in X), max(branch_P(max(br), br, a2, b2) for br in Y))
        if total_Q(Pmin / 2, X, a2, b2) != total_Q(Pmin / 2, Y, a2, b2):
            low_bad += 1
        if total_Q(Pmax * 2, X, a2, b2) != total_Q(Pmax * 2, Y, a2, b2):
            high_bad += 1
        diffs = [total_Q(Pmin + (Pmax - Pmin) * k / 20, Y, a2, b2) - total_Q(Pmin + (Pmax - Pmin) * k / 20, X, a2, b2) for k in range(1, 20)]
        if any(d != 0 for d in diffs):
            changed += 1
        key = "beta>alpha" if b2 > a2 else "beta<alpha"
        s = sign.setdefault(key, [0, 0, 0])
        s[0] += any(d > 0 for d in diffs); s[1] += any(d < 0 for d in diffs); s[2] += 1
    print("cross-branch random trials: 1000; changed at some intermediate P:", changed)
    print("  mismatches at P below all thresholds:", low_bad, "; above all thresholds:", high_bad)
    print("  segregated-minus-random sign counts [any>0, any<0, n]:", sign)


main()
