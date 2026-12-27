"""Rigorous lower bounds for the Lennard-Jones energy per particle of FCC and HCP.

Exact integer / Fraction arithmetic only (standard library).  Mirrors the Lean proof.
V(r) = r^-12 - 2 r^-6, every pair counted once.  With T_p = sum over difference vectors v != 0
of |v|^(-2p) (averaged over the basis sites), the energy per particle at scale s is
(s^-12 T_6 - 2 s^-6 T_3)/2 >= -T_3^2/(2 T_6).

Box: index vectors n = (i, j, k) with max(|i|,|j|,|k|) <= K.  Outside the box, if
|v_n|^2 >= m^2 / C^(1/3) with m = max|n_i| >= K+1, the tail of T_3 is at most 26 C / (3 K^3)
(the shell max|n_i| = m has 24 m^2 + 2 points and 26/m^4 <= (26/3)(1/(m-1)^3 - 1/m^3)).

FCC: v = i(1,1,0) + j(1,0,1) + k(0,1,1) (scale is free), |v|^2 = (i+j)^2+(i+k)^2+(j+k)^2 >= m^2.
HCP: a1 = (1,0,0), a2 = (1/2, sqrt3/2, 0), a3 = (0,0,c), second site (1/2, sqrt3/6, c/2); q = c^2.
  same sublattice: |v|^2 = ((2i+j)^2 + 3 j^2)/4 + q k^2            >= (3/4) m^2      (q >= 1)
  cross:           |v|^2 = (3(2i+j+1)^2 + (3j+1)^2)/12 + q (2k+1)^2/4 >= (3/4)(m-1/2)^2 (q >= 1)
  T_p = (same sum) + (cross sum).
HCP on [q1, q2]: every term is convex in q, so T_3(q) <= chord of the box sums + tail, and
T_6(q) >= sum_box [f6(q2) + 6 beta x2^-7 (q2 - q)] (tangent at q2).  The condition
chord^2 <= 2|B| (L0 + (q2-q) L1) is convex minus linear in q, so it holds on [q1, q2] once it
holds at both ends.  Last interval [q_N, inf): T_3 <= T_3(q_N), T_6 >= in-plane terms (k = 0).

Usage: python crystal_lower.py K_fcc B_fcc K_hcp B_hcp cuts.json
"""
import json
import sys
from fractions import Fraction as F

Q = 2 ** 40


def cdiv(a, b):
    return (a + b - 1) // b if b else 0


def fdiv(a, b):
    return a // b if b else 0


def tail(K, C):
    return F(26) * C / (3 * K ** 3)


def fcc_sums(K):
    s3 = s6 = 0
    for i in range(-K, K + 1):
        for j in range(-K, K + 1):
            for k in range(-K, K + 1):
                x = (i + j) ** 2 + (i + k) ** 2 + (j + k) ** 2
                s3 += cdiv(Q, x ** 3)
                s6 += fdiv(Q, x ** 6)
    return s3, s6


def fcc_bound(K):
    s3, s6 = fcc_sums(K)
    U3 = F(s3, Q) + tail(K, F(1))
    L6 = F(s6, Q)
    return U3, L6, -U3 * U3 / (2 * L6)


def hcp_x(p, r, i, j, k):
    """numerators of |v|^2 at c = p/r: same = xs/(4 r^2), cross = xc/(12 r^2)."""
    xs = r * r * ((2 * i + j) ** 2 + 3 * j * j) + 4 * p * p * k * k
    xc = r * r * (3 * (2 * i + j + 1) ** 2 + (3 * j + 1) ** 2) + 3 * p * p * (2 * k + 1) ** 2
    return xs, xc


def hcp_s3(K, p, r):  # upper box sum of T_3 times Q
    s, Ds, Dc = 0, 4 * r * r, 12 * r * r
    for i in range(-K, K + 1):
        for j in range(-K, K + 1):
            for k in range(-K, K + 1):
                xs, xc = hcp_x(p, r, i, j, k)
                s += cdiv(Q * Ds ** 3, xs ** 3) + cdiv(Q * Dc ** 3, xc ** 3)
    return s


def hcp_s6(K, p, r):  # lower box sum of T_6 times Q
    s, Ds, Dc = 0, 4 * r * r, 12 * r * r
    for i in range(-K, K + 1):
        for j in range(-K, K + 1):
            for k in range(-K, K + 1):
                xs, xc = hcp_x(p, r, i, j, k)
                s += fdiv(Q * Ds ** 6, xs ** 6) + fdiv(Q * Dc ** 6, xc ** 6)
    return s


def hcp_s7(K, p, r):  # lower box sum of sum 6 beta |v|^-14 times Q (beta = d|v|^2/dq)
    s, Ds, Dc = 0, 4 * r * r, 12 * r * r
    for i in range(-K, K + 1):
        for j in range(-K, K + 1):
            for k in range(-K, K + 1):
                xs, xc = hcp_x(p, r, i, j, k)
                s += fdiv(Q * 6 * k * k * Ds ** 7, xs ** 7)
                s += fdiv(Q * 3 * (2 * k + 1) ** 2 * Dc ** 7, 2 * xc ** 7)
    return s


def hcp_s6inf(K):  # lower box sum of the in-plane same-sublattice part of T_6, times Q
    s = 0
    for i in range(-K, K + 1):
        for j in range(-K, K + 1):
            s += fdiv(Q * 4 ** 6, ((2 * i + j) ** 2 + 3 * j * j) ** 6)
    return s


def hcp_tail(K):
    M = K + 1
    Cs = F(4, 3) ** 3
    Cc = Cs * F(2 * M, 2 * M - 1) ** 6
    return tail(K, Cs + Cc)


def hcp_check(K, B, cuts, log=print):
    """B > 0: claim energy >= -B for every c >= cuts[0].  Returns the worst margin found."""
    tl = hcp_tail(K)
    U = {}
    for c in cuts:
        U[c] = F(hcp_s3(K, c.numerator, c.denominator), Q) + tl
    ok = True
    for c1, c2 in zip(cuts, cuts[1:]):
        q1, q2 = c1 * c1, c2 * c2
        L0 = F(hcp_s6(K, c2.numerator, c2.denominator), Q)
        L1 = F(hcp_s7(K, c2.numerator, c2.denominator), Q)
        e1 = -U[c1] ** 2 / (2 * (L0 + (q2 - q1) * L1))
        e2 = -U[c2] ** 2 / (2 * L0)
        good = e1 >= -B and e2 >= -B
        ok &= good
        log(f"  c/a in [{c1}, {c2}]: endpoint values {float(e1):.9f}, {float(e2):.9f}  {'ok' if good else 'FAIL'}")
    Linf = F(hcp_s6inf(K), Q)
    einf = -U[cuts[-1]] ** 2 / (2 * Linf)
    good = einf >= -B
    ok &= good
    log(f"  c/a >= {cuts[-1]}: {float(einf):.9f}  {'ok' if good else 'FAIL'}")
    return ok


if __name__ == '__main__':
    Kf, Bf, Kh, Bh = int(sys.argv[1]), F(sys.argv[2]), int(sys.argv[3]), F(sys.argv[4])
    cuts = [F(c) for c in json.load(open(sys.argv[5]))]
    U3, L6, e = fcc_bound(Kf)
    print(f"FCC K={Kf}: T3 <= {float(U3):.12f}, T6 >= {float(L6):.12f}, energy >= {float(e):.12f}")
    print(f"FCC claim energy >= -{Bf} ({float(-Bf)}): {e >= -Bf}")
    print(f"HCP K={Kh}, {len(cuts) - 1} intervals and one unbounded interval, c/a >= {cuts[0]}:")
    okh = hcp_check(Kh, Bh, cuts)
    print(f"HCP claim energy >= -{Bh} ({float(-Bh)}) for every c/a >= {cuts[0]}: {okh}")
    # sanity check (not part of the proof): box sums without the tail, near the known optimum
    s3, s6 = fcc_sums(Kf)
    print(f"control, FCC box only (no tail, not a bound): {float(-F(s3, Q) ** 2 / (2 * F(s6, Q))):.6f}")
    c = F(1632763, 1000000)
    a3 = F(hcp_s3(Kh, c.numerator, c.denominator), Q)
    a6 = F(hcp_s6(Kh, c.numerator, c.denominator), Q)
    print(f"control, HCP c/a = {float(c)} box only (no tail, not a bound): {float(-a3 * a3 / (2 * a6)):.6f}")
    # negative control: the same FCC sums do not certify a bound 1e-4 higher
    U3, L6, e = fcc_bound(Kf)
    print(f"negative control, FCC claim -{Bf - F(1, 10000)}: {e >= -(Bf - F(1, 10000))}")
