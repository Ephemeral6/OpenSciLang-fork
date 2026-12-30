"""Certified constants for the vertical and distant-layer steps (python-flint arb balls).

Physical units: layer side a in [0.96,0.99], adjacent gaps h in [0.76,0.83]; layers j steps
apart are at height z in [0.76 j, 0.83 j].  Unit-lattice variables: Z = z/a.
  gamma1 : lower bound of d^2/dz^2 U(w,z) for adjacent layers (z=h)       [Damböck (V1): >115]
  S_B    : upper bound of sum_{j>=2} j^2 B_j, B_j >= -U_zz(s0,z), s0 in {0,+-w} [Damböck (F): <51]
  S_H    : upper bound of sum_{j>=2} j^2 H_j, H_j >= ||Hess_s U(s,z)|| for ALL s (global)
  Dmin, Dtail : St2 quantities, cD = Dmin - Dtail                        [Damböck (St2): >1e-4]
Run: python3 vert.py
"""
import sys
from flint import arb
from lj_layers import (PI, A1, KH0, F, dF, dterms, dF_abs_upper, ring, Nform, classes,
                       ring_tail, Q, ival)

RC = 10
CL = classes(RC)
KN = {N: KH0 * arb(N).sqrt() for N in CL}
ALO, AHI = Q(96, 100), Q(99, 100)
HLO, HHI = Q(76, 100), Q(83, 100)


def abs_sum(s, n, Zlo, kpow=0, phase_filter=None):
    """Upper bound of sum_{k != 0} K^kpow |d^n F_s(K,Z)| uniformly for Z >= Zlo.
    phase_filter(m,n) -> bool restricts the explicit rings; the tail ignores it (upper bound)."""
    tot = arb(0)
    for N, ks in CL.items():
        cnt = len(ks) if phase_filter is None else sum(1 for (m, n) in ks if phase_filter(m, n))
        if cnt:
            K = KN[N]
            tot += cnt * K ** kpow * dF_abs_upper(s, n, K, K, Zlo)
    maxdeg = max(t - 1 for c, p, t in dterms(s, n)) + kpow + 1

    def fr(r):
        Kmin, Kmax = SQ32 * r * KH0, r * KH0
        return 6 * r * Kmax ** kpow * dF_abs_upper(s, n, Kmin, Kmax, Zlo)
    tot += ring_tail(RC, fr, maxdeg, SQ32 * KH0 * Zlo)
    return tot


SQ32 = arb(3).sqrt() / 2


def Pn_hollow(s, n, Z):
    """d^n/dZ^n P_s(w,Z) truncated at ring RC (k=0 included); returns (value, tail bound)."""
    val = dF(s, n, 0, Z)
    for N, ks in CL.items():
        cs = sum((arb(1) if (m + n) % 3 == 0 else Q(-1, 2)) for (m, n) in ks)
        if cs != 0:
            val += cs * dF(s, n, KN[N], Z)
    return val / A1


def tail_rings(s, n, Zlo):
    maxdeg = max(t - 1 for c, p, t in dterms(s, n)) + 1

    def fr(r):
        return 6 * r * dF_abs_upper(s, n, SQ32 * r * KH0, r * KH0, Zlo)
    return ring_tail(RC, fr, maxdeg, SQ32 * KH0 * Zlo) / A1


def gamma1(nZ=400, na=60):
    """min over a in [.96,.99], h=aZ in [.76,.83] of U_zz(w,h) = a^-14 P6'' - 2 a^-8 P3''."""
    Zmin, Zmax = HLO / AHI, HHI / ALO
    best = None
    for i in range(nZ):
        lo = Zmin + (Zmax - Zmin) * i / nZ
        hi = Zmin + (Zmax - Zmin) * (i + 1) / nZ
        I = ival(lo, hi)
        c = (lo + hi) / 2
        r = (hi - lo) / 2
        tl2 = {s: tail_rings(s, 2, lo) for s in (6, 3)}
        tl3 = {s: tail_rings(s, 3, lo) for s in (6, 3)}
        P2 = {}
        for s in (6, 3):
            mid = Pn_hollow(s, 2, c)
            der = Pn_hollow(s, 3, I) + arb(0, 1) * tl3[s].upper()
            P2[s] = mid + der * arb(0, 1) * r + arb(0, 1) * tl2[s].upper()
        a_lo = max(ALO.lower(), (HLO / hi).lower())
        a_hi = min(AHI.upper(), (HHI / lo).upper())
        for j in range(na):
            al = arb(a_lo) + (arb(a_hi) - arb(a_lo)) * j / na
            ah = arb(a_lo) + (arb(a_hi) - arb(a_lo)) * (j + 1) / na
            aa = ival(al, ah)
            v = aa ** -14 * P2[6] - 2 * aa ** -8 * P2[3]
            lb = v.lower()
            best = lb if best is None or lb < best else best
    return best


def Hj_sharp(j, nsub=12):
    """||Hess_s U(s,z)||_op for all s and z >= 0.76 j, a in [0.96,0.99].
    e^T Hess e = -sum c_k cos(k.s) (k.e)^2 and every N-group is invariant under the 60-degree
    rotation, so sum_{k in group} (k.e)^2 = |group| K^2 / 2.  |c_k| <= max(a^-12 F6, 2 a^-6 F3)
    (difference of two positive numbers), each decreasing in Z = z/a >= 0.76 j / a."""
    best = arb(0)
    for i in range(nsub):
        al = ALO + (AHI - ALO) * i / nsub
        ah = ALO + (AHI - ALO) * (i + 1) / nsub
        Zlo = Q(76, 100) * j / ah
        tot = arb(0)
        for N, ks in CL.items():
            K = KN[N]
            t6 = (al ** -12 * F(6, K, Zlo)).upper()
            t3 = (2 * al ** -6 * F(3, K, Zlo)).upper()
            tot += len(ks) * K ** 2 / 2 * arb(max(t6, t3))

        def fr(r):
            Kmin, Kmax = SQ32 * r * KH0, r * KH0
            return 6 * r * Kmax ** 2 / 2 * (al ** -12 * dF_abs_upper(6, 0, Kmin, Kmax, Zlo)
                                            + 2 * al ** -6 * dF_abs_upper(3, 0, Kmin, Kmax, Zlo))
        tot += ring_tail(RC, fr, 5 + 2 + 1, SQ32 * KH0 * Zlo)
        v = (al ** -2 * tot / A1).upper()
        best = arb(max(best.upper(), v))
    return best


def SH_sharp(J=12):
    SH = arb(0)
    rows = []
    for j in range(2, J + 1):
        Hj = Hj_sharp(j)
        SH += j * j * Hj
        rows.append((j, Hj.upper()))
    # j > J: with Z_J = 0.76 J/0.99 the bound for H_j is at most the (cruder) all-a bound at
    # Z_J times exp(-2 pi (Z - Z_J)), as in SB_SH.
    ZJ = Q(76, 100) * J / AHI
    x = (-2 * PI * Q(76, 100) / AHI).exp()
    geo = arb(J + 1) ** 2 * x / (1 - x * (arb(J + 2) / (J + 1)) ** 2)
    SH += geo * ALO ** -2 * (ALO ** -12 * abs_sum(6, 0, ZJ, 2) + 2 * ALO ** -6 * abs_sum(3, 0, ZJ, 2)) / A1
    return SH, rows


def SB_SH(J=40):
    """S_B = sum_{j>=2} j^2 B_j and S_H = sum_{j>=2} j^2 H_j (upper bounds)."""
    piA = PI / (A1 * ALO ** 2)  # max of pi/A over a
    SB, SH = arb(0), arb(0)
    rows = []
    for j in range(2, J + 1):
        z = Q(76, 100) * j
        Zlo = z / AHI
        Mpp = piA * (22 * z ** -12 - 20 * z ** -6)        # lower bound of zero mode U_zz
        assert (22 * z ** -12 - 20 * z ** -6).upper() < 0
        four = (ALO ** -14 * abs_sum(6, 2, Zlo) + 2 * ALO ** -8 * abs_sum(3, 2, Zlo)) / A1
        Bj = -Mpp + four
        Hj = ALO ** -2 * (ALO ** -12 * abs_sum(6, 0, Zlo, 2) + 2 * ALO ** -6 * abs_sum(3, 0, Zlo, 2)) / A1
        SB += j * j * Bj
        SH += j * j * Hj
        if j <= 6:
            rows.append((j, Bj.upper(), Hj.upper()))
    # j > J: zero mode <= piA*20*(0.76 j)^-6, sum_{j>J} j^-4 <= 1/(3 (J)^3) (integral bound);
    # Fourier parts decay at least like exp(-2 pi (Z - Z_J)) with Z = 0.76 j / 0.99.
    SB += piA * 20 * Q(76, 100) ** -6 / (3 * arb(J) ** 3)
    ZJ = Q(76, 100) * J / AHI
    x = (-2 * PI * Q(76, 100) / AHI).exp()
    geo = arb(J + 1) ** 2 * x / (1 - x * (arb(J + 2) / (J + 1)) ** 2)
    SB += geo * (ALO ** -14 * abs_sum(6, 2, ZJ) + 2 * ALO ** -8 * abs_sum(3, 2, ZJ)) / A1
    SH += geo * ALO ** -2 * (ALO ** -12 * abs_sum(6, 0, ZJ, 2) + 2 * ALO ** -6 * abs_sum(3, 0, ZJ, 2)) / A1
    return SB, SH, rows


def st2(nZ=40, na=12, J=40):
    """min_{z in [1.52,1.66]} D(z) and sum_{j>=3} (j-1) sup_{z>=0.76j} |D(z)|."""
    nonzero = lambda m, n: (m + n) % 3 != 0
    Zmin, Zmax = Q(152, 100) / AHI, Q(166, 100) / ALO
    best = None
    for i in range(nZ):
        lo = Zmin + (Zmax - Zmin) * i / nZ
        hi = Zmin + (Zmax - Zmin) * (i + 1) / nZ
        I = ival(lo, hi)
        c = (lo + hi) / 2
        r = (hi - lo) / 2
        Ds = {}
        for s in (6, 3):
            mid = arb(0)
            der = arb(0)
            for N, ks in CL.items():
                cnt = sum(1 for (m, n) in ks if nonzero(m, n))
                if cnt:
                    mid += cnt * F(s, KN[N], c)
                    der += cnt * dF(s, 1, KN[N], I)
            mid += arb(0, 1) * tail_rings(s, 0, lo).upper() * A1
            der += arb(0, 1) * tail_rings(s, 1, lo).upper() * A1
            Ds[s] = Q(-3, 2) * (mid + der * arb(0, 1) * r) / A1
        a_lo = max(ALO.lower(), (Q(152, 100) / hi).lower())
        a_hi = min(AHI.upper(), (Q(166, 100) / lo).upper())
        for j in range(na):
            al = arb(a_lo) + (arb(a_hi) - arb(a_lo)) * j / na
            ah = arb(a_lo) + (arb(a_hi) - arb(a_lo)) * (j + 1) / na
            aa = ival(al, ah)
            v = aa ** -12 * Ds[6] - 2 * aa ** -6 * Ds[3]
            lb = v.lower()
            best = lb if best is None or lb < best else best
    tail = arb(0)
    for j in range(3, J + 1):
        Zlo = Q(76, 100) * j / AHI
        tail += (j - 1) * Q(3, 2) * (ALO ** -12 * abs_sum(6, 0, Zlo, 0, nonzero)
                                     + 2 * ALO ** -6 * abs_sum(3, 0, Zlo, 0, nonzero)) / A1
    ZJ = Q(76, 100) * J / AHI
    x = (-2 * PI * Q(76, 100) / AHI).exp()
    geo = arb(J) * x / (1 - x * arb(J + 1) / J)
    tail += geo * Q(3, 2) * (ALO ** -12 * abs_sum(6, 0, ZJ) + 2 * ALO ** -6 * abs_sum(3, 0, ZJ)) / A1
    return best, tail


if __name__ == '__main__':
    mode = sys.argv[1] if len(sys.argv) > 1 else 'all'
    if mode in ('all', 'g'):
        g = gamma1()
        print('gamma1 (min U_zz(w,h), adjacent layers) >=', g)
    if mode in ('all', 'b'):
        SB, SH, rows = SB_SH()
        for j, b, h in rows:
            print('  j=%d  B_j <= %s  H_j <= %s' % (j, b, h))
        print('S_B = sum j^2 B_j <=', SB.upper())
        print('S_H = sum j^2 H_j <=', SH.upper(), '(crude: sum of K^2 (|F6 a^-12|+2|F3 a^-6|))')
        SH2, rows2 = SH_sharp()
        for j, h in rows2[:4]:
            print('  j=%d  H_j (sharp) <= %s' % (j, h))
        print('S_H (sharp: ring identity, max of the two terms, a split in 12) <=', SH2.upper())
    if mode in ('all', 'd'):
        dmin, dtail = st2()
        print('St2: min D on [1.52,1.66] >=', dmin, ' tail <=', dtail.upper(),
              ' c_D >=', (arb(dmin) - dtail).lower())
