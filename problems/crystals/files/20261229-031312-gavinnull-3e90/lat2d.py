"""Rigorous energies per atom of 2D lattices for V(r) = r^-12 - 2 r^-6 (each pair once).

E = (1/2) min_a [a^-12 Z(12) - 2 a^-6 Z(6)] = -Z(6)^2 / (2 Z(12)),  Z(s) = sum_{p != 0} |p|^-s
for the lattice with nearest-neighbour distance 1. Lattice zeta functions (arb balls):
  triangular: Z(2t) = 6 zeta(t) L(t, chi_-3),  L(t, chi_-3) = 3^-t (zeta(t,1/3) - zeta(t,2/3))
  square:     Z(2t) = 4 zeta(t) beta(t),       beta(t) = 4^-t (zeta(t,1/4) - zeta(t,3/4))
  honeycomb (per atom, nn distance 1): the honeycomb is the triangular lattice T_1 minus one coset of
  sqrt(3) T_1; by symmetry the two non-zero cosets have equal sums, so Z_hc(s) = Z_T(s) (1 + 3^-s/2) / 2.
"""
from flint import arb, ctx

ctx.prec = 200


def hurwitz(s, a):
    return arb(s).zeta(arb(a))


def ztri(s):
    t = arb(s) / 2
    L = (hurwitz(t, arb(1) / 3) - hurwitz(t, arb(2) / 3)) / arb(3) ** t
    return 6 * t.zeta() * L


def zsq(s):
    t = arb(s) / 2
    b = (hurwitz(t, arb(1) / 4) - hurwitz(t, arb(3) / 4)) / arb(4) ** t
    return 4 * t.zeta() * b


def zhc(s):
    return ztri(s) * (1 + arb(3) ** (-arb(s) / 2)) / 2


def energy(Z):
    z6, z12 = Z(6), Z(12)
    a = (z12 / z6) ** (arb(1) / 6)
    return -z6 * z6 / (2 * z12), a, z6, z12


if __name__ == "__main__":
    for name, Z in [("triangular", ztri), ("square", zsq), ("honeycomb", zhc)]:
        e, a, z6, z12 = energy(Z)
        print(f"{name:10s} E = {e.str(15, radius=True)}  a_opt = {a.str(12)}  Z6 = {z6.str(12)}  Z12 = {z12.str(12)}")
    # De Luca-Friesecke (3.7) terms per atom for the optimal triangular lattice, bond range [alpha, beta]
    # with a in [alpha, beta] and beta < a sqrt(3): 3 bonds per atom; P, chi, mu are o(N).
    e, a, z6, z12 = energy(ztri)
    Va = a ** -12 - 2 * a ** -6
    print(f"DLF terms per atom (triangular, a_opt): -#E/N = -3, E_el/N = 3(V(a)+1) = {(3 * (Va + 1)).str(12)},"
          f"  E_nbond/N = E - 3 V(a) = {(e - 3 * Va).str(12)},  V(a) = {Va.str(12)}")
    # Betermin-De Luca-Petrache (B): V <= -1 + eps' near sqrt(2); for 12-6, V(sqrt 2) = 1/64 - 2/8 exactly
    from fractions import Fraction
    v2 = Fraction(1, 64) - Fraction(2, 8)
    print(f"BDP (B) at r = sqrt(2): V = {v2} = {float(v2):.6f}, so eps' >= 1 + V(sqrt 2) = {1 + v2} = {float(1 + v2):.6f}")
    # direct-sum control for the triangular lattice (float, radius 400)
    import math
    s6 = s12 = 0.0
    M = 400
    for m in range(-M, M + 1):
        for n in range(-M, M + 1):
            q = m * m + m * n + n * n
            if q == 0 or q > M * M:
                continue
            s6 += q ** -3
            s12 += q ** -6
    print("control direct sum |p|<=400 (no tail): Z6 =", s6, " Z12 =", s12, " E =", -s6 * s6 / (2 * s12))
