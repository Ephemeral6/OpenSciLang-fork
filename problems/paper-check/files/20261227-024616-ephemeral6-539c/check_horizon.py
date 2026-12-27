"""Horizon positions in Nagasaki, Phys. Rev. D 100, 066032 (2019).
Root-finds f(r)=0 (Eq. 6) and Delta_ra=0 (Eq. 28) directly, compares with the
closed forms (22), (29) and with the printed values.  Requires numpy; high
precision via the standard-library decimal module (50 digits).
Usage: python check_horizon.py
"""
import numpy as np
from decimal import Decimal as D, getcontext

getcontext().prec = 50
PI = D("3.14159265358979323846264338327950288419716939937511")


class mp:  # tiny shim so the code below reads like mpmath
    pi = PI
    mpf = staticmethod(lambda x: D(repr(x)) if isinstance(x, float) else D(x))
    sqrt = staticmethod(lambda x: D(x).sqrt())
    @staticmethod
    def nstr(x, n):
        return format(float(x), ".%dg" % n)


def largest_real_root(coeffs_r):
    """coeffs in powers of r (highest first); return largest positive real root,
    polished with mpmath Newton."""
    roots = np.roots([float(c) for c in coeffs_r])
    real = [r.real for r in roots if abs(r.imag) < 1e-9 * max(1, abs(r)) and r.real > 0]
    r0 = max(real)
    cs = [mp.mpf(c) for c in coeffs_r]
    deg = len(cs) - 1
    x = mp.mpf(float(r0))
    for _ in range(60):  # Newton polish in 50-digit decimal arithmetic
        p = sum(c * x ** (deg - i) for i, c in enumerate(cs))
        dp = sum(c * (deg - i) * x ** (deg - i - 1) for i, c in enumerate(cs[:-1]))
        step = p / dp
        x -= step
        if abs(step) < D("1e-45"):
            break
    return x


def zh_schw_root(rm, power=2):
    # r^2 f(r) = r^4 + r^2 - rm^power = 0
    return 1 / largest_real_root([1, 0, 1, 0, -(mp.mpf(rm) ** power)])


def zh_schw_closed(rm):  # Eq. (22)
    rm = mp.mpf(rm)
    return mp.sqrt((1 + mp.sqrt(1 + 4 * rm ** 2)) / (2 * rm ** 2))


def zh_kerr_root(m, a):
    # (r^2 + a^2)(r^2 + 1) - 2m = r^4 + (1 + a^2) r^2 + a^2 - 2m
    a, m = mp.mpf(a), mp.mpf(m)
    return 1 / largest_real_root([1, 0, 1 + a * a, 0, a * a - 2 * m])


def zh_kerr_closed(m, a, k8=8):  # Eq. (29); k8 lets us inject an error
    m, a = mp.mpf(m), mp.mpf(a)
    num = 1 + a ** 2 + mp.sqrt((1 + a ** 2) ** 2 + k8 * m - 4 * a ** 2)
    return mp.sqrt(num / (4 * m - 2 * a ** 2))


def classify(z, v, approx=False):
    z = float(z)
    if abs(z - v) <= 0.0005 + 1e-12:
        return "rounds to printed value"
    if not approx and v <= z < v + 0.001:
        return "matches by truncation only (rounding gives %.3f)" % round(z, 3)
    return "MISMATCH"


def main():
    res = {}
    print("== Claim A: Eq. (22), Sect. II ==")
    for rm, v in [(10, 0.324), (90, 0.105)]:
        zr, zc = zh_schw_root(rm), zh_schw_closed(rm)
        c = classify(zr, v)
        res[("A", rm)] = c
        print(f"r_m={rm}: root {mp.nstr(zr, 12)}  closed {mp.nstr(zc, 12)}  "
              f"|diff|={mp.nstr(abs(zr - zc), 3)}  printed {v}: {c}")
        print(f"   large-mass approx r_m^(-1/2) = {rm ** -0.5:.6f}")
    print("\n== Claim B: Eq. (29), Sect. III.B, m = 1e5 ==")
    for a, v in [(0.0, 0.047), (0.05, 0.047)]:
        zr, zc = zh_kerr_root(1e5, a), zh_kerr_closed(1e5, a)
        c = classify(zr, v, approx=True)
        res[("B", a)] = c
        print(f"a={a}: root {mp.nstr(zr, 12)}  closed {mp.nstr(zc, 12)}  "
              f"|diff|={mp.nstr(abs(zr - zc), 3)}  printed ~{v}: {c}")
    dz = zh_kerr_root(1e5, 0.05) - zh_kerr_root(1e5, 0.0)
    print(f"z_h(a=0.05) - z_h(a=0) = {mp.nstr(dz, 4)}")

    print("\n== Eq. (7) arithmetic ==")
    lhs = 16 * mp.pi / (5 * 2 * mp.pi ** 2)   # vol[S^3] = 2 pi^2, per unit G M
    print(f"16 pi/(5*2 pi^2) = {mp.nstr(lhs, 12)} ; 8/(5 pi) = {mp.nstr(8 / (5 * mp.pi), 12)}")

    print("\n== Controls ==")
    checks = []
    checks.append(("positive: r_m=10 rounds to 0.324",
                   res[("A", 10)] == "rounds to printed value"))
    same = abs(zh_kerr_closed(5e4, 0) - zh_schw_closed(mp.sqrt(2 * 5e4)))
    checks.append(("positive: Eq.(29) a=0, r_m^2=2m equals Eq.(22) (|d|=%s)" % mp.nstr(same, 3),
                   same < 1e-30))
    c1 = classify(zh_schw_root(10, power=1), 0.324)
    checks.append(("negative: r_m instead of r_m^2 -> mismatch (z=%s)" %
                   mp.nstr(zh_schw_root(10, power=1), 6), c1 == "MISMATCH"))
    c2 = classify(zh_kerr_root(105, 0.0), 0.047, approx=True)
    checks.append(("negative: m=105 -> mismatch (z=%s)" % mp.nstr(zh_kerr_root(105, 0), 6),
                   c2 == "MISMATCH"))
    d3 = abs(zh_kerr_closed(1e5, 0.05, k8=4) - zh_kerr_root(1e5, 0.05))
    checks.append(("negative: 8m->4m in Eq.(29) detected (|d|=%s)" % mp.nstr(d3, 3), d3 > 1e-6))
    for label, ok in checks:
        print(("PASS: " if ok else "FAIL: ") + label)
    print("controls all pass:", all(ok for _, ok in checks))


if __name__ == "__main__":
    main()
