"""Independent verification of legacy-67967fb4e32c (6-kernel anchor & rounding check).

Portable stdlib-only script. Does NOT import or execute any repository/author script.
Evaluates the named anchor statements from Ephemeral6/OpenSciLang commit a6df137 under
both the kernel laws and co-mutated wrong laws, plus the caller-side velocity rounding band.
Runs identically under normal Python 3 and python -O (uses explicit check(), no assert).
"""

from fractions import Fraction as F
import math


def check(cond, msg):
    if not cond:
        raise RuntimeError(f"CHECK FAILED: {msg}")


def main():
    def coulomb(f): return f(36, F(36, 18)) == 144
    def boyle(f): return f(466, F(48, 24)) == 932
    def snell(h2):
        h = h2(3, 4, 87)
        return F(0) <= h <= F(100) and h == F(261, 4)
    def velocity(add):
        a, b = F(1, 256), F(66, 256)
        return not (abs((a + b) - add(a, b)) <= add(a, b) / 1000)
    def newton(nsq): return nsq((3, 0), (2, 2)) == 29
    def gal_odd(s): return s(1, 2) - s(1, 1) == 3 * (s(1, 1) - s(1, 0))
    def gal_step0(s): return 2 * (s(1, 1) - s(1, 0)) == 1
    def gal_piece(s): return 2 * (s(1, 2) - s(1, 1)) == 2 * (1 * 1) + 1
    def gal_gap(s):
        d = lambda t0, dt: 2 * (s(1, t0 + dt) - s(1, t0))
        return d(1, 2) == 3 * d(0, 1) + 1 * (1 * (2 + 3 * 1))

    cases = [
        ("coulomb", coulomb, lambda t, r: t * r**2, lambda t, r: t * r**3, "inverse cube", False),
        ("boyle", boyle, lambda p, r: p * r, lambda p, r: p * r**2, "P ~ 1/V^2", False),
        ("snell", snell, lambda n1, n2, h: F(n1 * h, n2), lambda n1, n2, h: F(n2 * h, n1), "swapped indices", False),
        ("velocity", velocity, lambda a, b: (a + b) / (1 + a * b), lambda a, b: a + b, "Galilean sum", False),
        ("newton", newton, lambda v, w: (v[0] + w[0])**2 + (v[1] + w[1])**2,
         lambda v, w: v[0]**2 + v[1]**2 + w[0]**2 + w[1]**2, "drop cross term", False),
        ("galileo odd", gal_odd, lambda a, t: F(a * t * t, 2), lambda a, t: a * t * t, "s = a t^2", True),
        ("galileo step0", gal_step0, lambda a, t: F(a * t * t, 2), lambda a, t: a * t * t, "s = a t^2", False),
        ("galileo piece", gal_piece, lambda a, t: F(a * t * t, 2), lambda a, t: a * t * t, "s = a t^2", False),
        ("galileo gap", gal_gap, lambda a, t: F(a * t * t, 2), lambda a, t: a * t * t, "s = a t^2", False),
    ]
    print("=== 1. Exact rational anchor evaluation ===")
    for name, anch, ok_law, bad_law, label, exp_bad in cases:
        r_ok, r_bad = anch(ok_law), anch(bad_law)
        check(r_ok is True and r_bad is exp_bad, f"{name}: ok={r_ok}, bad={r_bad}")
        print(f"  {name:14s}: kernel={r_ok!s:5s}  {label:16s}={r_bad!s:5s}")

    print("\n=== 2. Caller-side velocity grid rounding (p/256) ===")
    a = F(32, 1000)
    p = round(a * 256)
    hi = F(17, 512)
    a_ok = F(3161, 100000)
    check(p == 8 and p * p <= 65 and a * a > F(1, 1000), "a=0.032 falsely accepted")
    check(round(hi * 256) == 8 and hi * hi > F(1, 1000), "hi=17/512 round-half-even=8")
    check(round(a_ok * 256) == 8 and a_ok * a_ok <= F(1, 1000), "a=0.03161 correctly accepted")
    print(f"  a=0.032 -> p=q={p}, p*q={p*p} <= 65 (accept), true ab={float(a*a):.6f} > 0.001")
    print(f"  false-accept band (ties-to-even): {1/math.sqrt(1000):.6f} < a <= {float(hi):.6f} (17/512)")
    print(f"  control a=0.03161 -> p={round(a_ok*256)}, true ab={float(a_ok*a_ok):.6f} <= 0.001")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
