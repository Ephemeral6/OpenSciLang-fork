"""Independent verification script for legacy-7a764e1d68cc (newton-source).

Checks the initial-rest premise, parallelogram vertex shift t*u, Pythagorean
condition when u = 0, impulse-to-displacement mass scaling, and rational
generalization over random Fraction inputs. Single-threaded stdlib only.
"""

from fractions import Fraction
from itertools import product
import random
import time


def vadd(p, q):
    return (p[0] + q[0], p[1] + q[1])


def vsub(p, q):
    return (p[0] - q[0], p[1] - q[1])


def vscale(k, p):
    return (k * p[0], k * p[1])


def vdot(p, q):
    return p[0] * q[0] + p[1] * q[1]


def vnorm2(p):
    return vdot(p, p)


def main():
    t0 = time.perf_counter()

    # 1. Exact grid audit matching {-2..2}^6 x {1, 2} (31,250 cases)
    rng_vals = (-2, -1, 0, 1, 2)
    total = 0
    rest_total = 0
    shift_violations = 0
    iff_rest_violations = 0
    iff_pyth_violations = 0
    for ux, uy, ax, ay, bx, by in product(rng_vals, repeat=6):
        u = (ux, uy)
        a = (ax, ay)
        b = (bx, by)
        for t in (1, 2):
            total += 1
            B = vscale(t, vadd(u, a))
            C = vscale(t, vadd(u, b))
            D = vscale(t, vadd(vadd(u, a), b))
            par = vadd(B, C)
            if vsub(par, vscale(t, u)) != D:
                shift_violations += 1
            if (par == D) != (u == (0, 0)):
                iff_rest_violations += 1
            if u == (0, 0):
                rest_total += 1
                if (vnorm2(D) == vnorm2(B) + vnorm2(C)) != (vdot(a, b) == 0):
                    iff_pyth_violations += 1

    print("=== 1. INTEGER GRID AUDIT ({-2..2}^6 x {1,2}) ===")
    print(f"  total_cases: {total}")
    print(f"  shift_identity_violations: {shift_violations}")
    print(f"  parallelogram_iff_rest_violations: {iff_rest_violations}")
    print(f"  rest_cases: {rest_total}")
    print(f"  pythagoras_iff_perp_violations: {iff_pyth_violations}")

    # 2. Random rational (Fraction) control check (10,000 samples including u=0 and a.b=0)
    prng = random.Random(20261229)
    def rand_frac():
        return Fraction(prng.randint(-10, 10), prng.randint(1, 5))

    frac_shift_bad = 0
    frac_pyth_bad = 0
    for idx in range(10000):
        u = (Fraction(0), Fraction(0)) if idx < 2000 else (rand_frac(), rand_frac())
        a = (rand_frac(), rand_frac())
        b = (-a[1], a[0]) if idx < 1000 else (rand_frac(), rand_frac())
        t = Fraction(prng.randint(1, 10), prng.randint(1, 4))
        B = vscale(t, vadd(u, a))
        C = vscale(t, vadd(u, b))
        D = vscale(t, vadd(vadd(u, a), b))
        if vsub(vadd(B, C), vscale(t, u)) != D:
            frac_shift_bad += 1
        if u == (0, 0) and ((vnorm2(D) == vnorm2(B) + vnorm2(C)) != (vdot(a, b) == 0)):
            frac_pyth_bad += 1
    print("=== 2. RATIONAL RANDOM CHECK (10,000 samples) ===")
    print(f"  frac_shift_violations: {frac_shift_bad}")
    print(f"  frac_pyth_violations: {frac_pyth_bad}")

    # 3. Initial-velocity counterexample and comoving-frame positive control
    u = (1, 0)
    a = (2, 0)
    b = (0, 4)
    t = 1
    B = vscale(t, vadd(u, a))
    C = vscale(t, vadd(u, b))
    D = vscale(t, vadd(vadd(u, a), b))
    par = vadd(B, C)
    err = vsub(par, D)
    # Comoving frame u = (0,0)
    Bc = vscale(t, a)
    Cc = vscale(t, b)
    Dc = vscale(t, vadd(a, b))
    print("=== 3. INITIAL-VELOCITY COUNTEREXAMPLE & COMOVING FRAME ===")
    print(f"  lab: B={B}, C={C}, par={par}, actual={D}, err={err}, B.C={vdot(B, C)}, a.b={vdot(a, b)}")
    print(f"  comoving: B'={Bc}, C'={Cc}, D'={Dc}, |D'|^2={vnorm2(Dc)}, |B'|^2+|C'|^2={vnorm2(Bc)+vnorm2(Cc)}")

    # 4. Impulse-to-displacement scaling (J=(6,0), K=(0,8) N*s, t=1 s)
    J = (Fraction(6), Fraction(0))
    K = (Fraction(0), Fraction(8))
    imp_diag2 = vnorm2(vadd(J, K))
    print("=== 4. IMPULSE-TO-DISPLACEMENT MASS SCALING ===")
    for m in (2, 4):
        AB = vscale(Fraction(1, m), J)
        AC = vscale(Fraction(1, m), K)
        AD = vadd(AB, AC)
        print(f"  m={m} kg: AB=({AB[0]},{AB[1]}) m, AC=({AC[0]},{AC[1]}) m, |AD|^2={vnorm2(AD)} m^2, |J+K|^2={imp_diag2} (N*s)^2")

    elapsed = time.perf_counter() - t0
    print(f"=== ELAPSED: {elapsed:.3f} s ===")


if __name__ == "__main__":
    main()
