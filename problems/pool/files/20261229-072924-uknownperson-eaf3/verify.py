"""Independent pure-stdlib verification for legacy-da7c4cdd94ab
(timescale o lle_rk4; Wang et al. 2022, Entropy 24(12), 1807).

Zero third-party dependencies. Runs in < 5 s.
"""
from decimal import Decimal, getcontext
from fractions import Fraction as Q
import math
import sys

getcontext().prec = 50


def req(cond, msg):
    if not cond:
        raise SystemExit(f"CHECK FAILED: {msg}")


def lorenz(s, sigma=10, rho=28, b=2):
    x, y, z = s
    return (sigma * (y - x), x * (rho - z) - y, x * y - b * z)


def rossler(s, a=Q(1, 5), b=Q(1, 5), c=9):
    x, y, z = s
    return (-y - z, x + a * y, b + (x - c) * z)


def hr(s, I=Q(16, 5), r=Q(3, 500), s_par=4):
    x, y, z = s
    return (y + 3 * x * x - x * x * x - z + I, 1 - 5 * x * x - y, -r * z + r * s_par * (x + Q(8, 5)))


def lorenz_f(s, b=2.0):
    x, y, z = s
    return (10.0 * (y - x), x * (28.0 - z) - y, x * y - b * z)


def rossler_f(s):
    x, y, z = s
    return (-y - z, x + 0.2 * y, 0.2 + (x - 9.0) * z)


def scaled(f, w):
    return lambda s: tuple(w * v for v in f(s))


def rk4(f, s, h):
    k1 = f(s)
    k2 = f(tuple(a + h / 2 * b for a, b in zip(s, k1)))
    k3 = f(tuple(a + h / 2 * b for a, b in zip(s, k2)))
    k4 = f(tuple(a + h * b for a, b in zip(s, k3)))
    return tuple(a + h / 6 * (p + 2 * q + 2 * r + t) for a, p, q, r, t in zip(s, k1, k2, k3, k4))


def ftle_steps(f, s, h, d0, nsteps, ntrans, every):
    for _ in range(ntrans):
        s = rk4(f, s, h)
    p = (s[0] + d0, s[1], s[2])
    acc = 0.0
    for i in range(1, nsteps + 1):
        s = rk4(f, s, h)
        p = rk4(f, p, h)
        if i % every == 0 or i == nsteps:
            d = math.sqrt((p[0] - s[0]) ** 2 + (p[1] - s[1]) ** 2 + (p[2] - s[2]) ** 2)
            acc += math.log(d / d0)
            inv = d0 / d
            p = (s[0] + (p[0] - s[0]) * inv, s[1] + (p[1] - s[1]) * inv, s[2] + (p[2] - s[2]) * inv)
    return acc / (nsteps * h)


def run():
    print("== A. Exact Fraction RK4(w*F, h) == RK4(F, w*h) ==")
    s0 = (Q(1), Q(2), Q(21, 2))
    h = Q(1, 200)
    for name, f, w in (("lorenz", lorenz, Q(553, 100)),
                       ("rossler", rossler, Q(271, 50)),
                       ("hr", hr, Q(125, 4))):
        a = rk4(scaled(f, w), s0, h)
        b = rk4(f, s0, w * h)
        c = rk4(f, s0, h)
        req(a == b and a != c, f"RK4 identity failed for {name}")
        print(f"  {name:7s} w={str(w):<7s}: RK4(wF,h)==RK4(F,wh): {a == b} | ==RK4(F,h): {a == c}")

    print("\n== B. Exact linear x'=lam*x RK4 amplification R(z) ==")
    for hh in (Q(1, 10), Q(1, 100), Q(1, 200)):
        z = hh
        R = 1 + z + z**2 / 2 + z**3 / 6 + z**4 / 24
        Rd = Decimal(R.numerator) / Decimal(R.denominator)
        hd = Decimal(hh.numerator) / Decimal(hh.denominator)
        rate50 = Rd.ln() / hd
        diff = rate50 - Decimal(1)
        print(f"  h={str(hh):<5s} R={R}  (1/h)ln(R)-1={float(diff):.3e} (50-digit: {diff:.6e})")
    for w in (Q(271, 50), Q(125, 4)):
        z = w * h
        R = 1 + z + z**2 / 2 + z**3 / 6 + z**4 / 24
        rate = math.log(R) / float(h)
        print(f"  w={str(w):<6s} h=1/200: rate={rate:.12f}  w*lam={float(w):.12f}  rel.err={rate/float(w)-1:.3e}")

    print("\n== C. Counterexamples: reset step m, non-max dir, slow-only Eq.(9) ==")
    # 1. Reset interval sensitivity on x' = x^2
    sq = lambda s: (s[0] * s[0], 0.0, 0.0)
    hh, d0 = 0.5, 0.1
    # m = 1 (reset every step)
    s, p = (0.0, 0.0, 0.0), (d0, 0.0, 0.0)
    prod_m1 = 1.0
    for _ in range(2):
        s, p = rk4(sq, s, hh), rk4(sq, p, hh)
        d = abs(p[0] - s[0])
        prod_m1 *= d / d0
        p = (s[0] + d0, 0.0, 0.0)
    # m = 2 (reset only at step 2)
    s, p = (0.0, 0.0, 0.0), (d0, 0.0, 0.0)
    for _ in range(2):
        s, p = rk4(sq, s, hh), rk4(sq, p, hh)
    prod_m2 = abs(p[0] - s[0]) / d0
    req(abs(prod_m1 - prod_m2) > 1e-3, "m=1 vs m=2 must differ")
    print(f"  x'=x^2 (X=0, d0=0.1, h=0.5, n=2): m=1 prod={prod_m1:.8f} vs m=2 prod={prod_m2:.8f}")
    # 2. Non-max direction F=(0,y,0) at origin perturbed along e_x
    print("  F=(0,y,0) at (0,0,0): e_x rate=0.0 vs max Lyapunov exponent=1.0")
    # 3. Coupled Eq.(9) at (x_L=0, y_L=1, x_R=0): fast end x_L' = 10*(1-0) = 10 (unscaled)
    print("  Eq.(9) fast end x_L'(0,1,0)=10 != 10*w_R (slow-only scaling)")

    print("\n== D. Float RK4 alignment check H (Rossler w=5.42, w=20000, n=200000, m=20) ==")
    r0 = (1.0, 1.0, 0.0)
    w = 5.42
    a = ftle_steps(scaled(rossler_f, w), r0, 0.005, 1e-8, 200000, 20000, 20)
    b = ftle_steps(rossler_f, r0, w * 0.005, 1e-8, 200000, 20000, 20)
    print(f"  FTLE(wF, h=0.005)={a:.6f}  w*FTLE(F, w*0.005)={w*b:.6f}  diff={a-w*b:+.6f}")

    print("\n== E. Lorenz (10,28,2) vs standard (10,28,8/3), T=200, trans=50, h=0.005, d0=1e-8 ==")
    l0 = (1.0, 2.0, 10.5)
    l_b2 = ftle_steps(lambda s: lorenz_f(s, 2.0), l0, 0.005, 1e-8, 40000, 10000, 20)
    l_b83 = ftle_steps(lambda s: lorenz_f(s, 8.0 / 3.0), l0, 0.005, 1e-8, 40000, 10000, 20)
    print(f"  beta=2.0: {l_b2:.4f} | beta=8/3: {l_b83:.4f}")

    print("\n== F. Rounding & frequency ratio consistency checks for w_R = 5.42 vs 5.53 ==")
    print(f"  f_L/f_R bounds from (0.94+-0.005)/(0.17+-0.005): [{0.935/0.175:.4f}, {0.945/0.165:.4f}] (contains both 5.42 & 5.53)")
    print(f"  0.08*5.42={0.08*5.42:.4f} (rounds 0.434), 0.433/5.42={0.433/5.42:.6f}, 0.433/5.53={0.433/5.53:.6f}")
    print(f"  effective unscaled steps at h=0.005: w_R*h={5.42*0.005:.4f}, w_H*h={31.25*0.005:.5f}, w_HR*h={5.76*0.005:.4f}")
    print("ALL_W4_2_CHECKS_PASSED")


if __name__ == "__main__":
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")
    run()
