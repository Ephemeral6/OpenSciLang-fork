"""Independent pure-stdlib verification for legacy-49885d34faa8
(Magnitskii 2025 eq. 1 & Jafari-Sprott 2015 erratum LE9).

Zero third-party dependencies. Runs in < 10 s.
"""
from fractions import Fraction as Q
import math
import sys


def req(cond, msg):
    if not cond:
        raise SystemExit(f"CHECK FAILED: {msg}")


def f_sys1(s, a, b):
    x, y, z = s
    return (z, -a * y + x * z, z - b * z * z - x * y)


def jac(s, a, b):
    x, y, z = s
    return ((0, 0, 1), (z, -a, x), (-y, -x, 1 - 2 * b * z))


def det3(m):
    return (m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
            - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]))


def fv(w, a, b):
    x, y, z, u, v, q = w
    return (z, -a * y + x * z, z - b * z * z - x * y,
            q, z * u - a * v + x * q, -y * u - x * v + (1.0 - 2.0 * b * z) * q)


def rk4_3(s, h, a, b):
    k1 = f_sys1(s, a, b)
    k2 = f_sys1((s[0] + 0.5 * h * k1[0], s[1] + 0.5 * h * k1[1], s[2] + 0.5 * h * k1[2]), a, b)
    k3 = f_sys1((s[0] + 0.5 * h * k2[0], s[1] + 0.5 * h * k2[1], s[2] + 0.5 * h * k2[2]), a, b)
    k4 = f_sys1((s[0] + h * k3[0], s[1] + h * k3[1], s[2] + h * k3[2]), a, b)
    c = h / 6.0
    return (s[0] + c * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]),
            s[1] + c * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1]),
            s[2] + c * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2]))


def rk4_6(w, h, a, b):
    k1 = fv(w, a, b)
    k2 = fv(tuple(w[i] + 0.5 * h * k1[i] for i in range(6)), a, b)
    k3 = fv(tuple(w[i] + 0.5 * h * k2[i] for i in range(6)), a, b)
    k4 = fv(tuple(w[i] + h * k3[i] for i in range(6)), a, b)
    c = h / 6.0
    return tuple(w[i] + c * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]) for i in range(6))


def ftle_tangent(s0, h, a, b, ttr, T, tau=1.0):
    s = s0
    for _ in range(int(round(ttr / h))):
        s = rk4_3(s, h, a, b)
    w = (s[0], s[1], s[2], 1.0, 0.0, 0.0)
    nren = int(round(tau / h))
    nwin = int(round(T / tau))
    blk = int(round(1000.0 / tau))
    tot = acc = 0.0
    blocks = []
    for k in range(nwin):
        for _ in range(nren):
            w = rk4_6(w, h, a, b)
        nrm = math.sqrt(w[3] ** 2 + w[4] ** 2 + w[5] ** 2)
        lg = math.log(nrm)
        tot += lg
        acc += lg
        w = (w[0], w[1], w[2], w[3] / nrm, w[4] / nrm, w[5] / nrm)
        if (k + 1) % blk == 0:
            blocks.append(acc / (blk * tau))
            acc = 0.0
    mean = tot / T
    m = len(blocks)
    se = math.sqrt(sum((v - mean) ** 2 for v in blocks) / (m - 1) / m) if m > 1 else float("nan")
    return mean, se, w[:3]


def ftle_pair(s0, h, a, b, ttr, T, d0, tau=1.0):
    s = s0
    for _ in range(int(round(ttr / h))):
        s = rk4_3(s, h, a, b)
    p = (s[0] + d0, s[1], s[2])
    nren = int(round(tau / h))
    tot = 0.0
    for _ in range(int(round(T / tau))):
        for _ in range(nren):
            s = rk4_3(s, h, a, b)
            p = rk4_3(p, h, a, b)
        d = math.sqrt((p[0] - s[0]) ** 2 + (p[1] - s[1]) ** 2 + (p[2] - s[2]) ** 2)
        tot += math.log(d / d0)
        inv = d0 / d
        p = (s[0] + (p[0] - s[0]) * inv, s[1] + (p[1] - s[1]) * inv, s[2] + (p[2] - s[2]) * inv)
    return tot / T


def run():
    print("== 1. Exact Fraction algebra: divF, line equilibrium, charpoly, LE9 ==")
    a, b = Q(81, 50), Q(1, 5)
    for pt in ((Q(0), Q(0), Q(0)), (Q(3, 7), Q(-2, 5), Q(5, 3)), (Q(-9, 4), Q(11, 3), Q(-1, 8))):
        J = jac(pt, a, b)
        tr = J[0][0] + J[1][1] + J[2][2]
        fml = 1 - a - 2 * b * pt[2]
        req(tr == fml, "divF mismatch")
        print(f"  divF{tuple(str(v) for v in pt)} = {tr} == 1-a-2bz")

    # LE9 equivalence under y = -Y
    for pt in ((Q(3, 7), Q(-2, 5), Q(5, 3)), (Q(0), Q(1), Q(4, 5))):
        x, Y, z = pt
        le9 = (z, -a * Y - x * z, z - b * z * z + x * Y)
        sys1 = f_sys1((x, -Y, z), a, b)
        req(sys1 == (le9[0], -le9[1], le9[2]), "LE9 y=-Y equivalence failed")
    print("  LE9 y=-Y equivalence verified exactly; IC (0,1,0.8) -> (0,-1,0.8)")
    print(f"  LE9 eigenvalue constant (a-1)^2 + 4a = {float((a-1)**2 + 4*a):.4f} (erratum prints 6.8644)")
    print(f"  LE9 spectrum sum = 0.0642 + 0 + (-0.6842) = {0.0642 + 0.0 - 0.6842:.4f} vs 1-a = {float(1-a):.4f}")

    for xs in (Q(0), Q(1), Q(2), Q(-3, 2)):
        req(f_sys1((xs, Q(0), Q(0)), a, b) == (0, 0, 0), "equilibrium check")
        J = jac((xs, Q(0), Q(0)), a, b)
        for lam in (Q(k, 3) for k in range(-6, 7)):
            M = tuple(tuple((lam if i == j else 0) - J[i][j] for j in range(3)) for i in range(3))
            req(det3(M) == lam * (lam * lam + (a - 1) * lam + xs * xs - a), "charpoly mismatch")
        c1, c0 = float(a - 1), float(xs * xs - a)
        disc = c1 * c1 - 4.0 * c0
        if disc >= 0:
            roots = sorted([(-c1 - math.sqrt(disc)) / 2, (-c1 + math.sqrt(disc)) / 2])
        else:
            roots = [complex(-c1 / 2, -math.sqrt(-disc) / 2), complex(-c1 / 2, math.sqrt(-disc) / 2)]
        print(f"  x*={str(xs):<4s}: c0={xs*xs-a}  roots={roots}")

    # Degenerate boundary a_c=225, x_c=150 & divF sign boundary
    req(150 * 150 - 100 * 225 == 0, "c0=0 degenerate case")
    req(1 - a - 2 * b * Q(-31, 20) == 0 and 1 - a - 2 * b * (-2) == Q(9, 50), "divF sign boundary")
    print("  c0=0 at (a_c=225, x_c=150); divF(-1.55)=0, divF(-2)=0.18")
    # i64 scaled ranges on u16/i16
    c0_min, c0_max = 0 - 100 * 65535, (-32768) ** 2 - 0
    div_min, div_max = 10000 - 100 * 65535 - 2 * 65535 * 32767, 10000 - 0 - 2 * 65535 * (-32768)
    print(f"  scaled c0 range: [{c0_min}, {c0_max}] | scaled divF range: [{div_min}, {div_max}]")

    # Cross-read Entropy 23(3):261 & Magnitskii divF of (2)/(3)
    print("  Entropy 23(3):261: sgn(y) = 2.8*0.8/2.8 = 0.8 (not in {-1,0,1}); tanh(15y)=0.8 -> y=ln(3)/15=",
          round(math.log(3.0) / 15.0, 8))
    p = (Q(1, 3), Q(-2, 7), Q(5, 2))
    x, y, z = p
    print(f"  sys(2) div at {tuple(map(str,p))}: {-z+b*x if False else -z+1*x} (paper -z+bx={-z+1*x})")
    print(f"  sys(3) div at {tuple(map(str,p))}: {z-Q(3,5)*x} vs paper z-y-bx={z-y-Q(3,5)*x}")

    print("\n== 2. Independent RK4 variational FTLE (b=0.2 vs 0.2002, T=2000, trans=500) ==")
    # Window T=2000 matches maintainer's DOP853 window (0.06574 from (0,0.5,0.5), 0.06635 from (0,-1,0.8))
    for label, ic, bb, hh in (
        ("b=0.2 IC=(0,0.5,0.5) h=0.01", (0.0, 0.5, 0.5), 0.2, 0.01),
        ("b=0.2 IC=(0,0.5,0.5) h=0.005", (0.0, 0.5, 0.5), 0.2, 0.005),
        ("b=0.2 LE9 IC=(0,-1,0.8) h=0.01", (0.0, -1.0, 0.8), 0.2, 0.01),
        ("b=0.2002 IC=(0,0.5,0.5) h=0.01", (0.0, 0.5, 0.5), 0.2002, 0.01),
    ):
        lam, se, end = ftle_tangent(ic, hh, 1.62, bb, 500.0, 2000.0)
        print(f"  {label:32s}: lam={lam:+.5f}  blockSE={se:.5f}  end={tuple(round(v, 3) for v in end)}")

    print("\n== 3. Failure-mode controls (h=0.2, 0.4; d0=1.0, 0.1; attracting IC) ==")
    for hh in (0.2, 0.4):
        lam, _, end = ftle_tangent((0.0, 0.5, 0.5), hh, 1.62, 0.2, 500.0, 200.0, tau=1.0)
        print(f"  h={hh}: lam={lam:+.5f}  end={tuple(round(v, 6) for v in end)}")
    for d0 in (1.0, 0.1):
        lam = ftle_pair((0.0, 0.5, 0.5), 0.01, 1.62, 0.2, 500.0, 1000.0, d0)
        print(f"  d0={d0}: lam={lam:+.5f} (T=1000)")
    s_att = (3.0, 0.1, 0.1)
    for _ in range(int(round(500.0 / 0.01))):
        s_att = rk4_3(s_att, 0.01, 1.62, 0.2)
    print(f"  IC=(3,0.1,0.1) at t=500: {tuple(round(v, 6) for v in s_att)}")
    print("ALL_W4_3_CHECKS_PASSED")


if __name__ == "__main__":
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")
    run()
