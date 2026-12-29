"""Independent verification of legacy-201c741d93f3 (Bouteraa et al. 2022 4D chaotic system).

Portable script using Python stdlib + numpy + scipy (single-threaded).
Does NOT import or execute any author script.
"""

from math import isfinite, log, sqrt
import numpy as np
from scipy.integrate import solve_ivp


def check(cond, msg):
    if not cond:
        raise RuntimeError(f"CHECK FAILED: {msg}")


def rhs(s, a2=1.3):
    # Eq. (1) with Eq. (3) parameters, Bouteraa et al. (2022) Mathematics 10(22), 4374
    x, y, z, w = s
    return (
        7.0 + a2 * y - 9.0 * x * (0.1 + 0.01 * w * w),
        7.8 * x - 1.5 * y - 8.5 * z + 2.7 * w,
        7.8 * y,
        11.6 * x - 5.7 * z,
    )


def rk4_step(s, h, a2):
    k1 = rhs(s, a2)
    k2 = rhs([u + 0.5 * h * k for u, k in zip(s, k1)], a2)
    k3 = rhs([u + 0.5 * h * k for u, k in zip(s, k2)], a2)
    k4 = rhs([u + h * k for u, k in zip(s, k3)], a2)
    return [u + (h / 6.0) * (a + 2 * b + 2 * c + d) for u, a, b, c, d in zip(s, k1, k2, k3, k4)]


def run_rk4(h, T, dx=0.0, a2=1.3):
    s = [-0.4 + dx, -0.03, -0.004, -0.001]
    peaks = []
    prev, rising = 0.0, False
    steps = round(T / h)
    for i in range(1, steps + 1):
        s = rk4_step(s, h, a2)
        aw = abs(s[3])
        if not (isfinite(aw) and aw < 1e6):
            return peaks, i * h
        if rising and aw < prev:
            peaks.append(((i - 1) * h, prev))
        rising, prev = aw > prev, aw
    return peaks, None


def slope_log(peaks, t0, t1):
    pts = [(t, log(a)) for t, a in peaks if t0 <= t <= t1]
    check(len(pts) >= 4, f"too few peaks in [{t0},{t1}]: {len(pts)}")
    mt = sum(t for t, _ in pts) / len(pts)
    ma = sum(a for _, a in pts) / len(pts)
    return sum((t - mt) * (a - ma) for t, a in pts) / sum((t - mt) ** 2 for t, _ in pts)


def frozen_block_stable_i64(a5, a6, a7, a8, a10):
    # Parameters in tenths (|t| <= 10^4)
    p = a5 * a6
    q = a7 * a10
    c1 = -a6 * a8
    c0 = -q * a8
    return (a5 < 0) and (c1 > 0) and (c0 > 0) and (a8 * (p + q) > 0)


def main():
    print("=== 1. Frozen x=0 (y,z,w) linear block & Hurwitz test ===")
    a5, a6, a7, a8, a10 = -1.5, -8.5, 2.7, 7.8, -5.7
    c2, c1, c0 = -a5, -a6 * a8, -a7 * a8 * a10
    print(f"  char poly: l^3 + {c2:.1f}*l^2 + {c1:.1f}*l + {c0:.3f}")
    print(f"  Hurwitz: c2*c1 = {c2*c1:.2f} vs c0 = {c0:.3f} (fails: {c2*c1 > c0})")
    roots = np.roots([1.0, c2, c1, c0])
    print("  roots:", [f"{r.real:+.4f}{r.imag:+.4f}j" for r in roots])
    check(not frozen_block_stable_i64(-15, -85, 27, 78, -57), "Eq. 3 unstable")
    check(not frozen_block_stable_i64(-15, -85, -27, 78, -57), "a7=-2.7 unstable")
    check(not frozen_block_stable_i64(-15, -85, 27, 78, 57), "a10=+5.7 unstable")
    check(frozen_block_stable_i64(-15, -85, 10, 78, -57), "a7=1.0 stable")
    print("  OK frozen_block_stable controls: Eq3=False, a7=-2.7=False, a10=+5.7=False, a7=1.0=True")

    print("\n=== 2. Equilibria E1, E2, E3 and Jacobian J1 eigenvalues ===")
    w_roots = np.roots([1.0, 0.0, 10.0, -273.612])
    print("  w* roots:", [f"{r.real:+.4f}{r.imag:+.4f}j" for r in w_roots])
    w1 = [r.real for r in w_roots if abs(r.imag) < 1e-9][0]
    x1 = 7.7778 / (1.0 + 0.1 * w1 * w1)
    z1 = 2.0351 * x1
    print(f"  E1 = ({x1:.4f}, 0, {z1:.4f}, {w1:.4f})")
    J1 = np.array([
        [-0.9 * (1.0 + 0.1 * w1 * w1), 1.3, 0.0, -0.18 * x1 * w1],
        [7.8, -1.5, -8.5, 2.7],
        [0.0, 7.8, 0.0, 0.0],
        [11.6, 0.0, -5.7, 0.0],
    ])
    ev1 = np.linalg.eigvals(J1)
    print("  J1 eigvals:", [f"{v.real:+.4f}{v.imag:+.4f}j" for v in ev1])
    # Verify Eq. (4) D_KY arithmetic
    dky = 3.0 + (1.71 + 0.0 - 1.08) / abs(-3.42)
    print(f"  Eq. (4) D_KY check: {dky:.4f} (printed 3.184)")

    print("\n=== 3. Fixed-step RK4 growth rates & blow-up times ===")
    for h in (0.01, 0.005, 0.001, 0.0005):
        pk, tb = run_rk4(h, 40.0)
        r = slope_log(pk, 8.0, 20.0)
        print(f"  h={h:<6} rate[8,20]={r:.4f}  first |w|>1e6 at t={tb:.2f}")
    for dx in (1e-6, 1e-3):
        pk, _ = run_rk4(0.001, 20.0, dx=dx)
        print(f"  dx={dx:g} (h=0.001) rate[8,20]={slope_log(pk, 8.0, 20.0):.4f}")
    pk_fine, tb_fine = run_rk4(0.00025, 33.0)
    print(f"  h=0.00025 rate[20,32]={slope_log(pk_fine, 20.0, 32.0):.4f}, rate[26,32]={slope_log(pk_fine, 26.0, 32.0):.4f}, tb={tb_fine}")

    print("\n=== 4. SciPy LSODA cross-check (rtol=1e-10, atol=1e-12) ===")
    y0 = [-0.4, -0.03, -0.004, -0.001]
    sol = solve_ivp(lambda t, s: rhs(s, 1.3), (0.0, 80.0), y0, method="LSODA", rtol=1e-10, atol=1e-12, max_step=0.05)
    check(sol.success, f"LSODA failed: {sol.message}")
    t, X, Y, W = sol.t, sol.y[0], sol.y[1], sol.y[3]
    for a, b in ((30, 40), (40, 50), (50, 60), (60, 70), (70, 80)):
        mask = (t >= a) & (t < b)
        print(f"  t in [{a},{b}): max|x|={np.max(np.abs(X[mask])):.3f}, max|y|={np.max(np.abs(Y[mask])):.1f}, max|w|={np.max(np.abs(W[mask])):.1f}")
    # Slope of log max|y| over [30,80]
    mids = np.array([35, 45, 55, 65, 75], dtype=float)
    lmaxy = np.array([log(np.max(np.abs(Y[(t >= a) & (t < b)]))) for a, b in ((30,40),(40,50),(50,60),(60,70),(70,80))])
    lsoda_slope = np.polyfit(mids, lmaxy, 1)[0]
    print(f"  LSODA log(max|y|) slope over [30,80]: {lsoda_slope:.4f} (frozen-block Re(l) = 0.1481)")

    print("\n=== 5. Other a2 examples (h=0.001, T=25) ===")
    for a2 in (1.419, 2.993, 3.71, 4.18):
        pk, tb = run_rk4(0.001, 25.0, a2=a2)
        mx = max(a for _, a in pk)
        print(f"  a2={a2:<5} max|w| by t=25: {mx:.1f} (blow={tb})")
        check(mx > 100.0, f"a2={a2} expected > 100")

    print("\n=== 6. Stiffness doubling estimate ===")
    print(f"  ln(sqrt(2)) / 0.1481 = {log(sqrt(2))/0.1481:.3f} (RK4 step-halving delay)")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
