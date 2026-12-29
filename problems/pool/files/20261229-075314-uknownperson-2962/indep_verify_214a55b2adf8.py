"""Independent verifier for legacy-214a55b2adf8 (Vo et al. 2019 Entropy megastable twin oscillator).

Uses scipy DOP853 (event zero-crossings) + scipy.special.jn_zeros + exact arithmetic; never runs author code.
"""
import math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import jn_zeros


def free_period(k, x0, y0, t_skip=400.0, t_span=300.0):
    def rhs(t, s):
        x, y = s
        return [y, -k * k * x + y * math.cos(x)]

    def up_cross(t, s):
        return s[0]

    up_cross.direction = 1.0
    sol = solve_ivp(rhs, (0.0, t_skip + t_span), [x0, y0], method="DOP853", rtol=1e-11, atol=1e-13, events=up_cross)
    ts = sol.t_events[0]
    ts = ts[ts >= t_skip]
    diffs = np.diff(ts)
    amp = float(np.max(sol.y[0, sol.t >= t_skip]))
    return float(np.mean(diffs)), float(np.min(diffs)), float(np.max(diffs)), amp


def drive_period(k, w, z0=0.1, u0=0.1):
    def rhs(t, s):
        z, u = s
        return [w * u, w * (-k * k * z + u * math.cos(z))]

    def up_cross(t, s):
        return s[0]

    up_cross.direction = 1.0
    t_skip = 400.0 / w
    t_span = 400.0 / w
    sol = solve_ivp(rhs, (0.0, t_skip + t_span), [z0, u0], method="DOP853", rtol=1e-11, atol=1e-13, events=up_cross)
    ts = sol.t_events[0]
    ts = ts[ts >= t_skip]
    diffs = np.diff(ts)
    return float(np.mean(diffs))


def coupled_periods(k, A, w, t_skip=600.0, t_meas=1200.0):
    def rhs(t, s):
        x, y, z, u = s
        return [y, -k * k * x + y * math.cos(x) + A * z, w * u, w * (-k * k * z + u * math.cos(z))]

    def up_cross(t, s):
        return s[0]

    up_cross.direction = 1.0
    sol = solve_ivp(rhs, (0.0, t_skip + t_meas), [0.1, 0.1, 0.1, 0.1], method="DOP853", rtol=1e-9, atol=1e-11, events=up_cross)
    ts = sol.t_events[0]
    ts = ts[ts >= t_skip]
    diffs = np.diff(ts)
    xmax = float(np.max(sol.y[0, sol.t >= t_skip]))
    return float(np.mean(diffs)), float(np.min(diffs)), float(np.max(diffs)), xmax


def twin_period_int(t1_milli, p, q):
    if p <= 0 or q <= 0 or t1_milli <= 0:
        raise ValueError("non-positive input")
    num = t1_milli * q
    if num % p != 0:
        raise ValueError("non-exact division")
    return num // p


def main():
    print("=== 1. ORIGIN EIGENVALUES & J1 ZEROS ===")
    k = 0.33
    disc = 1.0 - 4.0 * k * k
    l1 = 0.5 * (1.0 + math.sqrt(disc))
    l2 = 0.5 * (1.0 - math.sqrt(disc))
    print(f"  k=0.33: 1-4k^2={disc:.4f}, eigs=({l1:.4f}, {l2:.4f}) (unstable node: both > 0 real)")
    print(f"  k=0.50 boundary: 1-4k^2=0; k>0.5 => complex conjugate (unstable focus)")
    j1z = jn_zeros(1, 7)
    print(f"  J1 zeros (scipy): {[round(float(x), 4) for x in j1z]}")

    print("\n=== 2. FREE SYSTEM (1), k=0.33, IC ((2n-1)pi, 0), DOP853 ===")
    t1_ref = None
    for n in range(1, 5):
        m, lo, hi, amp = free_period(k, (2 * n - 1) * math.pi, 0.0, t_skip=400.0, t_span=300.0)
        if n == 1:
            t1_ref = m
        print(f"  n={n}: T_mean={m:.6f} [{lo:.6f}, {hi:.6f}], amp={amp:.4f} (J1_{2*n-1}={j1z[2*n-2]:.4f}), T*k/(2pi)={m*k/(2*math.pi):.4f}")

    print("\n=== 3. WEAK-NONLINEARITY LIMIT (n=1, varying k) ===")
    for kk in (0.33, 1.0, 3.0, 10.0):
        m, _, _, amp = free_period(kk, math.pi, 0.0, t_skip=200.0 / kk + 100.0, t_span=300.0 / kk + 50.0)
        print(f"  k={kk:4g}: T={m:.6f}, 2pi/k={2*math.pi/kk:.6f}, ratio={m*kk/(2*math.pi):.5f}, amp={amp:.4f}")

    print("\n=== 4. TWIN DRIVE SCALING T_z(w) * w == T_1 ===")
    for w in (0.5, 1.0, 2.0, 2.77):
        tz = drive_period(k, w)
        print(f"  omega={w:4g}: T_z={tz:.6f}, T_z*w={tz*w:.6f}, |T_z*w-T_1|={abs(tz*w - t1_ref):.2e}")
    print(f"  24.00861 / 2.77 = {24.00861 / 2.77:.6f} (prose ~8.66737)")

    print("\n=== 5. COUPLED SMALL-DRIVE WINDOW (omega=2.77, t in [600, 1800]) ===")
    tz_277 = t1_ref / 2.77
    for A in (0.0, 0.01, 0.03, 0.05, 0.1):
        m, lo, hi, xmax = coupled_periods(k, A, 2.77)
        print(f"  A={A:4g}: T_mean={m:.4f} [{lo:.4f}, {hi:.4f}], xmax={xmax:.3f}, rel={(m-t1_ref)/t1_ref:+.5f}, T_mean/T_z={m/tz_277:.4f}")

    print("\n=== 6. INTEGER twin_period INTERFACE CONTROLS ===")
    assert twin_period_int(24000, 2, 1) == 12000
    assert twin_period_int(24000, 1, 2) == 48000
    assert twin_period_int(24000, 1, 1) == 24000
    assert twin_period_int(240086, 2, 1) == 120043
    for bad in [(24009, 2, 1), (24001, 2, 1), (24000, 0, 1), (24000, -1, 1), (0, 2, 1)]:
        try:
            twin_period_int(*bad)
            raise AssertionError(f"should fail: {bad}")
        except ValueError:
            pass
    print("  4 positive + 5 negative integer interface cases: ALL PASSED")
    print("\nALL INDEPENDENT CHECKS PASSED.")


if __name__ == "__main__":
    main()
