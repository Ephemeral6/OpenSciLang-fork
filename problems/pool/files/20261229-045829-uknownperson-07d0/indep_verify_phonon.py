"""Independent verification of legacy-bb1da2abc10f (Liu et al. 2024 LN ring waveguide).

Portable stdlib-only script. Does NOT import or execute any author script.
Runs identically under normal Python 3 and python -O (uses explicit check(), no assert).
"""

import math


def check(cond, msg):
    if not cond:
        raise RuntimeError(f"CHECK FAILED: {msg}")


def fp_ghz(m, v_ms, w_nm):
    # v in m/s, w in nm -> 1 (m/s)/nm = 1e9 Hz = 1 GHz
    return (m * v_ms) / (2.0 * w_nm)


def fp_mhz_floor(m, v_ms, w_nm):
    if not (1 <= m <= 100 and 1 <= v_ms <= 20000 and 100 <= w_nm <= 10000):
        raise ValueError("outside documented domain")
    return (1000 * m * v_ms) // (2 * w_nm)


def main():
    V = 6570  # m/s, Liu et al. (2024) §3
    # 15 eigenfrequencies read directly from published image fphy-12-1402002-g004.jpg (Fig. 4D)
    fig4d = [2.6024, 5.1649, 7.6155, 11.2805, 13.4738,
             14.778, 15.463, 17.004, 19.466, 22.076,
             24.609, 27.058, 28.721, 29.333, 31.244]
    check(len(fig4d) == 15 and fig4d == sorted(fig4d), "Fig 4D count/order")
    print(f"Fig 4D (n={len(fig4d)}): min={min(fig4d)} GHz, max={max(fig4d)} GHz")

    print("\n=== Width standing-wave model f_m = m*v/(2w) ===")
    for w in (600, 1200, 1500, 2000):
        print(f"  w={w:4d} nm: f1={fp_ghz(1, V, w):.4f} GHz, floor={fp_mhz_floor(1, V, w)} MHz")
    check([fp_mhz_floor(1, V, w) for w in (600, 1200, 1500, 2000)] == [5475, 2737, 2190, 1642], "f1 floors")

    for m in range(1, 7):
        check(fp_ghz(m + 1, V, 1200) <= fp_ghz(m, V, 600), f"gap between m={m} and {m+1}")
    check(fp_ghz(5, V, 600) < 31.0 <= fp_ghz(6, V, 600), "6 orders needed to cover 31 GHz")
    print(f"  m=1..6 covers [{fp_ghz(1, V, 1200):.3f}, {fp_ghz(6, V, 600):.3f}] GHz (m=5 max={fp_ghz(5, V, 600):.3f})")

    rel_1500 = min(fig4d) / fp_ghz(1, V, 1500) - 1.0
    print(f"  Fig 4D min vs f1(1500 nm): {rel_1500*100:+.2f}%")
    print(f"  To hit 1 GHz at m=1: w={V/2:.1f} nm ({V/2000:.3f} um), or v<={2*1200} m/s at w=1200 nm")
    check(fp_mhz_floor(1, V, 3285) == 1000 and fp_mhz_floor(1, 2400, 1200) == 1000, "1 GHz limits")

    # Domain negative controls
    for bad in ((0, V, 600), (1, V, 50), (1, 0, 600), (101, V, 600)):
        try:
            fp_mhz_floor(*bad)
        except ValueError:
            continue
        raise RuntimeError(f"Expected ValueError for {bad}")
    check(1000 * 100 * 20000 == 2_000_000_000 < (1 << 64), "u64 overflow bound")
    print("  OK domain negative controls and u64 bound (2e9 < 2^64)")

    print("\n=== Gain and Silicon range comparisons ===")
    g_ln, g_vl, g_rk = 1.34, 3218.0, 2.3e4
    print(f"  3218 / 1.34 = {g_vl/g_ln:.2f} (rounded {round(g_vl/g_ln)})")
    print(f"  2.3e4 / 1.34 = {g_rk/g_ln:.2f} (~{math.log10(g_rk/g_ln):.2f} orders of magnitude)")
    span_ratio = (max(fig4d) - min(fig4d)) / (18.0 - 1.0)
    upper_ratio = max(fig4d) / 18.0
    print(f"  Span ratio vs Shin (1-18 GHz): {span_ratio:.4f}")
    print(f"  Upper-limit ratio vs Shin (18 GHz): {upper_ratio:.4f}")
    check(round(g_vl / g_ln) == 2401, "gain ratio")
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
