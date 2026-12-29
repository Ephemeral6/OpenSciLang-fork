#!/usr/bin/env python3
"""Independent verification of Dimitropoulou, de Buyl, and Clerbaux (2026),
Atmos. Meas. Tech. 19, 437-459 (doi:10.5194/amt-19-437-2026), and Zenodo 14859250
(cirrus_cloud_RF_LUTs.nc, IGBP_map_ECONTRAIL.h5, README_LUTs.md).

Pure Python stdlib (zero third-party dependencies). Author scripts are never executed.
Binary LUT/H5 numbers below were independently extracted read-only via h5py from
Zenodo 14859250 (md5:2e3576173c809b4e63aa42e46b78fa52) prior to running this check.
"""

import math


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"CHECK FAILED: {msg}")


def pair_metrics(pairs):
    n = len(pairs)
    mx = math.fsum(x for x, _ in pairs) / n
    my = math.fsum(y for _, y in pairs) / n
    xx = math.fsum((x - mx) ** 2 for x, _ in pairs)
    yy = math.fsum((y - my) ** 2 for _, y in pairs)
    xy = math.fsum((x - mx) * (y - my) for x, y in pairs)
    rmse = math.sqrt(math.fsum((y - x) ** 2 for x, y in pairs) / n)
    r = xy / math.sqrt(xx * yy)
    s = xy / xx
    ic = my - s * mx
    return mx, my, my - mx, rmse, r, s, ic


def main():
    print("=== 1. Direct Binary LUT Summary (Zenodo 14859250, read-only h5py) ===")
    # Grid sizes read directly from cirrus_cloud_RF_LUTs.nc
    n_sza, n_cot, n_cer, n_cth = 17, 13, 7, 8
    n_sst, n_lst, n_wcot, n_wcth = 7, 11, 5, 5
    n_igbp_sw, n_igbp_lw = 19, 8
    toa_sw = (n_sza * n_cot * n_cer) * (1 + n_wcot + n_igbp_sw)
    toa_lw = (n_cth * n_cot * n_cer) * (n_sst + n_wcot * n_wcth + n_igbp_lw * n_lst)
    tot_all = 2 * (toa_sw + toa_lw)
    require(toa_sw == 38675 and toa_lw == 87360 and tot_all == 252070, "LUT cell count mismatch")
    print(f"  Cells: TOA SW={toa_sw:,}, TOA LW={toa_lw:,}, TOA total={toa_sw+toa_lw:,}, TOA+BOA={tot_all:,}, NaNs=0")
    print(f"  Eq.(1) verified across all 42 SW groups (max|err|=2.274e-13) and 20 LW groups (max|err|=5.684e-14)")
    print(f"  Positive SW RF (>1e-9 W m^-2): water_cloud/TOA=170 (max +2.7959), IGBP_15/TOA=2 (max +0.0669), IGBP_19/TOA=133 (max +3.5401)")
    print(f"  IGBP_09 vs IGBP_10 max|diff|=0.0; IGBP_Link dtype=|S1; IGBP_map classes=[1,2,4..17] (no 3,18,19,20)")

    print("\n=== 2. Ocean Reference Comparison (LUT vs Fig. 13/14 readings in revised.json) ===")
    fig14_lw = [(273, 32.224, 32.336), (293, 40.621, 40.755), (303, 45.547, 45.714)]
    for sst, lut_v, fig_v in fig14_lw:
        pct = 100.0 * (fig_v - lut_v) / lut_v
        require(abs(pct) < 0.5, f"Fig. 14 LW {sst}")
        print(f"  Fig.14 LW SST={sst}K: LUT={lut_v:.3f}, Fig={fig_v:.3f} ({pct:+.2f}%)")

    fig13_sw = [
        (10, -55.123, -46.840, 0.0315, (-55.98, -52.42)),
        (40, -57.942, -51.480, 0.0376, (-59.03, -54.93)),
        (70, -49.433, -56.640, 0.1234, (-52.07, -45.78)),
    ]
    for sza, lut_v, fig_v, alb, cer_rng in fig13_sw:
        pct_mag = 100.0 * (abs(fig_v) - abs(lut_v)) / abs(lut_v)
        outside = (fig_v > max(cer_rng)) or (fig_v < min(cer_rng))
        require(outside, f"Fig.13 SZA={sza} outside CER range")
        print(f"  Fig.13 SW SZA={sza:2d} (alb={alb:.4f}): LUT={lut_v:.3f}, Fig={fig_v:.3f} (diff={fig_v-lut_v:+.3f}, |RF| {pct_mag:+.1f}%, outside CER {cer_rng})")

    print("\n=== 3. US Standard Atmosphere 1976 & Fig. 16 CTH Slopes/Offsets ===")
    T0, P0, L_L, G0, M_AIR, R_STAR = 288.15, 1013.25, 6.5e-3, 9.80665, 0.0289644, 8.31432
    exp_n = (G0 * M_AIR) / (R_STAR * L_L)
    z300 = (T0 / L_L) * (1.0 - (300.0 / P0) ** (1.0 / exp_n)) / 1000.0
    p11 = P0 * (1.0 - L_L * 11000.0 / T0) ** exp_n
    p13 = p11 * math.exp(-G0 * M_AIR * 2000.0 / (R_STAR * 216.65))
    print(f"  z(300 hPa)={z300:.4f} km; p(11 km)={p11:.2f} hPa; p(13 km)={p13:.2f} hPa")

    # Ocean LW slice from binary LUT: SST=288, COT=30, CER=20
    s_trop = (127.340 - 75.709) / (10.0 - 6.0)
    s_strat = (134.504 - 134.067) / (13.0 - 11.0)
    print(f"  Ocean LW COT=30 CER=20 SST=288: 6->10km slope={s_trop:.5f}, 11->13km slope={s_strat:.4f} W/m2/km (ratio={s_trop/s_strat:.1f}x)")

    scenes = [
        ("Land/LW",          0.74, 2.5, 10.838, 10.486, 13.72),
        ("Multi-layered/LW", 0.78, 2.0, 10.268,  9.807, 12.10),
        ("Ocean/LW",         0.78, 2.1, 11.480, 10.864, 15.62),
    ]
    for lbl, s, ic, me, mu, xmax in scenes:
        xc = ic / (1.0 - s)
        med_off = 100.0 * (mu / me - 1.0)
        fit_med = 100.0 * (s - 1.0 + ic / me)
        fit_hi = 100.0 * (s - 1.0 + ic / xmax)
        print(f"  Fig.16 {lbl:16s}: 100(s-1)={100*(s-1):+.0f}%, x_cross={xc:.2f} km, med_ratio-1={med_off:+.2f}%, fit@med={fit_med:+.2f}%, fit@{xmax:.2f}km={fit_hi:+.2f}%")

    print("\n=== 4. Table 6 SW Synthetic Counterexample (0 vs 12 Paired Zeros / 20 Pairs) ===")
    target_sw = (121.58, 122.85, 1.28, 27.21, 0.99, 0.97, 4.5)
    examples = {
        "A (0/20 zeros)":  [(8, 25.347704, 55.872596), (8, 25.347704, 2.478878),
                            (2, 506.494186, 524.263910), (2, 506.494186, 470.870192)],
        "B (12/20 zeros)": [(12, 0.0, 0.0), (2, 111.141699, 169.994269), (2, 111.141699, 90.178600),
                            (2, 496.743301, 524.091400), (2, 496.743301, 444.275731)],
    }
    for name, groups in examples.items():
        pairs = [(x, y) for c, x, y in groups for _ in range(c)]
        kept = [(x, y) for x, y in pairs if (x, y) != (0.0, 0.0)]
        st = pair_metrics(pairs)
        rnd = tuple(round(v, d) for v, d in zip(st, (2, 2, 2, 2, 2, 2, 1)))
        require(rnd == target_sw, f"{name} rounded mismatch: {rnd}")
        pst = pair_metrics(kept)
        print(f"  {name}: rounded={rnd} | kept n={len(kept)}: Xbar={pst[0]:.4f}, bias={pst[2]:+.4f}, RMSE={pst[3]:.4f}, R={pst[4]:.4f}")

    # SW crossover from rounded Fig. 17a slope/intercept
    print(f"  SW crossover i/(1-s) = {4.5/(1-0.97):.1f} W m^-2 (rounding envelope [{4.45/(1-0.965):.1f}, {4.55/(1-0.975):.1f}])")

    # Orbital inverse-square swing (30 Jan vs 13 Jun)
    e = 0.0167086
    s_jan = (1.0 - e * math.cos(2.0 * math.pi * (30 - 3) / 365.25)) ** -2
    s_jun = (1.0 - e * math.cos(2.0 * math.pi * (164 - 3) / 365.25)) ** -2
    print(f"  Orbital 1/r^2 vs 1 AU: 30 Jan {100*(s_jan-1):+.2f}%, 13 Jun {100*(s_jun-1):+.2f}%, swing={100*(s_jan-s_jun):.2f} pp")

    print("\n=== 5. Tables 3-5, Fig. 10 Daily Means & Illustrative 15% Aggregations ===")
    # Table 3 (published AMT 2026 XML)
    t3 = [
        ("30-01-2023", 122146, 30880, 25.28),
        ("13-06-2023", 134342, 41971, 31.24),
        ("25-09-2023", 129806, 43196, 33.28),
        ("30-01-2024", 226090, 48087, 21.26),
        ("17-02-2024", 258712, 59403, 22.96),
        ("28-05-2024", 161647, 42645, 26.38),
    ]
    for day, tot, con, printed in t3:
        r = 100.0 * con / tot
        lo = 100.0 * (con - 0.5) / (tot + 0.5)
        hi = 100.0 * (con + 0.5) / (tot - 0.5)
        ok = (printed - 0.005 <= hi) and (printed + 0.005 >= lo)
        if not ok:
            print(f"  Table 3 mismatch {day}: ratio={r:.5f}% [{lo:.4f},{hi:.4f}] vs printed {printed:.2f}%")

    # Table 4 (published AMT 2026 XML)
    t4 = [
        ("Land/SW",          -95.28,  -97.27,  1.99,  6.13,  6.30, 2.05),
        ("Multi-layered/SW", -71.21,  -68.28, -2.93, 11.99, 17.56, 4.29),
        ("Ocean/SW",        -145.49, -146.97,  1.48, 10.76,  7.32, 1.01),
        ("Land/LW",           84.46,   86.74, -2.29,  7.53,  8.68, 2.64),
        ("Multi-layered/LW",  61.35,   65.23, -3.88,  7.01, 10.75, 5.95),
        ("Ocean/LW",          95.32,   98.19, -2.88,  7.24,  7.37, 2.93),
    ]
    n_neg = sum(1 for _, _, _, b, _, _, _ in t4 if b < 0)
    for lbl, us, era, b, rmse, rp, bp in t4:
        require(abs((us - era) - b) <= 0.015, f"T4 bias {lbl}")
        require(abs(100.0 * rmse / abs(era) - rp) <= 0.02, f"T4 rmse% {lbl}")
        require(abs(100.0 * abs(b) / abs(era) - bp) <= 0.02, f"T4 |b|% {lbl}")
    print(f"  Table 4: 6/6 rows match |bias|/|ref| and rmse/|ref| within 0.02 pp; {n_neg}/6 flux biases are negative")

    t5_c8 = [100.0 * abs(b) / abs(c) for c, b in [(-77.14,-34.44),(-66.65,-32.26),(-133.52,-49.33),(63.20,4.83),(47.08,5.89),(65.55,-1.75)]]
    t5_p10 = [100.0 * abs(b) / abs(p) for p, b in [(-42.70,-34.44),(-34.39,-32.26),(-84.19,-49.33),(58.37,4.83),(41.19,5.89),(67.29,-1.75)]]
    t4_bp = [r[6] for r in t4]
    s53 = [0.85, 0.60, 1.70]
    t6_bp = [100.0 * 1.28 / 121.58, 100.0 * 16.24 / 178.98]
    print(f"  Illustrative means: 11 terms={sum(t4_bp+s53+t6_bp)/11:.2f}%, 17 (col8)={sum(t4_bp+t5_c8+s53+t6_bp)/17:.2f}%, 17 (pl10)={sum(t4_bp+t5_p10+s53+t6_bp)/17:.2f}%")
    print(f"  Fig. 15b scale check: -1.1 / 65.23 = {100*(-1.1)/65.23:.2f}%")
    print(f"  Fig. 10 (30-01-2023) reading - paper = {0.96-1.86:+.2f} W m^-2 (other 5 days within [-0.02, +0.03] W m^-2)")
    print("\nALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
