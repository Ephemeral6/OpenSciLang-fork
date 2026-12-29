#!/usr/bin/env python3
"""Independent verification script for Johansson et al. (2021),
Geosci. Model Dev., 14, 4087-4101 (doi:10.5194/gmd-14-4087-2021),
and OpenSciLang legacy-9823885ca8f3.

Pure Python 3.12 stdlib only. Zero author code is executed.
"""

import bisect
import math


def check(cond: bool, msg: str) -> None:
    if not cond:
        raise SystemExit(f"CHECK FAILED: {msg}")


def main() -> None:
    print("=== [1] All-sky vs conditional cloudy-only CRH (Eq. 1, p. 4090) ===")
    for name, f_col, hr_clo, hr_clr in [
        ("Open ocean / deserts", 0.20, -0.80, -0.30),
        ("Marine stratocumulus", 0.60, -2.50, -0.50),
        ("Tropical mean", 0.70, +0.40, -0.60),
        ("ITCZ / deep convection", 0.90, +0.90, -0.60),
    ]:
        crh_all = f_col * (hr_clo - hr_clr)
        crh_cond = hr_clo - hr_clr
        ratio = crh_cond / crh_all
        check(abs(ratio - 1.0 / f_col) < 1e-12, f"1/f_col for {name}")
        print(f"  {name:24s} f={f_col:.2f}: all={crh_all:+.4f}, cond={crh_cond:+.4f}, infl={ratio:.3f}x ({(ratio-1)*100:+.1f}%)")
    # ENSO anomaly omission
    f0, df, dhr = 0.60, 0.25, 1.50
    anom_all = (f0 + df) * dhr - f0 * dhr
    anom_cond = dhr - dhr
    check(abs(anom_all - 0.375) < 1e-12 and anom_cond == 0.0, "ENSO anomaly")
    print(f"  ENSO (df=+0.25, dHR=+1.50): all-sky anom={anom_all:+.3f} vs cond={anom_cond:+.3f} K/d")

    print("\n=== [2] Eq. (2) missing 10^3 g/kg factor ===")
    rd, rv = 287.04, 461.0
    p_pa, t_k, qv, ciwc = 23049.4, 225.96, 7.733e-5, 7.110e-6
    tv = t_k * (1.0 + (rv / rd - 1.0) * qv)
    rho_kgm3 = p_pa / (rd * tv)
    iwc_lit = ciwc * rho_kgm3
    iwc_gm3 = ciwc * rho_kgm3 * 1000.0
    check(abs(iwc_gm3 / iwc_lit - 1000.0) < 1e-12, "1000x factor")
    print(f"  z=11280 m mean-profile: rho={rho_kgm3:.4f} kg/m^3, lit={iwc_lit:.4e} kg/m^3, x1000={iwc_gm3:.6f} g/m^3")

    print("\n=== [3] NOAA ERSSTv5 ONI v5 vs calcSat.py L22-23 ===")
    code_ensop = {(2007, 1), (2007, 2), (2009, 6), (2009, 7), (2009, 8), (2009, 9), (2009, 10), (2009, 11), (2009, 12), (2010, 1), (2010, 2)}
    code_enson = {(2007, m) for m in range(6, 13)} | {(2008, m) for m in (1, 2, 3, 4, 5, 12)} | {(2009, 1), (2009, 2)} | {(2010, m) for m in range(6, 13)}
    # Official centered-30yr ONI v5 table (enso/oni/v5/)
    oni_v5_page = {
        2007: [0.7, 0.2, -0.1, -0.3, -0.4, -0.5, -0.6, -0.8, -1.1, -1.3, -1.5, -1.6],
        2008: [-1.6, -1.5, -1.3, -1.0, -0.8, -0.6, -0.4, -0.2, -0.2, -0.4, -0.6, -0.7],
        2009: [-0.8, -0.8, -0.6, -0.3, 0.0, 0.3, 0.5, 0.6, 0.7, 1.0, 1.4, 1.6],
        2010: [1.5, 1.2, 0.8, 0.4, -0.2, -0.7, -1.0, -1.3, -1.6, -1.6, -1.6, -1.5],
    }
    p_pos = {(y, m) for y, vs in oni_v5_page.items() for m, v in enumerate(vs, 1) if v >= 0.5}
    p_neg = {(y, m) for y, vs in oni_v5_page.items() for m, v in enumerate(vs, 1) if v <= -0.5}
    print(f"  code counts: ENSOP={len(code_ensop)} (sat excl 2009-12 -> {len(code_ensop)-1}), ENSON={len(code_enson)}")
    print(f"  oni/v5/ page: ENSOP={len(p_pos)} (excl 2009-12 -> {len(p_pos)-1}), ENSON={len(p_neg)}")
    print(f"  ENSOP extra={sorted(code_ensop - p_pos)}, missing={sorted(p_pos - code_ensop)}")
    print(f"  ENSON extra={sorted(code_enson - p_neg)}, missing={sorted(p_neg - code_enson)}")
    # Compare with oni.ascii.txt (fixed/updated base period)
    oni_ascii = {
        2007: [0.62, 0.19, -0.12, -0.32, -0.34, -0.41, -0.49, -0.77, -1.05, -1.38, -1.57, -1.72],
        2008: [-1.76, -1.61, -1.37, -1.05, -0.85, -0.56, -0.33, -0.20, -0.25, -0.36, -0.57, -0.79],
        2009: [-0.89, -0.84, -0.63, -0.35, 0.03, 0.34, 0.50, 0.56, 0.66, 0.92, 1.31, 1.50],
        2010: [1.47, 1.21, 0.88, 0.38, -0.16, -0.66, -0.98, -1.24, -1.43, -1.54, -1.57, -1.48],
    }
    a_pos = {(y, m) for y, vs in oni_ascii.items() for m, v in enumerate(vs, 1) if round(v, 1) >= 0.5}
    a_neg = {(y, m) for y, vs in oni_ascii.items() for m, v in enumerate(vs, 1) if round(v, 1) <= -0.5}
    print(f"  oni.ascii.txt (1-dp rounded): ENSOP={len(a_pos)}, ENSON={len(a_neg)}, diff vs oni/v5/: neg={sorted(p_neg - a_neg)}")

    print("\n=== [4] Regridding coordinate shifts & area weighting ===")
    sat_centers = [240 * ih + 120 for ih in range(125)]
    sat_reg = [0.5 * (sat_centers[2 * k + 1] + sat_centers[2 * k + 2]) for k in range(43)]
    mod_h = [240 + 480 * k for k in range(43)]
    dz = [s - m for s, m in zip(sat_reg, mod_h)]
    check(all(d == 240.0 for d in dz), "dz == 240 m")
    sat_edges = [240 * ih for ih in range(125)]
    dz_edge = [0.5 * (sat_edges[2 * k + 1] + sat_edges[2 * k + 2]) - mod_h[k] for k in range(43)]
    check(all(d == 120.0 for d in dz_edge), "dz_edge == 120 m")
    print(f"  vertical shift: bin-center +{dz[0]:.0f} m, bottom-edge +{dz_edge[0]:.0f} m (all 43 levels)")
    sat_lon = list(range(360))
    for lbl, nlon in (("T511", 1024), ("T255", 512)):
        mod_lon = [j * 360.0 / nlon for j in range(nlon)]
        ind = [bisect.bisect_left(sat_lon, x) for x in mod_lon]
        sh = []
        for i in range(360):
            if i == 0:
                sel = [mod_lon[j] - 360.0 if mod_lon[j] > 180.0 else mod_lon[j] for j, ix in enumerate(ind) if ix in (0, 360)]
            else:
                sel = [mod_lon[j] for j, ix in enumerate(ind) if ix == i]
            sh.append(sum(sel) / len(sel) - (i + 0.5))
        print(f"  longitude shift {lbl}: mean(1..359)={sum(sh[1:])/359:+.4f} deg, bin0={sh[0]:+.4f} deg")
    print(f"  sat lat range(-30,31): {len(range(-30,31))} bins, 1/cos(30)={1/math.cos(math.radians(30)):.4f}x")
    print("ALL T2 INDEPENDENT CHECKS PASSED.")


if __name__ == "__main__":
    main()
