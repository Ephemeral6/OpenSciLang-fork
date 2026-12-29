"""Independent verification script for legacy-42b158233fbc (Dobler et al., 2026).

Usage:
  python verify_dobler2026.py [--data-dir PATH]

If --data-dir (or VERNAGT_DATA_DIR env var) points to downloaded primary files
(Zenodo DEM_.zip, glacier_bed_2006_.tif; PANGAEA stake_network_1966_2023.txt,
displacement_2018_2023.txt, seasonal_variation_data.txt, velocity_map.nc), the
script recomputes all results directly from the raw archives. Pure analytical
checks run with Python standard library only.
"""

from __future__ import annotations

import argparse
from datetime import date
from fractions import Fraction as F
import hashlib
import io
import math
import os
from pathlib import Path
import statistics
import warnings
import zipfile


def read_pangaea(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    start = 0
    for i, ln in enumerate(lines):
        if ln.strip() == "*/":
            start = i + 1
            break
    header = lines[start].split("\t")
    rows = [dict(zip(header, ln.split("\t"))) for ln in lines[start + 1 :] if ln.strip()]
    return header, rows


def run_analytical_checks() -> None:
    print("== 1. Analytical SIA Prefactor, Rheology A, and Basal Sliding Parity ==")
    a_paper = 2.2e-16
    n_glen = 3
    c_slide = 3.0e-14
    sec_yr = 365.25 * 86400.0
    a_cp2010 = 2.4e-24 * sec_yr
    pref_eq2 = F(2, n_glen + 2)
    pref_surf = F(2, n_glen + 1)
    h_parity = c_slide / (2.0 * a_paper / (n_glen + 2))
    print(f"  Eq.(2) prefactor={pref_eq2} vs surface={pref_surf}; surf/Eq2={pref_surf/pref_eq2} (+25.0%), Eq2 bias=-20.0%")
    print(f"  A_Table2/A_CP2010={a_paper/a_cp2010:.4f}x; parity H={h_parity:.4f} m")

    print("== 2. Appendix D Eq.(D1)-(D3) and Table 4 vs Table 5 ==")
    rx, ry = 50.4, 28.3
    lit_rel = math.hypot(rx, ry)
    lo, hi = math.hypot(rx - 0.05, ry - 0.05), math.hypot(rx + 0.05, ry + 0.05)
    rel_min = (rx * ry) / lit_rel
    rel_45 = math.sqrt(0.25 * (rx * rx + ry * ry))
    print(f"  Eq.(D1) rel={lit_rel:.4f}%, half-ULP=[{lo:.3f}%, {hi:.3f}%] (disjoint from 57% [56.5%, 57.5%])")
    print(f"  First-order sigma_v/v range=[{rel_min:.2f}%, {max(rx, ry):.2f}%], 45deg={rel_45:.2f}%")
    print(f"  Eq.(D1) abs=sqrt(0.6^2+0.6^2)={math.hypot(0.6, 0.6):.4f} m/yr vs exact 0.6000; sqrt(0.15)={math.sqrt(0.15):.4f}")

    t5 = [(31, 0.25), (42, 0.49), (42, 0.12), (12, 0.14), (11, 0.14)]
    ng = sum(n for n, _ in t5)
    rms = math.sqrt(sum(n * u * u for n, u in t5) / ng)
    wmean = sum(n * u for n, u in t5) / ng
    unwmean = statistics.mean(u for _, u in t5)
    print(f"  Table 5 n_g={ng}, sum(n*u^2)={sum(n*u*u for n,u in t5):.4f}, Eq.(D3) RMS={rms:.4f} m/yr (99.3x 0.31 cm)")
    print(f"  Weighted mean={wmean:.4f} m/yr, unweighted 5-row mean={unwmean:.4f} m/yr")

    t5_cal = [
        (31, math.hypot(0.35, 0.35) / ((date(2020, 9, 8) - date(2018, 9, 16)).days / 365.0)),
        (42, math.hypot(0.35, 0.35) / ((date(2022, 8, 23) - date(2021, 9, 25)).days / 365.0)),
        (42, math.hypot(0.35, 0.35) / ((date(2022, 7, 10) - date(2018, 9, 16)).days / 365.0)),
        (12, math.hypot(0.10, 0.10) / 1.0),
        (11, math.hypot(0.10, 0.10) / ((date(2023, 8, 8) - date(2022, 8, 4)).days / 365.0)),
    ]
    t5_t4d = [
        (31, math.hypot(0.35, 0.35) / 2.0),
        (42, math.hypot(0.35, 0.35) / 0.9),
        (42, math.hypot(0.35, 0.35) / 3.8),
        (12, math.hypot(0.10, 0.10) / 1.0),
        (11, math.hypot(0.10, 0.10) / 1.0),
    ]
    print(f"  Eq.(D2) calendar={[round(u,3) for _,u in t5_cal]}, Eq.(D3)={math.sqrt(sum(n*u*u for n,u in t5_cal)/ng):.4f} m/yr")
    print(f"  Eq.(D2) T4_div={[round(u,3) for _,u in t5_t4d]}, Eq.(D3)={math.sqrt(sum(n*u*u for n,u in t5_t4d)/ng):.4f} m/yr")

    print("== 3. Passing Controls & w.e.->i.e. Probe ==")
    u_smb = 0.40 / math.sqrt(2.0)
    u_dem = math.hypot(0.20, 0.10) / 2.0
    u_dyn = math.hypot(u_smb, u_dem)
    print(f"  Sect.4.1: u_SMB={u_smb:.4f}, u_DEM={u_dem:.4f}, u_dyn={u_dyn:.4f} m/yr; Sect.3.5: 520/596={520/596:.4f}")
    print(f"  Taschach -1.48 m/yr w.e. -> {-1.48*1000/900:.4f} m/yr i.e., diff={1.48*(1000/900-1):.4f} m/yr ({1.48*(1000/900-1)/0.54*100:.1f}% of 0.54)")
    print(f"  Grid box 61x61x50m = {(61*50)**2/1e6:.4f} km^2")


def run_raw_data_checks(data_dir: Path) -> None:
    import h5py
    import numpy as np
    from scipy.interpolate import RegularGridInterpolator
    import tifffile

    warnings.filterwarnings("ignore")

    print("== 4. Raw Primary File Checksums ==")
    for fn in [
        "DEM_.zip",
        "glacier_bed_2006_.tif",
        "stake_network_1966_2023.txt",
        "displacement_2018_2023.txt",
        "seasonal_variation_data.txt",
        "velocity_map.nc",
    ]:
        p = data_dir / fn
        if p.exists():
            print(f"  {fn}: {p.stat().st_size} B, sha256={hashlib.sha256(p.read_bytes()).hexdigest()}")

    def read_geotiff(buf_or_path):
        with tifffile.TiffFile(buf_or_path) as tif:
            page = tif.pages[0]
            arr = page.asarray().astype(np.float64)
            scale = page.tags["ModelPixelScaleTag"].value
            tie = page.tags["ModelTiepointTag"].value
            arr[(arr < 0) | (arr > 10000)] = np.nan
            return arr, scale, tie

    print("== 5. Fig. 5 SIA Reproduction from Zenodo DEM_.zip + glacier_bed_2006_.tif ==")
    bed, sc, tie = read_geotiff(data_dir / "glacier_bed_2006_.tif")
    dems = {}
    with zipfile.ZipFile(data_dir / "DEM_.zip") as zf:
        for name in sorted(zf.namelist()):
            if name.endswith(".tif"):
                yr = int("".join(ch for ch in Path(name).stem if ch.isdigit()))
                arr, _, _ = read_geotiff(io.BytesIO(zf.read(name)))
                dems[yr] = arr
    dx, dy = sc[0], sc[1]
    xs = tie[3] + 0.5 * dx + np.arange(bed.shape[1]) * dx
    ys = tie[4] - 0.5 * dy - np.arange(bed.shape[0]) * dy

    _, trows = read_pangaea(data_dir / "stake_network_1966_2023.txt")
    by_stake: dict[str, list[tuple[int, str, float, float]]] = {}
    for r in trows:
        try:
            by_stake.setdefault(r["Stake number"].strip(), []).append(
                (int(r["Date/Time"][:4]), r["Stake row"].strip(), float(r["Easting(UTM)"]), float(r["Northing(UTM)"]))
            )
        except ValueError:
            continue

    def calc_slope(dem, k=5):
        dzdx = np.full_like(dem, np.nan)
        dzdy = np.full_like(dem, np.nan)
        dzdx[:, k:-k] = (dem[:, 2 * k :] - dem[:, : -2 * k]) / (2 * k * dx)
        dzdy[k:-k, :] = (dem[: -2 * k, :] - dem[2 * k :, :]) / (2 * k * dy)
        return np.arctan(np.hypot(dzdx, dzdy))

    a_p, n_g, rho, g, c_s = 2.2e-16, 3, 900.0, 9.81, 3.0e-14
    for sn, yr in [("123", 1969), ("123", 1982), ("154", 1982), ("151", 1990), ("203", 1982), ("231", 1990), ("255", 1990)]:
        pts = sorted(by_stake[sn])
        p0 = [p for p in pts if p[0] == yr][0]
        p1_list = [p for p in pts if p[0] == yr + 1 and p[1] == p0[1]]
        if not p1_list:
            p0_prev = [p for p in pts if p[0] == yr - 1 and p[1] == p0[1]]
            v_obs = math.hypot(p0[2] - p0_prev[0][2], p0[3] - p0_prev[0][3]) if p0_prev else float("nan")
        else:
            v_obs = math.hypot(p1_list[0][2] - p0[2], p1_list[0][3] - p0[3])
        dem = dems[yr]
        slope = calc_slope(dem, k=5)
        col = int(np.argmin(np.abs(xs - p0[2])))
        row = int(np.argmin(np.abs(ys - p0[3])))
        h_m = dem[row, col] - bed[row, col]
        alpha = slope[row, col]
        tau = rho * g * h_m * math.sin(alpha)
        u_def_eq2 = (2 * a_p / (n_g + 2)) * (tau**n_g) * h_m
        u_def_surf = (2 * a_p / (n_g + 1)) * (tau**n_g) * h_m
        u_bas = c_s * (tau**n_g)
        u_tot_eq2 = u_def_eq2 + u_bas
        print(
            f"  Stake {sn} ({yr}): H={h_m:.2f}m alpha={math.degrees(alpha):.2f}deg v_obs={v_obs:.2f} "
            f"u_def(Eq2)={u_def_eq2:.2f} surf={u_def_surf:.2f} u_bas={u_bas:.2f} ({100*u_bas/u_tot_eq2:.1f}%) "
            f"tot(Eq2)={u_tot_eq2:.2f} tot(surf)={u_def_surf+u_bas:.2f} lit_Eq3={-u_tot_eq2:.2f}"
        )

    print("== 6. PANGAEA seasonal_variation_data.txt (Table 3) ==")
    _, srows = read_pangaea(data_dir / "seasonal_variation_data.txt")
    sdict: dict[str, dict[str, tuple[float, float]]] = {}
    for r in srows:
        sdict.setdefault(r["Stakename"].strip(), {})[r["Date/Time"].strip()] = (
            float(r["Easting(UTM)"]),
            float(r["Northing(UTM)"]),
        )
    t3_pub = {
        "Brochkogel1": (3.37, 5.05, 3.14, 1.07, 1.61),
        "Brochkogel2": (3.44, 4.74, 3.03, 1.14, 1.56),
        "Brochkogel3": (4.52, 4.16, 3.22, 1.40, 1.29),
        "Brochkogel4": (4.62, 3.00, None, None, None),
        "Taschach1": (4.54, 2.21, 2.38, 1.91, 0.93),
        "Taschach2": (3.78, 2.39, 2.27, 1.67, 1.05),
        "Taschach3": (3.57, 3.85, 3.09, 1.16, 1.25),
        "Taschach4": (4.12, 3.97, 2.17, 1.90, 1.83),
        "Taschach5": (1.27, 1.52, 1.74, 0.73, 0.87),
        "Taschach6": (1.82, 3.84, 2.11, 0.86, 1.82),
        "Taschach7": (2.24, 3.49, 2.17, 1.03, 1.61),
        "Taschach8": (2.08, 1.95, 1.77, 1.18, 1.10),
    }
    va_365, va_369, va_t3, r_369, r_t3 = [], [], [], [], []
    max_s_err = max_va_err = max_das = 0.0
    for sn, (tj, ta, tv, trj, tra) in t3_pub.items():
        pts = sdict[sn]
        p0, p1, p2 = pts["2022-07-10"], pts["2022-08-04"], pts["2022-09-21"]
        dja = math.hypot(p1[0] - p0[0], p1[1] - p0[1])
        das = math.hypot(p2[0] - p1[0], p2[1] - p1[1])
        max_das = max(max_das, das)
        vja, vas = dja / (25 / 365.0), das / (48 / 365.0)
        max_s_err = max(max_s_err, abs(vja - tj), abs(vas - ta))
        if "2023-08-08" in pts:
            da = math.hypot(pts["2023-08-08"][0] - p1[0], pts["2023-08-08"][1] - p1[1])
            va_365.append(da)
            va_369.append(da / (369 / 365.0))
            va_t3.append(tv)
            max_va_err = max(max_va_err, abs(da - tv))
            r_369.extend([vja / (da / (369 / 365.0)), vas / (da / (369 / 365.0))])
            r_t3.extend([trj, tra])
    print(f"  max_summer_err={max_s_err:.4f}, max_va365_err={max_va_err:.4f}, max_dAS={max_das*100:.1f} cm")
    print(f"  v_a mean: pub={statistics.mean(va_t3):.4f}, d/1.0={statistics.mean(va_365):.4f}, d/(369/365)={statistics.mean(va_369):.4f}")
    print(f"  22 ratios: T3 mean={statistics.mean(r_t3):.4f} (SD={statistics.stdev(r_t3):.4f}), true 369d={statistics.mean(r_369):.4f} (SD={statistics.stdev(r_369):.4f})")

    print("== 7. PANGAEA velocity_map.nc vs 126 displacement_2018_2023.txt vectors ==")
    _, drows = read_pangaea(data_dir / "displacement_2018_2023.txt")
    obs_e, obs_n, obs_ve, obs_vn = [], [], [], []
    for r in drows:
        d0 = date.fromisoformat(r["Time start"].strip()[:10])
        d1 = date.fromisoformat(r["Time end"].strip()[:10])
        e0, e1 = float(r["Easting(UTM) start"]), float(r["Easting(UTM) end"])
        n0, n1 = float(r["Northing(UTM) start"]), float(r["Northing(UTM) end"])
        dt_yr = (d1 - d0).days / 365.0
        obs_e.append(0.5 * (e0 + e1))
        obs_n.append(0.5 * (n0 + n1))
        obs_ve.append((e1 - e0) / dt_yr)
        obs_vn.append((n1 - n0) / dt_yr)
    obs_e, obs_n = np.array(obs_e), np.array(obs_n)
    obs_ve, obs_vn = np.array(obs_ve), np.array(obs_vn)

    with h5py.File(data_dir / "velocity_map.nc", "r") as f:
        sec_yr = 365.25 * 86400.0
        ev = f["east_vel"][:] * sec_yr
        nv = f["north_vel"][:] * sec_yr
        nc_x = f["x"][:]
        nc_y = f["y"][:]
        gt = f["utm32n"].attrs["GeoTransform"].decode()
        print(f"  x=[{nc_x.min():.0f}, {nc_x.max():.0f}] (Northing!), y=[{nc_y.min():.0f}, {nc_y.max():.0f}] (Easting!), GeoTransform='{gt}'")
        spd = np.hypot(ev, nv)
        print(f"  speed max={spd.max():.4f} m/yr, mean(nonzero)={spd[spd>0].mean():.4f} m/yr, nonzero={(spd>0).sum()}/{spd.size}")

    def eval_mode(label, gr, gc, qr, qc, eg, ng_):
        ie = RegularGridInterpolator((gr, gc), eg, bounds_error=False, fill_value=np.nan)
        inn = RegularGridInterpolator((gr, gc), ng_, bounds_error=False, fill_value=np.nan)
        pts = np.column_stack([qr, qc])
        pe, pn = ie(pts), inn(pts)
        ok = np.isfinite(pe) & np.isfinite(pn)
        re_ = np.corrcoef(pe[ok], obs_ve[ok])[0, 1]
        rn_ = np.corrcoef(pn[ok], obs_vn[ok])[0, 1]
        rms = math.sqrt(float(np.mean((pe[ok] - obs_ve[ok]) ** 2 + (pn[ok] - obs_vn[ok]) ** 2)))
        print(f"  {label:30s}: n={ok.sum()}/126, R_e={re_:+.4f}, R_n={rn_:+.4f}, RMS={rms:.4f} m/yr")

    eval_mode("ASC N, ASC E", nc_x, nc_y, obs_n, obs_e, ev, nv)
    eval_mode("GeoTransform DESC N", nc_x, nc_y, obs_n, obs_e, ev[::-1, :], nv[::-1, :])
    eval_mode("CF transposed (row=E, col=N)", nc_y, nc_x, obs_e, obs_n, ev, nv)

    print("== 8. DEM_2018 - DEM_2016 Surface Lowering Scale Check ==")
    diff = (dems[2018] - dems[2016]) / 2.0
    h16 = dems[2016] - bed
    m = np.isfinite(diff) & np.isfinite(h16) & (h16 > 5.0)
    print(f"  All H16>5 median={np.median(diff[m]):.4f} m/yr (n={m.sum()})")
    mtb = m & (xs[None, :] > 638000) & (ys[:, None] > 5192400)
    print(f"  E>638000,N>5192400 H16>5 median={np.median(diff[mtb]):.4f} m/yr (n={mtb.sum()})")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--data-dir", default=os.environ.get("VERNAGT_DATA_DIR", ""))
    args = parser.parse_args()
    run_analytical_checks()
    if args.data_dir:
        dd = Path(args.data_dir)
        if dd.exists():
            run_raw_data_checks(dd)


if __name__ == "__main__":
    main()
