"""Independent verification script for OpenSciLang pool/legacy-d439d36c7cf4.

Verifies Gao et al. (2025, GMD 18, 2569-2586; doi:10.5194/gmd-18-2569-2025)
using the downloaded Copernicus JATS XML, archived Zenodo Python scripts
(10.5281/zenodo.14359763), RRTMG_SW instructions (10.5281/zenodo.14357597),
and lw_strat_4emist_kernel.nc (12.1 MB, 10.5281/zenodo.14913495).
Zero author scripts are executed. The 145 MB sw_strat_4alb_kernel.nc and
400-DPI PDF renders are intentionally skipped to stay within resource limits.

Set GMD_DATA_DIR to the folder containing the downloaded primary files.
"""

from __future__ import annotations

from datetime import datetime
import hashlib
import json
import math
import os
import pathlib
import re
import h5py
import numpy as np

DATA_DIR = pathlib.Path(os.environ.get("GMD_DATA_DIR", "."))
HEATFAC = 8.4391


def sha256(p: pathlib.Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def check_files() -> dict:
    expected = {
        "gmd-18-2569-2025.xml": "4b9fe2e17170d17d",
        "save_kernel_alllev.py": "097fe517665561b0",
        "era5mlsm2_run_rrtmg_sw_alllev_as_eachmon_eachlev.py": "9a00b6aac785b20e",
        "era5mlsm2_run_rrtmg_lw_alllev_eachmon_eachlev.py": "64ff21cce1fd1bf7",
        "m2_run_rrtmg_sw_200hpa_srf_as.py": "5dc07ceb4734c5a9",
        "m2_run_rrtmg_lw_200hpa_srf.py": "cfee0f7ff23489b8",
        "rrtmg_sw_instructions.txt": "9368544de7e57ab4",
        "lw_strat_4emist_kernel.nc": "32c20356a0dfa399",
    }
    out = {}
    for name, pref in expected.items():
        p = DATA_DIR / name
        h = sha256(p)
        out[name] = {"bytes": p.stat().st_size, "sha256_prefix": h[:16], "match": h.startswith(pref)}
    return out


def check_code_and_docs() -> dict:
    def lines_of(name: str) -> list[str]:
        return (DATA_DIR / name).read_text("utf-8", errors="replace").splitlines()

    sk = lines_of("save_kernel_alllev.py")
    sw = lines_of("era5mlsm2_run_rrtmg_sw_alllev_as_eachmon_eachlev.py")
    lw = lines_of("era5mlsm2_run_rrtmg_lw_alllev_eachmon_eachlev.py")
    sw200 = lines_of("m2_run_rrtmg_sw_200hpa_srf_as.py")
    lw200 = lines_of("m2_run_rrtmg_lw_200hpa_srf.py")
    inst = (DATA_DIR / "rrtmg_sw_instructions.txt").read_text("utf-8", errors="replace")

    def find_lines(lns: list[str], pat: str) -> list[tuple[int, str]]:
        return [(i + 1, ln.strip()) for i, ln in enumerate(lns) if pat in ln]

    return {
        "save_kernel_dup_912_7": find_lines(sk, "912.7"),
        "save_kernel_delp_div": find_lines(sk, "/delp*10000"),
        "sw_sza_87_clamp": find_lines(sw, "87"),
        "sw_ssa_overwrite_5e5": find_lines(sw, "0.00005"),
        "sw_ssa_1_line": [ln for ln in find_lines(sw, "ssa") if "1.0" in ln[1] or "1." in ln[1]][:6],
        "sw_co2_line": find_lines(sw, "525*29/44"),
        "sw_inso_scon": find_lines(sw, "inso0["),
        "sw_cld_pert_lev": find_lines(sw, "perturbed_lev"),
        "sw_top_p0": find_lines(sw, "top_p[0]"),
        "lw_mdpn_5850": find_lines(lw, "5850"),
        "lw_emis_1_minus_fal": find_lines(lw, "1 - fts"),
        "lw_cld_pert_lev": find_lines(lw, "perturbed_lev"),
        "sw200_L157": sw200[156].strip() if len(sw200) >= 157 else None,
        "lw200_L139": lw200[138].strip() if len(lw200) >= 139 else None,
        "rrtmg_sw_scon_zero_default": ("1360.85" in inst or "1368.22" in inst) and ("SCON" in inst),
    }


def check_lw_netcdf() -> dict:
    p = DATA_DIR / "lw_strat_4emist_kernel.nc"
    with h5py.File(p, "r") as f:
        keys = sorted(f.keys())
        lat = np.array(f["lat"][:])
        lev = np.array(f["lev"][:])
        ptb = np.array(f["perturbed_lev"][:]) if "perturbed_lev" in f else np.array(f["ptb_lev"][:])
        # Reference run: emisT=0 (269.7 K), month=7 (Aug), lat=7 (0 deg)
        fn_ref = np.array(f["aod_net_flx"][0, 7, :, 7], dtype=float)
        hr_ref = np.array(f["aod_heat_rate"][0, 7, :, 7], dtype=float)
        ref_max_err = max(
            abs(hr_ref[j] - HEATFAC * (fn_ref[j] - fn_ref[j - 1]) / (lev[j] - lev[j - 1]))
            for j in range(1, len(lev))
        )

        # Kernel arrays: shape expected (4, 12, 17, 29, 15)
        aod_net = np.array(f["aod_net_ker"][:], dtype=float)
        aod_rhr = np.array(f["aod_rhr_ker"][:], dtype=float)
        cod_net = np.array(f["cod_net_ker"][:], dtype=float)
        cod_rhr = np.array(f["cod_rhr_ker"][:], dtype=float)

        # j=0 NaNs
        lev0_nan_lw = int(np.isnan(aod_net[:, :, :, 0, :]).sum())
        lev0_tot_lw = int(aod_net[:, :, :, 0, :].size)

        # Cloud kernel non-finite counts
        cod_net_nf = int((~np.isfinite(cod_net)).sum())
        cod_rhr_nf = int((~np.isfinite(cod_rhr)).sum())
        cod_tot = int(cod_net.size)
        cod_hi_nf = int((~np.isfinite(cod_net[:, :, 4:, :, :])).sum())
        cod_hi_tot = int(cod_net[:, :, 4:, :, :].size)

        # Recover delp[j] from Aug lat=0 emisT=0 (index 0, 7, :, :, 7)
        # Minimum nonzero |aod_rhr_ker| across perturbed levels i=0..16 at each response level j=1..28
        prof_rhr_4 = aod_rhr[0, 7, 4, :, 7]
        prof_fn_4 = aod_net[0, 7, 4, :, 7]
        prof_fn_16 = aod_net[0, 7, 16, :, 7]
        delp_rec = np.full(len(lev), np.nan)
        for j in range(1, len(lev)):
            vals = np.abs(aod_rhr[0, :, :, j, 7])
            nz = vals[np.isfinite(vals) & (vals > 0)]
            if len(nz) > 0:
                delp_rec[j] = float(nz.min()) * 10000.0
        # Use ptb[4] = 91.27 hPa -> find matching response level j_p
        j4 = int(np.argmin(np.abs(lev - ptb[4])))
        j16 = int(np.argmin(np.abs(lev - ptb[16])))
        # Diagonal conservation raw vs inverted at j4
        div_raw_j4 = HEATFAC * (prof_fn_4[j4] - prof_fn_4[j4 - 1]) / (lev[j4] - lev[j4 - 1])
        fn_fix_4 = prof_fn_4 * (delp_rec[j4] / delp_rec)
        div_fix_j4 = HEATFAC * (fn_fix_4[j4] - fn_fix_4[j4 - 1]) / (lev[j4] - lev[j4 - 1])
        err_raw_j4 = abs(div_raw_j4 - prof_rhr_4[j4]) / abs(prof_rhr_4[j4])
        err_fix_j4 = abs(div_fix_j4 - prof_rhr_4[j4]) / abs(prof_rhr_4[j4])

        # LW ptb[16] = 9.127 hPa below/above ratio
        lw16_ratio_raw = float(prof_fn_16[28] / prof_fn_16[1])
        lw16_fix_1 = float(prof_fn_16[1] * (delp_rec[j16] / delp_rec[1]))
        lw16_fix_28 = float(prof_fn_16[28] * (delp_rec[j16] / delp_rec[28]))

        # Time/lat spread of diagonal aod_rhr_ker (emisT=0) at 200 hPa (i=0,j=28), 91.27 hPa (i=4,j=24), 19.66 hPa (i=12,j=16)
        def diag_range(i_ptb: int):
            j_resp = int(np.argmin(np.abs(lev - ptb[i_ptb])))
            arr = aod_rhr[0, :, i_ptb, j_resp, :]
            mn, mx = float(np.nanmin(arr)), float(np.nanmax(arr))
            mean = float(np.nanmean(arr))
            return {"p_hPa": round(float(ptb[i_ptb]), 2), "min": round(mn, 2), "max": round(mx, 2), "spread_pct_of_mean": round(100.0 * (mx - mn) / abs(mean), 1) if mean != 0 else None}

        return {
            "keys": keys,
            "lat_len": len(lat),
            "lat_spacing_deg": sorted(set(round(float(b - a), 4) for a, b in zip(lat, lat[1:]))),
            "lat_min_max": [float(lat.min()), float(lat.max())],
            "lev_len": len(lev),
            "aod_net_shape": list(aod_net.shape),
            "ref_max_flux_div_err_Kd": float(f"{ref_max_err:.2e}"),
            "lev0_nan_fraction": f"{lev0_nan_lw}/{lev0_tot_lw}",
            "cod_net_nonfinite": f"{cod_net_nf}/{cod_tot} ({100.0 * cod_net_nf / cod_tot:.2f}%)",
            "cod_rhr_nonfinite": f"{cod_rhr_nf}/{cod_tot} ({100.0 * cod_rhr_nf / cod_tot:.2f}%)",
            "cod_ptb4_to_16_nonfinite": f"{cod_hi_nf}/{cod_hi_tot}",
            "delp_span_200_over_1p1": round(float(delp_rec[28] / delp_rec[1]), 2),
            "lw_ptb4_p_hPa": round(float(ptb[4]), 3),
            "lw_ptb4_raw_err_pct": round(100.0 * float(err_raw_j4), 2),
            "lw_ptb4_fix_err_pct": round(100.0 * float(err_fix_j4), 2),
            "lw_ptb4_diag_rhr": round(float(prof_rhr_4[j4]), 4),
            "lw_ptb4_div_raw": round(float(div_raw_j4), 4),
            "lw_ptb4_div_fix": round(float(div_fix_j4), 4),
            "lw_ptb16_ratio_raw_200_over_1p1": round(lw16_ratio_raw, 2),
            "lw_ptb16_fix_1p1_vs_200": [round(lw16_fix_1, 3), round(lw16_fix_28, 3)],
            "lw_diag_spread": [diag_range(0), diag_range(4), diag_range(12)],
        }


def check_xml_and_theory() -> dict:
    xml = (DATA_DIR / "gmd-18-2569-2025.xml").read_text("utf-8")
    plain = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", xml))
    checks = {
        "fig3_positive_upward": "positive upward" in plain,
        "sect32_manually_set_zero": "manually set to zero" in plain,
        "sect41_5deg": "5°" in plain or "5 " in plain and "intervals" in plain,
        "sect41_lw_no_time_loc": "without distinguishing between time and location" in plain,
        "sect51_close_to_0": "close to 0" in plain,
        "sect51_libRadtran": "libRadtran" in plain,
        "eq5_K_minus_2": "K −2" in plain or "K−2" in plain or "K-2" in plain or "−2" in xml and "5.67" in plain,
        "rrtmg_sw_825": "825" in plain and "50 000" in plain,
    }
    # Table 3 Stefan-Boltzmann
    sb = {}
    for F, te_exp in ((300.0, 269.7), (290.0, 267.4), (200.0, 243.7), (140.0, 222.9)):
        te = (F / 5.670374419e-8) ** 0.25
        sb[str(int(F))] = {"Te_calc": round(te, 3), "Te_table3": te_exp, "match_0p1K": round(te, 1) == te_exp}

    # Double-cos(SZA) check for Fig. 6(a-b)
    def cos_sza(month, hour, lat_deg):
        n_day = datetime(2020, month, 15).timetuple().tm_yday
        delta = -math.asin(0.39779 * math.cos(math.radians(0.98565 * (n_day + 9) + 1.914 * math.sin(math.radians(0.98565 * (n_day - 3))))))
        h_rad = math.radians(15.0 * (hour - 12.0))
        phi = math.radians(lat_deg)
        return math.sin(phi) * math.sin(delta) + math.cos(phi) * math.cos(delta) * math.cos(h_rad)

    fig6 = {}
    for lbl, hr, la in (("T09_30S", 9.0, -30.0), ("T09_0", 9.0, 0.0), ("T09_30N", 9.0, 30.0), ("T12_30N", 12.0, 30.0)):
        mu = cos_sza(1, hr, la)
        fig6[lbl] = {"cos": round(mu, 3), "S0_cos": round(1408.0 * mu, 1), "S0_cos2": round(1408.0 * mu * mu, 1)}

    # Precedence & CO2 checks
    prec_int = "%7.4f" % 0.0123 * 2
    prec_err = False
    try:
        _ = "%7.4f" % 0.0123 * 1.1
    except TypeError:
        prec_err = True

    return {
        "xml_markers": checks,
        "table3_sb": sb,
        "fig6_double_cos": fig6,
        "precedence_bug_int": prec_int,
        "precedence_bug_float_typeerror": prec_err,
        "co2_ppmv": round(525.0 * 29.0 / 44.0, 2),
    }


def main() -> None:
    out = {
        "files": check_files(),
        "code_and_docs": check_code_and_docs(),
        "lw_netcdf": check_lw_netcdf(),
        "xml_and_theory": check_xml_and_theory(),
    }
    print(json.dumps(out, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
