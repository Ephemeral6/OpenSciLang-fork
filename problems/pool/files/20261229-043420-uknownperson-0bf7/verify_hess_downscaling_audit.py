"""Independent verification script for OpenSciLang pool/legacy-2ffb2db02450.

Verifies El Hachem, Seidel & Bardossy (2025, HESS 29, 1335-1357;
doi:10.5194/hess-29-1335-2025) from the official Copernicus JATS XML
(hess-29-1335-2025.xml, SHA-256 d3e9d60ef6bc0e94...) using independent
scipy.integrate.quad, scipy.linalg.sqrtm, and scipy.optimize.brentq routines.
Zero author scripts are executed. Set HESS_DATA_DIR to the folder with the XML.
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import pathlib
import re
import numpy as np
from scipy.integrate import quad
from scipy.linalg import sqrtm
from scipy.optimize import brentq
from scipy.stats import norm

DATA_DIR = pathlib.Path(os.environ.get("HESS_DATA_DIR", "."))


def sheppard_rho_i(rho_g: float, alpha: float) -> float:
    y = float(norm.ppf(alpha))
    val, _ = quad(lambda t: math.exp(-(y * y) / (1.0 + math.sin(t))), 0.0, math.asin(rho_g), epsabs=1e-13, epsrel=1e-13)
    return val / (2.0 * math.pi * alpha * (1.0 - alpha))


def inv_sheppard(rho_i: float, alpha: float) -> float:
    return float(brentq(lambda rg: sheppard_rho_i(rg, alpha) - rho_i, 0.0, 1.0, xtol=1e-12))


def main() -> None:
    xml_path = DATA_DIR / "hess-29-1335-2025.xml"
    xml = xml_path.read_text("utf-8")
    plain = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", xml))

    # Finding 1: Sheppard/tetrachoric integral
    bvals = {str(a): round(sheppard_rho_i(1.0, a), 12) for a in (0.5, 0.8, 0.9)}
    f1 = {}
    for alpha, ris in ((0.5, (0.5,)), (0.9, (0.2, 0.4, 0.5, 0.9))):
        for ri in ris:
            rg_true = inv_sheppard(ri, alpha)
            rg_eq4 = sheppard_rho_i(ri, alpha)
            f1[f"a={alpha},ri={ri}"] = {
                "true_rho_g": round(rg_true, 6),
                "printed_eq4": round(rg_eq4, 6),
                "rel_err_pct": round(100.0 * (rg_eq4 / rg_true - 1.0), 2),
            }

    # Finding 2: Matrix multiplication order
    R = np.array([[1.0, 0.85, 0.60], [0.85, 1.0, 0.75], [0.60, 0.75, 1.0]])
    M = np.array([[1.0, 0.50, 0.25], [0.50, 1.0, 0.70], [0.25, 0.70, 1.0]])
    S = np.real(sqrtm(R))
    T = np.linalg.inv(np.real(sqrtm(M)))
    F_pub = S @ T
    cov_pub = F_pub.T @ M @ F_pub
    stds = np.sqrt(np.diag(cov_pub))
    corr_pub = cov_pub / np.outer(stds, stds)
    F_fix = T @ S
    cov_fix = F_fix.T @ M @ F_fix

    # Finding 3: Eq. (A1) extrapolation
    n_obs = 131400
    u_m, u_m1 = n_obs / (n_obs + 1), (n_obs - 1) / (n_obs + 1)
    z_m, z_m1 = 23.47, 21.47
    lam = -math.log(1.0 - u_m) / z_m
    slope = (u_m - u_m1) / (z_m - z_m1)
    c_printed = slope + u_m
    c_small = (u_m - u_m1) / 0.5 + u_m
    u_test = 0.999999
    z_exp = -math.log(1.0 - u_test) / lam
    z_lin = z_m + (u_test - u_m) / slope

    # Finding 4: Table A2
    dwd_min, hist_max, z_min, z_max = 9.58, 35.53, 7.44, 43.26

    # Finding 5: Table A1 variogram crossings
    clusters = [
        ("C1", 1.06, 22.76, 1.55, 86.45),
        ("C2", 0.99, 7.33, 1.00, 17.05),
        ("C3", 1.01, 13.57, 1.06, 31.82),
    ]
    f5 = {}
    for nm, ps, pr, ms, mr in clusters:
        hc = float(brentq(lambda h: ms * (1 - math.exp(-h / mr)) - ps * (1 - math.exp(-h / pr)), 1.0, 250.0))
        f5[nm] = {
            "sill_inc_pct": round(100.0 * (ms / ps - 1.0), 2),
            "h_cross_km": round(hc, 2),
            "at_100km": [round(ms * (1 - math.exp(-100 / mr)), 4), round(ps * (1 - math.exp(-100 / pr)), 4)],
            "at_200km": [round(ms * (1 - math.exp(-200 / mr)), 4), round(ps * (1 - math.exp(-200 / pr)), 4)],
        }

    # Secondary & duration probe
    p_1 = [11.23, 12.42, 28.71]
    p_1024 = [14.88, 22.81, 29.32]
    arf_shifts = {
        lbl: round(100.0 * ((1.0 + pb / 100.0) / (1.0 + pa / 100.0) - 1.0), 2)
        for lbl, pa, pb in zip(("1h", "2h", "24h"), p_1, p_1024)
    }

    out = {
        "xml_sha256_prefix": hashlib.sha256(xml_path.read_bytes()).hexdigest()[:16],
        "xml_quotes": {
            "euro_cordex_11deg": "EURO-CORDEX 11°" in plain,
            "gcm_100_500_km2": "100 and 500 km 2" in plain,
            "series_15yr_2005_2020": "observed annual series of 15 years (2005–2020)" in plain,
            "smaller_var_larger_range": "smaller variance and a larger range" in plain,
            "rcp_2006_2099": "2006–2099" in plain,
            "tableA2_within_range": "within the range of the recorrelated" in plain,
            "tableA2_nums": all(k in plain for k in ("9.58", "35.53", "7.44", "43.26")),
            "tableA1_nums": all(k in plain for k in ("1.06", "22.76", "1.55", "86.45", "17.05", "31.82")),
            "table2_100km2_nums": "12.75" in plain and "28.99" in plain,
        },
        "finding1_sheppard": {"boundary_rho1": bvals, "cases": f1},
        "finding2_matrix_order": {
            "pub_cov_frob": round(float(np.linalg.norm(cov_pub - R, "fro")), 6),
            "pub_diag": [round(float(x), 6) for x in np.diag(cov_pub)],
            "pub_corr_frob": round(float(np.linalg.norm(corr_pub - R, "fro")), 6),
            "pub_corr_offdiag": [round(float(corr_pub[0, 1]), 6), round(float(corr_pub[0, 2]), 6), round(float(corr_pub[1, 2]), 6)],
            "fix_cov_frob": float(f"{np.linalg.norm(cov_fix - R, 'fro'):.3e}"),
        },
        "finding3_eqA1": {
            "c_printed": round(c_printed, 10),
            "one_minus_c": float(f"{1.0 - c_printed:.3e}"),
            "c_small_gap_05": round(c_small, 10),
            "z_exp": round(z_exp, 4),
            "z_lin": round(z_lin, 4),
        },
        "finding4_tableA2": {
            "min_diff_pct": round(100.0 * (z_min / dwd_min - 1.0), 2),
            "max_diff_pct": round(100.0 * (z_max / hist_max - 1.0), 2),
        },
        "finding5_variograms": f5,
        "secondary": {
            "arf_1024_over_1_shift_pct": arf_shifts,
            "gumbel_y_5yr": round(-math.log(math.log(5.0 / 4.0)), 6),
            "side_100_500_km": [round(math.sqrt(100), 1), round(math.sqrt(500), 2)],
        },
    }
    print(json.dumps(out, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
