"""Independent verification script for OpenSciLang pool/legacy-ba1e05fc9bf2.

Verifies Conti, Pettas, Dimitrov & Pena (2021, WES 6, 841-866;
doi:10.5194/wes-6-841-2021) using Copernicus JATS XML, ViConDAR V1.0 MATLAB
sources (GitHub tag V1.0 / Zenodo 4889772), and Zenodo 4896514 Python files.
Zero author scripts are executed. Set DWM_DATA_DIR to the downloaded directory.
"""

from __future__ import annotations

from fractions import Fraction
import hashlib
import json
import math
import os
import pathlib
import re

DATA_DIR = pathlib.Path(os.environ.get("DWM_DATA_DIR", "."))


def sha256(p: pathlib.Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def check_sources_and_code() -> dict:
    def lines(name: str) -> list[str]:
        return (DATA_DIR / name).read_text("utf-8", errors="replace").splitlines()

    ct = lines("ConstrainTurbulenceBox_U_S.py")
    mt = lines("MannTensor_lib.py")
    cs = lines("cs_seed1000_av_circ7p_vol30.py")
    glo = lines("getLidarOutput.m")
    inp = lines("InputParameters.m") if (DATA_DIR / "InputParameters.m").is_file() else []
    xml = (DATA_DIR / "wes-6-841-2021.xml").read_text("utf-8")
    plain = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", xml))

    return {
        "hashes": {
            n: {"bytes": (DATA_DIR / n).stat().st_size, "sha256_prefix": sha256(DATA_DIR / n)[:16]}
            for n in ("wes-6-841-2021.xml", "ConstrainTurbulenceBox_U_S.py", "MannTensor_lib.py", "cs_seed1000_av_circ7p_vol30.py", "getLidarOutput.m")
        },
        "input_params_L82": inp[81].strip() if len(inp) >= 82 else None,
        "input_params_fetched": bool(inp),
        "getLidarOutput_L242": glo[241].strip() if len(glo) >= 242 else None,
        "ct_L126": ct[125].strip() if len(ct) >= 126 else None,
        "ct_L198": ct[197].strip() if len(ct) >= 198 else None,
        "ct_L252_253": [ct[251].strip(), ct[252].strip()] if len(ct) >= 253 else None,
        "ct_L347_353": [ct[i].strip() for i in range(346, 353)] if len(ct) >= 353 else None,
        "mt_L142": mt[141].strip() if len(mt) >= 142 else None,
        "mt_L147": mt[146].strip() if len(mt) >= 147 else None,
        "cs_L30_32": [cs[i].strip() for i in range(29, 32)] if len(cs) >= 32 else None,
        "cs_L43": cs[42].strip() if len(cs) >= 43 else None,
        "xml_markers": {
            "k_def_unity": "equal to unity when wake losses are not present" in plain,
            "snr_minus_20": "−20" in xml or "-20 dB" in plain or "20 dB" in plain,
            "snr_snippet": plain[max(0, plain.find("signal-to-noise") - 30):plain.find("signal-to-noise") + 100] if "signal-to-noise" in plain else None,
            "delta_r_gt_10pct": "10 %" in plain and "Delta" in xml,
            "sect422_2_to_7pct": "2 %" in plain and "7 %" in plain,
            "sect423_up_to_6pct": "up to 6 %" in plain,
            "sect423_factor_1_2_2": "1.2" in plain and "compared to the baseline" in plain,
            "conclusions_lt_2pct": "less than 2 %" in plain,
        },
    }


def check_math_and_physics() -> dict:
    # [A] Eq. (4) broken axisymmetry
    DELTA0, SIGMA, R_ROTOR, KM1 = 0.32, 45.0, 89.5, 0.14
    r = SIGMA
    def d2_exact(y, z):
        return -(DELTA0 * y * z / SIGMA**4) * math.exp(-(y * y + z * z) / (2.0 * SIGMA * SIGMA))
    axis_max = max(abs(d2_exact(r * math.cos(math.radians(a)), r * math.sin(math.radians(a)))) for a in (0, 90, 180, 270))
    diag_val = abs(d2_exact(r * math.cos(math.radians(45)), r * math.sin(math.radians(45))))
    rad_shear = R_ROTOR * (DELTA0 * r / SIGMA**2) * math.exp(-0.5)

    # [B] Eqs. (5)-(6) superposition
    u_free = Fraction(6, 1) * (1 - Fraction(1, 1))
    u_wake = Fraction(6, 1) * (1 - Fraction(68, 100))
    u_true = Fraction(6, 1) * Fraction(68, 100)

    # [C] SNR sign flip
    amp_ratio = 10.0 ** (20.0 / 20.0) / 10.0 ** (-20.0 / 20.0)

    # [D] Estimator mismatch & half-ULP bounds
    s = 0.20
    e_ratio = math.exp(s * s)
    var_ratio = (math.exp(2 * s * s) - 1.0) * math.exp(2 * s * s)
    sd_ratio = math.sqrt(var_ratio)
    x_r = math.sqrt(var_ratio + (e_ratio - 1.0) ** 2)
    h2 = Fraction(1, 200)
    cs_mxtb_under = 1 - (Fraction(92, 100) + h2)
    wds_mzsh_gs_vs_base = 1 - (Fraction(94, 100) + h2) / (Fraction(99, 100) - h2)
    xr_max_fac = (Fraction(7, 100) + h2) / (Fraction(7, 100) - h2)

    # [E] Mann chi_11 quadrature
    def hyp2f1_mann(z, terms=55):
        a, b, c = 1.0 / 3.0, 17.0 / 6.0, 4.0 / 3.0
        w = z / (z - 1.0)
        b2 = c - b
        sm = term = 1.0
        for n in range(1, terms + 1):
            term *= (a + n - 1.0) * (b2 + n - 1.0) / ((c + n - 1.0) * n) * w
            sm += term
        return ((1.0 - z) ** (-a)) * sm

    def phi11(k1, k2, k3, gamma=3.9, L=29.4, ae=0.0109):
        k2sq = k1 * k1 + k2 * k2
        k = math.sqrt(k2sq + k3 * k3)
        kL = k * L
        beta = gamma / ((kL ** (2.0 / 3.0)) * math.sqrt(hyp2f1_mann(-(kL ** (-2.0)))))
        k30 = k3 + beta * k1
        k0sq = k2sq + k30 * k30
        k0 = math.sqrt(k0sq)
        kL0 = k0 * L
        C1 = beta * k1 * k1 * (k0sq - 2 * k30 * k30 + beta * k1 * k30) / (k * k * k2sq)
        C2 = (k2 * k0sq / (k2sq ** 1.5)) * math.atan2(beta * k1 * math.sqrt(k2sq), k0sq - k30 * k1 * beta)
        Ek0 = ae * (L ** (5.0 / 3.0)) * (kL0 ** 4) / ((1 + kL0 * kL0) ** (17.0 / 6.0))
        z1 = C1 - (k2 / k1) * C2
        return (Ek0 / (4 * math.pi * k0sq * k0sq)) * (k0sq - k1 * k1 - 2 * k1 * k30 * z1 + k2sq * z1 * z1)

    def chi11(k1, dy, dz, n2=32, n3=64, kmax=0.6):
        dk2 = kmax / n2
        dk3 = 2 * kmax / n3
        re_s = im_s = 0.0
        for i in range(n2):
            k2 = (i + 0.5) * dk2
            w2 = math.cos(k2 * dy) * 2.0 * dk2 * dk3
            for j in range(n3):
                k3 = -kmax + (j + 0.5) * dk3
                p = phi11(k1, k2, k3) * w2
                re_s += p * math.cos(k3 * dz)
                im_s += p * math.sin(k3 * dz)
        return complex(re_s, im_s)

    cp = chi11(0.05, 0.0, +26.0)
    cm = chi11(0.05, 0.0, -26.0)
    nl1 = chi11(0.05, 39.0, 0.0)
    nl2 = chi11(0.05, 52.0, 0.0)

    return {
        "eq4_axis_max": float(f"{axis_max:.3e}"),
        "eq4_diag_45": float(f"{diag_val:.6e}"),
        "radial_shear_dimless": round(rad_shear, 6),
        "u_def_clash_outside_vs_center": [round(abs(1.0 - 0.0) * KM1, 4), round(abs(1.0 - 0.32) * KM1, 4)],
        "eq5_6_free_stream_ms": float(u_free),
        "eq5_6_wake_32pct_ms": [float(u_wake), float(u_true), round(float((u_wake - u_true) / u_true) * 100.0, 2)],
        "snr_amp_factor": amp_ratio,
        "snr_power_factor": amp_ratio * amp_ratio,
        "lognorm_jensen": {"E_ratio": round(e_ratio, 4), "SD": round(sd_ratio, 4), "X_R": round(x_r, 4)},
        "half_ulp_min_under_092_pct": round(float(cs_mxtb_under) * 100.0, 2),
        "half_ulp_min_wds_gs_vs_base_pct": round(float(wds_mzsh_gs_vs_base) * 100.0, 2),
        "half_ulp_max_xr_factor_007_007": round(float(xr_max_fac), 4),
        "table1_grid_fs_Hz": float(Fraction(49, 2)),
        "f_cutoff_Hz": round(6.0 / 358.0, 5),
        "t_cutoff_s": round(358.0 / 6.0, 2),
        "mann_chi11_pz": {"re": round(cp.real, 6), "im": round(cp.imag, 6), "im_frac": round(abs(cp.imag) / abs(cp), 5)},
        "mann_chi11_mz_im": round(cm.imag, 6),
        "mann_chi11_neg_lobes_re": [round(nl1.real, 6), round(nl2.real, 6)],
        "python_tilde_bool": {"tilde_True": ~True, "tilde_False": ~False},
    }


def main() -> None:
    print(json.dumps({"sources": check_sources_and_code(), "math": check_math_and_physics()}, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
