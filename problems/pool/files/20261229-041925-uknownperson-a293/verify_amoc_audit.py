"""Independent verification script for OpenSciLang pool/legacy-8c016782657e.

Verifies van Westen, Vanderborght, and Dijkstra (2025, ESD 16, 2063-2085;
doi:10.5194/esd-16-2063-2025) using the downloaded Copernicus JATS XML and
Zenodo archive AMOC-SN_v2.zip (doi:10.5281/zenodo.17123475). Zero author
scripts are executed; NetCDF-4 files are read passively with h5py.
"""

from __future__ import annotations

from fractions import Fraction
import hashlib
import io
import json
import math
import pathlib
import re
import zipfile
import h5py
import numpy as np
from scipy.special import ai_zeros

import os
BASE_DIR = pathlib.Path(os.environ.get("AMOC_DATA_DIR", "."))
XML_PATH = BASE_DIR / "esd-16-2063-2025.xml"
ZIP_PATH = BASE_DIR / "AMOC-SN_v2.zip"
ZIP_ROOT = "RenevanWesten-AMOC-Saddle-Node-e063b6e/"


def sha256(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def check_appendix_b() -> dict:
    # Exact first zero of Ai(-z) from scipy.special.ai_zeros
    a1_abs = float(abs(ai_zeros(1)[0][0]))
    alpha_f, alpha_s = 625.0, 2500.0
    # RK4 integration of Eq. (B7): dx/dtau = alpha*(1 - tau) - x^2
    def rk4_blowup(alpha: float, tau0: float = -6.0, dtau: float = 2e-4) -> float:
        tau = tau0
        r0 = alpha * (1.0 - tau)
        x = math.sqrt(r0) + alpha / (4.0 * r0)
        while tau < 20.0:
            h = dtau if x > -5.0 else min(dtau, 0.01 / (x * x + 1.0))
            k1 = alpha * (1.0 - tau) - x * x
            k2 = alpha * (1.0 - (tau + 0.5 * h)) - (x + 0.5 * h * k1) ** 2
            k3 = alpha * (1.0 - (tau + 0.5 * h)) - (x + 0.5 * h * k2) ** 2
            k4 = alpha * (1.0 - (tau + h)) - (x + h * k3) ** 2
            x_next = x + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
            tau_next = tau + h
            if x_next < -1e4:
                return tau_next - 1.0 / x_next
            x, tau = x_next, tau_next
        raise RuntimeError("did not blow up")

    tau_f_rk4 = rk4_blowup(alpha_f)
    tau_s_rk4 = rk4_blowup(alpha_s)
    tau_f_airy = 1.0 + a1_abs * alpha_f ** (-1.0 / 3.0)
    tau_s_airy = 1.0 + a1_abs * alpha_s ** (-1.0 / 3.0)
    c_2333 = 2.333 * (4.0 ** (-1.0 / 3.0))
    c_airy = a1_abs * (4.0 ** (-1.0 / 3.0))
    return {
        "a1_abs": round(a1_abs, 12),
        "tau_f_rk4": round(tau_f_rk4, 6),
        "tau_f_airy": round(tau_f_airy, 6),
        "tau_s_rk4": round(tau_s_rk4, 6),
        "tau_s_airy": round(tau_s_airy, 6),
        "coeff_2333": round(c_2333, 6),
        "coeff_airy": round(c_airy, 6),
        "paper_coeff": 0.177,
        "error_ratio_vs_2333": round(c_2333 / 0.177, 4),
        "paper_implied_drop_pct": round(100.0 * (1.0 - 0.177 / 2.333), 2),
        "true_drop_pct": round(100.0 * (1.0 - 4.0 ** (-1.0 / 3.0)), 2),
        "forcing_overshoot_ratio": round((tau_s_rk4 - 1.0) / (tau_f_rk4 - 1.0), 6),
        "time_overshoot_ratio": round(2.0 * (tau_s_rk4 - 1.0) / (tau_f_rk4 - 1.0), 6),
    }


def check_section4() -> dict:
    CON = Fraction(20, 1) * (1 - Fraction(52, 100)) * Fraction(35, 1)  # 336
    G = (Fraction(25, 1000) + Fraction(32, 1000)) * Fraction(35, 1)    # 1.995
    EFF = Fraction(86, 100)

    def eval_pt(p0, f0, eff):
        nv = p0 * p0 + CON * f0 + G * p0
        raw = ((nv / (2 * p0)) ** 2) / CON
        eff_v = raw / eff
        psn = p0 - nv / (2 * p0)
        base = p0 / 2 - CON * f0 / (2 * p0) - G / 2
        pp0 = base + abs(nv) / (2 * p0)
        pm0 = base - abs(nv) / (2 * p0)
        slope0 = -CON * p0 / nv
        return nv, raw, eff_v, psn, pp0, pm0, slope0

    tot = unstable = neg_fold = 0
    for a10 in range(50, 251):
        p0 = Fraction(a10, 10)
        for f100 in range(-30, 31):
            f0 = Fraction(f100, 100)
            tot += 1
            nv = p0 * p0 + CON * f0 + G * p0
            if nv < 0:
                unstable += 1
            if 2 * p0 * p0 - nv <= 0:
                neg_fold += 1

    c_bl = eval_pt(Fraction(5, 1), Fraction(-30, 100), EFF)
    c_ul = eval_pt(Fraction(5, 1), Fraction(30, 100), EFF)
    obs = eval_pt(Fraction(17, 1), Fraction(-15, 100), Fraction(1, 1))
    cesm_m = eval_pt(Fraction(16, 1), Fraction(22, 100), EFF)
    dfh_min = ((G / 2) ** 2) / CON / EFF
    psi_crit_m03 = (-float(G) + math.sqrt(float(G) ** 2 + 4 * float(CON) * 0.3)) / 2
    fov_crit_5 = -(25.0 + float(G) * 5.0) / float(CON)
    return {
        "CON": float(CON),
        "G": float(G),
        "grid_total": tot,
        "unstable_cells": unstable,
        "unstable_pct": round(100.0 * unstable / tot, 2),
        "neg_fold_cells": neg_fold,
        "neg_fold_pct": round(100.0 * neg_fold / tot, 2),
        "psi_crit_at_m03": round(psi_crit_m03, 4),
        "fov_crit_at_5": round(fov_crit_5, 4),
        "corner_5_m03": {
            "N": float(c_bl[0]),
            "fhc_raw": round(float(c_bl[1]), 4),
            "fhc_eff": round(float(c_bl[2]), 4),
            "psi_plus_0": float(c_bl[4]),
            "psi_minus_0": float(c_bl[5]),
            "dpsi_dfh_0": round(float(c_bl[6]), 3),
        },
        "corner_5_p03": {
            "N": float(c_ul[0]),
            "psi_sn": round(float(c_ul[3]), 4),
        },
        "cesm_mean_paper": {"raw": round(float(cesm_m[1]), 4), "eff": round(float(cesm_m[2]), 4), "psi_sn": round(float(cesm_m[3]), 3)},
        "observed": {"raw": round(float(obs[1]), 4), "eff": round(float(obs[2]), 4), "psi_sn": round(float(obs[3]), 3)},
        "dfh_fovs_min_eff_e2": round(float(dfh_min) * 100.0, 4),
    }


def check_section5_and_nc() -> dict:
    # Verify numpy int64 truncation behavior directly
    arr = np.arange(1, 21)
    arr[-1] = 11.85
    trunc_val = int(arr[-1])

    with zipfile.ZipFile(ZIP_PATH) as z:
        # Read initialisation txt
        init_txt = z.read(ZIP_ROOT + "Data/E-CCM/Initialisation/MOC_box_model_lambda_a_0_0000035.txt").decode("utf-8")
        # Read steady states nc via h5py
        eq_bytes = z.read(ZIP_ROOT + "Data/E-CCM/Steady_states/MOC_box_model_temp_equilibrium_states_lambda_a_0_0000035.nc")
        with h5py.File(io.BytesIO(eq_bytes), "r") as f:
            keys = list(f.keys())
            ea = np.array(f["E_A"]) if "E_A" in f else None
            idx66 = {}
            for k in keys:
                if f[k].ndim == 1 and len(f[k]) > 66:
                    idx66[k] = float(f[k][66])
                elif f[k].ndim == 2 and f[k].shape[0] > 66:
                    idx66[k] = [float(x) for x in f[k][66]]
        # Read continuation 4.9 and 5.0 nc via h5py
        def read_cont(name: str):
            b = z.read(ZIP_ROOT + f"Data/E-CCM/Continuation/Climate_change/Continuation_MOC_box_model_temp_lambda_a_0_000035_p_hosing_100_T_t_0_0_{name}.nc")
            with h5py.File(io.BytesIO(b), "r") as f:
                e_a = np.array(f["E_A"][:])
                qn = np.array(f["q_n"][:])
                # Find crossings at E_A = 0.335 Sv across all branches
                crossings = []
                for b_idx in range(e_a.shape[0]):
                    eb, qb = e_a[b_idx], qn[b_idx]
                    valid = np.isfinite(eb) & np.isfinite(qb) & (np.abs(eb) < 1e10)
                    eb, qb = eb[valid], qb[valid]
                    for i in range(len(eb) - 1):
                        if (eb[i] - 0.335) * (eb[i + 1] - 0.335) <= 0 and eb[i] != eb[i + 1]:
                            t = (0.335 - eb[i]) / (eb[i + 1] - eb[i])
                            val = float(qb[i] + t * (qb[i + 1] - qb[i]))
                            if val > 0:
                                crossings.append(round(val, 4))
                return {"e_a_shape": list(e_a.shape), "crossings_0335": sorted(crossings, reverse=True)}
        c49 = read_cont("T_n_4_9")
        c50 = read_cont("T_n_5_0")

    # Parse T_ts_a and T_n_a from init_txt
    init_lines = [ln.strip() for ln in init_txt.splitlines() if ln.strip()]
    t_vals = [float(ln) for ln in init_lines if re.match(r"^-?\d+\.\d+", ln)]

    # Simulate E-CCM Euler-5d using idx=66 from Zenodo nc
    def sim_eccm(trend, years=1000):
        V_0, V_n, V_s, A = 3e17, 3e15, 9e15, 1e14
        L_xA, L_y, L_xS = 1e7, 1e6, 3e7
        tau, A_GM, f_s, rho_0, kappa = 0.1, 1700.0, -1e-4, 1027.5, 1e-5
        S_0, T_0, eta, alpha, beta = 35.0, 5.0, 3e4, 2e-4, 8e-4
        r_S, r_N, E_S, lam = 1e7, 5e6, 0.17e6, 3.5e-6
        A_t, A_ts, A_s, A_n = A, L_y * L_xA, L_y * L_xS, L_y * L_xA
        T_t_a = T_ts_a = 16.677406762295348
        T_n_a = T_s_a = -2.096541343133797
        # Use idx66 values
        E_A = idx66["E_A"] * 1e6
        S_t, S_n, S_ts, S_s = idx66["S_t"], idx66["S_n"], idx66["S_ts"], idx66["S_s"]
        T_t, T_n, T_ts, T_s, T_d = idx66["T_t"], idx66["T_n"], idx66["T_ts"], idx66["T_s"], idx66["T_d"]
        D = idx66["D"]
        V_t, V_ts = A * D, L_xA * L_y * D / 2.0
        V_d = V_0 - V_n - V_s - V_t - V_ts
        VS_0 = V_0 * S_0
        VS_t, VS_ts, VS_n, VS_s = V_t * S_t, V_ts * S_ts, V_n * S_n, V_s * S_s
        VS_d = VS_0 - VS_n - VS_t - VS_ts - VS_s
        S_d = VS_d / V_d
        OHC_t, OHC_ts = V_t * (T_t + 273.15), V_ts * (T_ts + 273.15)
        OHC_n, OHC_s = V_n * (T_n + 273.15), V_s * (T_s + 273.15)
        OHC_d = V_d * (T_d + 273.15)
        rho_n = rho_0 * (1.0 - alpha * (T_n - T_0) + beta * (S_n - S_0))
        rho_ts = rho_0 * (1.0 - alpha * (T_ts - T_0) + beta * (S_ts - S_0))
        q_Ek = tau * L_xS / (rho_0 * abs(f_s))
        q_e = A_GM * L_xA * D / L_y
        q_U = kappa * A / D
        q_N = eta * (rho_n - rho_ts) * D * D / rho_0
        q_S = q_Ek - q_e
        dt = 86400.0 * 5.0
        nsteps = years * 73
        mn, mx = 1e9, -1e9
        yr725 = yr_end = None
        for step in range(nsteps):
            yr = step / 73.0
            dTn = min(5.0, yr * trend * 0.01)
            HqS = 1.0 if q_S > 0.0 else 0.0
            HmqS = 1.0 if -q_S > 0.0 else 0.0
            HqN = 1.0 if q_N > 0.0 else 0.0
            VS_t += (q_S * (HqS * S_ts + HmqS * S_t) + q_U * S_d - HqN * q_N * S_t + r_S * (S_ts - S_t) + r_N * (S_n - S_t) + 2.0 * E_S * S_0) * dt
            OHC_t += (q_S * (HqS * (T_ts + 273.15) + HmqS * (T_t + 273.15)) + q_U * (T_d + 273.15) - HqN * q_N * (T_t + 273.15) + r_S * (T_ts - T_t) + r_N * (T_n - T_t) - A_t * lam * (T_t - T_t_a)) * dt
            VS_ts += (q_Ek * S_s - q_e * S_ts - q_S * (HqS * S_ts + HmqS * S_t) + r_S * (S_t - S_ts)) * dt
            OHC_ts += (q_Ek * (T_s + 273.15) - q_e * (T_ts + 273.15) - q_S * (HqS * (T_ts + 273.15) + HmqS * (T_t + 273.15)) + r_S * (T_t - T_ts) - A_ts * lam * (T_ts - T_ts_a)) * dt
            VS_n += (HqN * q_N * (S_t - S_n) + r_N * (S_t - S_n) - (E_S + E_A) * S_0) * dt
            OHC_n += (HqN * q_N * (T_t - T_n) + r_N * (T_t - T_n) - A_n * lam * (T_n - (T_n_a + dTn))) * dt
            VS_s += (q_S * (HqS * S_d + HmqS * S_s) + q_e * S_ts - q_Ek * S_s - (E_S - E_A) * S_0) * dt
            OHC_s += (q_S * (HqS * (T_d + 273.15) + HmqS * (T_s + 273.15)) + q_e * (T_ts + 273.15) - q_Ek * (T_s + 273.15) - A_s * lam * (T_s - (T_s_a + dTn))) * dt
            OHC_d += (HqN * q_N * (T_n + 273.15) - q_S * (HqS * (T_d + 273.15) + HmqS * (T_s + 273.15)) - q_U * (T_d + 273.15)) * dt
            D += ((q_U + q_Ek - q_e - HqN * q_N) / (A + 0.5 * L_xA * L_y)) * dt
            VS_d = VS_0 - VS_n - VS_t - VS_ts - VS_s
            V_t, V_ts = A * D, L_xA * L_y * D / 2.0
            V_d = V_0 - V_n - V_s - V_t - V_ts
            S_t, S_ts, S_n, S_s, S_d = VS_t / V_t, VS_ts / V_ts, VS_n / V_n, VS_s / V_s, VS_d / V_d
            T_t, T_ts = OHC_t / V_t - 273.15, OHC_ts / V_ts - 273.15
            T_n, T_s, T_d = OHC_n / V_n - 273.15, OHC_s / V_s - 273.15, OHC_d / V_d - 273.15
            rho_n = rho_0 * (1.0 - alpha * (T_n - T_0) + beta * (S_n - S_0))
            rho_ts = rho_0 * (1.0 - alpha * (T_ts - T_0) + beta * (S_ts - S_0))
            q_e = A_GM * L_xA * D / L_y
            q_U = kappa * A / D
            q_N = eta * (rho_n - rho_ts) * D * D / rho_0
            q_S = q_Ek - q_e
            qN_sv = (1.0 if q_N > 0.0 else 0.0) * q_N / 1e6
            if 500.0 <= yr <= 800.0:
                if qN_sv < mn: mn = qN_sv
                if qN_sv > mx: mx = qN_sv
            if step == 725 * 73:
                yr725 = qN_sv
            if step == nsteps - 1:
                yr_end = qN_sv
        return {"min_500_800": round(mn, 2), "max_500_800": round(mx, 2), "swing": round(mx - mn, 2), "yr725": round(yr725, 2), "yr_end": round(yr_end, 2)}

    # Lag bug simulation
    fc = "0.0"
    loaded = "0.0"
    lag = {}
    for step in range(1000 * 73):
        yr = step / 73.0
        dTn = min(5.0, 5.0 * step / (500 * 73 - 1)) if step < 500 * 73 else 5.0
        tgt = f"{round(dTn, 1):.1f}"
        if fc != tgt:
            loaded = fc
            fc = tgt
        if step in (500 * 73, 800 * 73, 999 * 73):
            lag[round(yr)] = loaded

    return {
        "numpy_arange_truncation": trunc_val,
        "init_txt_head": init_lines[:6],
        "idx66_EA": idx66.get("E_A"),
        "cont_4_9": c49,
        "cont_5_0": c50,
        "sim_11_0": sim_eccm(11.0, 1000),
        "sim_11_85": sim_eccm(11.85, 1000),
        "sim_11_88_1400": sim_eccm(11.88, 1400),
        "sim_11_89_1000": sim_eccm(11.89, 1000),
        "fig11b_lag": lag,
    }


def check_appendix_a() -> dict:
    a = Fraction(2, 10000)
    b = Fraction(8, 10000)
    k = Fraction(2000, 1)
    out = {}
    for dT in (5, 3):
        dTf = Fraction(dT, 1)
        eta_sn = k * a * a * dTf * dTf / (4 * b)
        psi_sn = k * a * dTf / 2
        out[f"dT={dT}"] = {
            "eta_sn": float(eta_sn),
            "psi_sn": float(psi_sn),
            "f_prime_0_plus": float(2 * k * a * dTf),
            "f_prime_0_minus": float(-2 * k * a * dTf),
            "dpsi_deta_0_plus": round(float(b / (a * dTf)), 4),
            "dpsi_deta_0_minus": round(float(-b / (a * dTf)), 4),
        }
    return out


def check_xml_and_table1() -> dict:
    xml = XML_PATH.read_text("utf-8")
    # Extract Table 1 durations
    t1_sum = sum([2200, 2200, 500, 500, 500, 500, 500, 231, 500, 197, 500, 1050, 156, 95, 400, 95, 400, 156, 95, 400, 95, 400])
    # Check key strings in XML
    return {
        "xml_sha256": sha256(XML_PATH.read_bytes()),
        "zip_sha256": sha256(ZIP_PATH.read_bytes()),
        "xml_has_0177": "0.177" in xml,
        "xml_has_2333": "2.333" in xml,
        "xml_has_0534": "0.534" in xml,
        "xml_has_0525": "0.525" in xml,
        "xml_has_1185": "11.85" in xml,
        "table1_sum": t1_sum,
    }


def main() -> None:
    out = {
        "xml_and_table1": check_xml_and_table1(),
        "appendix_b": check_appendix_b(),
        "section4": check_section4(),
        "section5_and_nc": check_section5_and_nc(),
        "appendix_a": check_appendix_a(),
    }
    print(json.dumps(out, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
