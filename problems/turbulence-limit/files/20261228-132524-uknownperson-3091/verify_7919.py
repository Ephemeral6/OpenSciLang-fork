"""Independent verification of the free-exponent near-wall peak fit (7919).

Uses raw Sapienza stat_new profile files (B-G) and Yao et al. (2023) peaks from
profiles.csv (CC BY 4.0, pipe-y5197-drift attachment). Never runs original scripts.

Computes:
1. Peaks (grid max + 3-pt parabolic vertex in y+ inside 5 <= y+ <= 40) and SHA-256.
2. Profile chi^2(p) for p in [-1, 2] step 0.001 across all 14 dataset/error combos
   (S1, S2, S2b, S3), 95% likelihood-ratio CI (dchi2 <= 3.841), Birge-scaled CI,
   P_inf range across CI.
3. Local 3-point exponents (20,000 Gaussian draws each) for 6 triplets.
4. Sensitivities (grid max, F=9.0852, C-F, C-E+G, B-F, drop Y998).
5. Extrapolation from B-E to F, G (|z| <= 2 range, z_G at p=0 and p=1/4, z_G=0).
6. Prediction envelopes at Re_tau = 20000 and 24000 (S2).
7. B-E single-exponent fit and 4-parameter fit A + B g_p + C / Re_tau on B-G.
8. Controls: noiseless recovery (p = 0, 0.25, 0.5) and 4,000-trial MC coverage
   under S1/S2 (including joint "covers true p and excludes other baseline" rate).
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import brentq


RE0 = 1000.0
ROM_CASES = [
    ("B", "500", 495.6, 192.9),
    ("C", "1140", 1132.2, 50.4),
    ("D", "2000", 1972.0, 45.1),
    ("E", "3000", 3026.8, 26.9),
    ("F", "6000", 6006.4, 18.2),
    ("G", "12000", 12054.5, 6.99),
]
YAO_CASES = [
    ("Y549", 549.0),
    ("Y998", 998.0),
    ("Y2001", 2001.0),
    ("Y5197", 5197.0),
]
ERR_SETTINGS = {
    "S1": (0.0625, 0.0),
    "S2": (0.125, 0.0),
    "S2b": (0.125, 0.025),
    "S3": (0.125, 0.077),
}


def gp(re: np.ndarray, p: float) -> np.ndarray:
    x = re / RE0
    if abs(p) < 1e-12:
        return np.log(x)
    return (1.0 - x ** (-p)) / p


def extract_peak(yp: np.ndarray, var: np.ndarray, lo: float = 5.0, hi: float = 40.0) -> tuple[float, float, float, int]:
    """Return (P_parab, y_parab, P_grid, idx_full) inside lo <= y+ <= hi."""
    mask = (yp >= lo) & (yp <= hi)
    idxs = np.nonzero(mask)[0]
    sub_idx = int(np.argmax(var[idxs]))
    i = int(idxs[sub_idx])
    p_grid = float(var[i])
    # 3-point parabola in y+
    x = yp[i - 1 : i + 2]
    y = var[i - 1 : i + 2]
    a, b, c = np.polyfit(x, y, 2)
    assert a < 0.0, f"Non-concave peak triplet at y+={yp[i]}"
    xv = -b / (2.0 * a)
    pv = a * xv * xv + b * xv + c
    return float(pv), float(xv), p_grid, i


def load_sapienza(pipe_dir: Path) -> dict:
    out = {}
    for label, tag, re_tau, t_avg in ROM_CASES:
        fp = pipe_dir / f"Pipe_profiles_Retau{tag}.dat"
        raw = fp.read_bytes()
        sha = hashlib.sha256(raw).hexdigest()
        rows = []
        for line in raw.decode("utf-8", errors="replace").splitlines():
            s = line.strip()
            if not s or s[0] in "%#*":
                continue
            parts = s.split()
            rows.append((float(parts[0]), float(parts[3])))
        arr = np.array(rows, dtype=np.float64)
        p_par, y_par, p_grd, _ = extract_peak(arr[:, 0], arr[:, 1])
        out[label] = {
            "re": re_tau, "t_avg": t_avg, "p": p_par, "yp": y_par, "p_grid": p_grd, "sha256": sha
        }
    return out


def load_yao(csv_path: Path) -> dict:
    raw = csv_path.read_bytes()
    sha = hashlib.sha256(raw).hexdigest()
    grouped: dict[str, list[tuple[float, float, float]]] = {}
    with open(csv_path, "r", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for row in reader:
            case = row.get("case") or row.get("Case") or row.get("dataset")
            if case not in dict(YAO_CASES):
                continue
            yp_key = "y_plus" if "y_plus" in row else "yp"
            grouped.setdefault(case, []).append(
                (float(row[yp_key]), float(row["uzuz_plus"]), float(row["stdev_uzuz_plus"]))
            )
    out = {"_csv_sha256": sha}
    for label, re_tau in YAO_CASES:
        arr = np.array(sorted(grouped[label], key=lambda t: t[0]), dtype=np.float64)
        p_par, y_par, p_grd, idx = extract_peak(arr[:, 0], arr[:, 1])
        out[label] = {
            "re": re_tau, "p": p_par, "yp": y_par, "p_grid": p_grd, "s_file": float(arr[idx, 2])
        }
    return out


def wls_fit(x_mat: np.ndarray, y: np.ndarray, sigma: np.ndarray) -> tuple[np.ndarray, float, np.ndarray]:
    w = 1.0 / (sigma * sigma)
    xt_w = x_mat.T * w
    cov = np.linalg.inv(xt_w @ x_mat)
    beta = cov @ (xt_w @ y)
    resid = y - x_mat @ beta
    chi2 = float(np.sum(w * resid * resid))
    return beta, chi2, cov


def build_dataset(rom: dict, yao: dict, rom_labels: list[str], yao_labels: list[str], err_name: str, use_grid: bool = False, f_override: float | None = None):
    ys, sigs, res, series = [], [], [], []
    if err_name == "file":
        s_rom, e_extra = 0.0, 0.0
    else:
        s_rom, e_extra = ERR_SETTINGS[err_name]
    for lb in rom_labels:
        d = rom[lb]
        p_val = d["p_grid"] if use_grid else d["p"]
        if lb == "F" and f_override is not None:
            p_val = f_override
        ys.append(p_val)
        sigs.append(math.sqrt((s_rom ** 2) / d["t_avg"] + 0.004 ** 2 + e_extra ** 2))
        res.append(d["re"])
        series.append(0)
    for lb in yao_labels:
        d = yao[lb]
        p_val = d["p_grid"] if use_grid else d["p"]
        ys.append(p_val)
        sigs.append(math.sqrt(d["s_file"] ** 2 + 0.004 ** 2 + e_extra ** 2))
        res.append(d["re"])
        series.append(1)
    return np.array(res), np.array(ys), np.array(sigs), np.array(series)


def profile_p(re: np.ndarray, y: np.ndarray, sigma: np.ndarray, series: np.ndarray, p_grid: np.ndarray, extra_col: np.ndarray | None = None) -> dict:
    has_two = (0 in series) and (1 in series)
    chi2s = np.empty_like(p_grid)
    betas = []
    for i, p in enumerate(p_grid):
        if extra_col is not None and abs(float(p) - 1.0) < 1e-6:
            chi2s[i] = np.inf
            betas.append(np.zeros(2 + int(has_two) + 1))
            continue
        g = gp(re, float(p))
        if has_two:
            cols = [(series == 0).astype(float), (series == 1).astype(float), g]
        else:
            cols = [np.ones_like(re), g]
        if extra_col is not None:
            cols.append(extra_col)
        x_mat = np.column_stack(cols)
        b, c2, _ = wls_fit(x_mat, y, sigma)
        chi2s[i] = c2
        betas.append(b)
    idx_best = int(np.argmin(chi2s))
    c2_min = float(chi2s[idx_best])
    p_best = float(p_grid[idx_best])
    n_par = len(betas[idx_best]) + 1
    dof = len(y) - n_par
    idx0 = int(np.argmin(np.abs(p_grid - 0.0)))
    idx25 = int(np.argmin(np.abs(p_grid - 0.25)))
    ok = p_grid[chi2s - c2_min <= 3.841]
    ci = [float(ok[0]), float(ok[-1])] if len(ok) else None
    birge_ci = None
    if dof > 0 and c2_min / dof > 1.0:
        bf = c2_min / dof
        ok_b = p_grid[(chi2s - c2_min) / bf <= 3.841]
        birge_ci = [float(ok_b[0]), float(ok_b[-1])]
    # P_inf across CI (for single-series or series 0)
    pinf_best = (float(betas[idx_best][0] + betas[idx_best][1 + int(has_two)] / p_best) if p_best > 0 else None)
    pinf_ci = None
    if ci is not None and ci[0] > 0:
        pinfs = []
        for idx_i in np.nonzero(chi2s - c2_min <= 3.841)[0]:
            pv = float(p_grid[idx_i])
            bv = betas[int(idx_i)]
            pinfs.append(float(bv[0] + bv[1 + int(has_two)] / pv))
        pinf_ci = [min(pinfs), max(pinfs)]
    # Envelopes at 20000 and 24000 across 95% CI
    env = {}
    if ci is not None:
        idxs_ok = np.nonzero(chi2s - c2_min <= 3.841)[0]
        for target_re in (20000.0, 24000.0):
            preds = []
            for idx_i in idxs_ok:
                pv = float(p_grid[idx_i])
                bv = betas[int(idx_i)]
                g_t = float(gp(np.array([target_re]), pv)[0])
                preds.append(float(bv[0] + bv[1 + int(has_two)] * g_t))
            env[str(int(target_re))] = [min(preds), max(preds)]
    return {
        "p_best": p_best, "chi2_min": c2_min, "dof": dof,
        "chi2_p0": float(chi2s[idx0]), "chi2_p25": float(chi2s[idx25]),
        "dchi2_p0": float(chi2s[idx0] - c2_min), "dchi2_p25": float(chi2s[idx25] - c2_min),
        "ci_95": ci, "birge_var_factor": (c2_min / dof if dof > 0 else None), "birge_ci_95": birge_ci,
        "pinf_best": pinf_best, "pinf_ci": pinf_ci, "envelopes": env,
    }


def solve_local_p(r1, r2, r3, p1, p2, p3) -> float | None:
    if p2 <= p1 or p3 <= p2:
        return None
    target = (p3 - p2) / (p2 - p1)
    # (r3^-p - r2^-p)/(r2^-p - r1^-p) = target -> monotone in p
    def f(p):
        if abs(p) < 1e-10:
            return math.log(r3 / r2) / math.log(r2 / r1) - target
        return ((r2 / r1) ** (-p) - (r3 / r1) ** (-p)) / (1.0 - (r2 / r1) ** (-p)) - target
    lo, hi = -3.0, 5.0
    if f(lo) * f(hi) > 0:
        return None
    return float(brentq(f, lo, hi, xtol=1e-11))


def local_exponents(rom: dict, yao: dict) -> list[dict]:
    rng = np.random.default_rng(20261228)
    n_mc = 20000
    triplets = [
        ("B C D", rom, ["B", "C", "D"], False),
        ("C D E", rom, ["C", "D", "E"], False),
        ("D E F", rom, ["D", "E", "F"], False),
        ("E F G", rom, ["E", "F", "G"], False),
        ("Y549 Y998 Y2001", yao, ["Y549", "Y998", "Y2001"], True),
        ("Y998 Y2001 Y5197", yao, ["Y998", "Y2001", "Y5197"], True),
    ]
    out = []
    for name, src, lbs, is_yao in triplets:
        r = [src[k]["re"] for k in lbs]
        pm = [src[k]["p"] for k in lbs]
        p0 = solve_local_p(r[0], r[1], r[2], pm[0], pm[1], pm[2])
        rec = {"triplet": name, "p": p0}
        modes = [("file", 0.0, 0.0)] if is_yao else [("S1", 0.0625, 0.0), ("S2", 0.125, 0.0)]
        for mname, s_rom, _ in modes:
            sigs = [
                math.sqrt(src[k]["s_file"] ** 2 + 0.004 ** 2) if is_yao else math.sqrt(s_rom ** 2 / src[k]["t_avg"] + 0.004 ** 2)
                for k in lbs
            ]
            draws = np.array([rng.normal(pm[i], sigs[i], n_mc) for i in range(3)])
            ps = []
            for j in range(n_mc):
                v = solve_local_p(r[0], r[1], r[2], float(draws[0, j]), float(draws[1, j]), float(draws[2, j]))
                if v is not None:
                    ps.append(v)
            pa = np.array(ps)
            rec[mname] = {
                "ci_95": [float(np.percentile(pa, 2.5)), float(np.percentile(pa, 97.5))],
                "prob_lt_0": float(np.mean(pa < 0.0)),
                "valid_draws": len(ps),
            }
        out.append(rec)
    return out


def extrap_be_to_fg(rom: dict, p_grid: np.ndarray) -> dict:
    out = {}
    for err_name in ("S1", "S2", "S2b"):
        re_tr, y_tr, sig_tr, _ = build_dataset(rom, {}, ["B", "C", "D", "E"], [], err_name)
        re_te, y_te, sig_te, _ = build_dataset(rom, {}, ["F", "G"], [], err_name)
        ok_both = []
        zg_list = []
        z0 = {}
        z25 = {}
        for p in p_grid:
            pf = float(p)
            x_tr = np.column_stack([np.ones_like(re_tr), gp(re_tr, pf)])
            beta, _, cov = wls_fit(x_tr, y_tr, sig_tr)
            x_te = np.column_stack([np.ones_like(re_te), gp(re_te, pf)])
            pred = x_te @ beta
            pred_var = np.sum((x_te @ cov) * x_te, axis=1)
            z = (y_te - pred) / np.sqrt(sig_te ** 2 + pred_var)
            zf, zg = float(z[0]), float(z[1])
            zg_list.append(zg)
            if abs(zf) <= 2.0 and abs(zg) <= 2.0:
                ok_both.append(pf)
            if abs(pf - 0.0) < 1e-9:
                z0 = {"zF": zf, "zG": zg}
            if abs(pf - 0.25) < 1e-9:
                z25 = {"zF": zf, "zG": zg}
        idx_zg0 = int(np.argmin(np.abs(zg_list)))
        out[err_name] = {
            "both_abs_z_le_2": [min(ok_both), max(ok_both)] if ok_both else None,
            "p_at_zG0": float(p_grid[idx_zg0]),
            "z_at_p0": z0, "z_at_p25": z25,
        }
    return out


def mc_controls(rom: dict, p_grid_coarse: np.ndarray) -> dict:
    # 1. Noiseless recovery
    re_bg = np.array([rom[k]["re"] for k in ("B", "C", "D", "E", "F", "G")])
    nl = {}
    for p_true in (0.0, 0.25, 0.5):
        y = 8.0 + 0.6 * gp(re_bg, p_true)
        sig = np.full_like(re_bg, 0.02)
        res = profile_p(re_bg, y, sig, np.zeros(len(re_bg), dtype=int), np.linspace(-1, 2, 3001))
        nl[str(p_true)] = {"p_best": res["p_best"], "chi2_min": res["chi2_min"]}
    # 2. Monte Carlo coverage (4000 trials per setting/p_true)
    rng = np.random.default_rng(7919)
    n_tr = 4000
    mc = {}
    # Precompute projection matrices for fast vectorized profile chi^2 over p_grid_coarse
    # (grid step 0.005: 601 points, fast < 1s total!)
    for err_name in ("S1", "S2"):
        s_rom, _ = ERR_SETTINGS[err_name]
        sig = np.array([math.sqrt(s_rom ** 2 / rom[k]["t_avg"] + 0.004 ** 2) for k in ("B", "C", "D", "E", "F", "G")])
        w = 1.0 / (sig * sig)
        # Precompute weighted orthogonalized design vectors for each p
        g_mat = np.array([gp(re_bg, float(p)) for p in p_grid_coarse])  # (P, 6)
        w_sum = np.sum(w)
        g_mean = (g_mat @ w) / w_sum
        gc = g_mat - g_mean[:, None]
        denom = np.sum(gc * gc * w[None, :], axis=1)
        idx0 = int(np.argmin(np.abs(p_grid_coarse - 0.0)))
        idx25 = int(np.argmin(np.abs(p_grid_coarse - 0.25)))
        for p_true, other_idx in ((0.0, idx25), (0.25, idx0)):
            true_idx = idx0 if p_true == 0.0 else idx25
            y_true = 8.0 + 0.6 * gp(re_bg, p_true)
            draws = rng.normal(y_true[None, :], sig[None, :], size=(n_tr, 6))
            y_mean = (draws @ w) / w_sum
            yc = draws - y_mean[:, None]
            sst = np.sum(yc * yc * w[None, :], axis=1)  # (N,)
            # For each trial and p: chi2(p) = sst - (sum w yc gc)^2 / denom
            num = (yc * w[None, :]) @ gc.T  # (N, P)
            chi2_mat = sst[:, None] - (num * num) / denom[None, :]
            chi2_min = np.min(chi2_mat, axis=1)
            cov_true = (chi2_mat[:, true_idx] - chi2_min) <= 3.841
            excl_other = (chi2_mat[:, other_idx] - chi2_min) > 3.841
            mc[f"{err_name}_p{p_true}"] = {
                "coverage_true": float(np.mean(cov_true)),
                "excl_other": float(np.mean(excl_other)),
                "joint_cov_and_excl": float(np.mean(cov_true & excl_other)),
                "both_excl_count": int(np.sum((~cov_true) & excl_other)),
                "median_chi2_min": float(np.median(chi2_min)),
            }
    return {"noiseless": nl, "mc_4000": mc}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--pipe-dir", required=True)
    parser.add_argument("--yao-csv", required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()

    rom = load_sapienza(Path(args.pipe_dir))
    yao = load_yao(Path(args.yao_csv))
    print("=== Peaks (parabolic vertex in y+) ===")
    for k, _, _, _ in ROM_CASES:
        d = rom[k]
        print(f"  {k}: Re={d['re']:7.1f} P={d['p']:.6f} yp={d['yp']:.3f} grid={d['p_grid']:.6f} sha={d['sha256'][:12]}")
    for k, _ in YAO_CASES:
        d = yao[k]
        print(f"  {k}: Re={d['re']:7.1f} P={d['p']:.6f} yp={d['yp']:.3f} s_file={d['s_file']:.6f}")

    p_grid = np.round(np.linspace(-1.0, 2.0, 3001), 6)
    configs = [
        ("BG_S1", ["B", "C", "D", "E", "F", "G"], [], "S1"),
        ("BG_S2", ["B", "C", "D", "E", "F", "G"], [], "S2"),
        ("BG_S2b", ["B", "C", "D", "E", "F", "G"], [], "S2b"),
        ("BG_S3", ["B", "C", "D", "E", "F", "G"], [], "S3"),
        ("CG_S1", ["C", "D", "E", "F", "G"], [], "S1"),
        ("CG_S2", ["C", "D", "E", "F", "G"], [], "S2"),
        ("CG_S2b", ["C", "D", "E", "F", "G"], [], "S2b"),
        ("CG_S3", ["C", "D", "E", "F", "G"], [], "S3"),
        ("DG_S1", ["D", "E", "F", "G"], [], "S1"),
        ("DG_S2", ["D", "E", "F", "G"], [], "S2"),
        ("DG_S2b", ["D", "E", "F", "G"], [], "S2b"),
        ("CG_Y3_S1", ["C", "D", "E", "F", "G"], ["Y998", "Y2001", "Y5197"], "S1"),
        ("CG_Y3_S2", ["C", "D", "E", "F", "G"], ["Y998", "Y2001", "Y5197"], "S2"),
        ("BG_Y4_S2", ["B", "C", "D", "E", "F", "G"], ["Y549", "Y998", "Y2001", "Y5197"], "S2"),
        ("Y4_file", [], ["Y549", "Y998", "Y2001", "Y5197"], "file"),
        ("BE_S1", ["B", "C", "D", "E"], [], "S1"),
        ("BE_S2", ["B", "C", "D", "E"], [], "S2"),
    ]
    profiles = {}
    print("\n=== Profile chi^2(p) ===")
    for name, rlbs, ylbs, ename in configs:
        re, y, sig, ser = build_dataset(rom, yao, rlbs, ylbs, ename)
        res = profile_p(re, y, sig, ser, p_grid)
        profiles[name] = res
        print(f"  {name:>10s}: p={res['p_best']:+.3f} chi2={res['chi2_min']:6.2f}/{res['dof']} p0={res['chi2_p0']:6.2f} p25={res['chi2_p25']:6.2f} CI={res['ci_95']} Pinf={res['pinf_ci']}")

    # Sensitivities (S2 and CF S1)
    sens = {}
    for sname, rlbs, ylbs, ename, ug, fo in [
        ("BG_S2_grid", ["B", "C", "D", "E", "F", "G"], [], "S2", True, None),
        ("CG_S2_grid", ["C", "D", "E", "F", "G"], [], "S2", True, None),
        ("BG_S2_F90852", ["B", "C", "D", "E", "F", "G"], [], "S2", False, 9.0852),
        ("CG_S2_F90852", ["C", "D", "E", "F", "G"], [], "S2", False, 9.0852),
        ("CF_S2", ["C", "D", "E", "F"], [], "S2", False, None),
        ("CF_S1", ["C", "D", "E", "F"], [], "S1", False, None),
        ("CEG_S2", ["C", "D", "E", "G"], [], "S2", False, None),
        ("BF_S2", ["B", "C", "D", "E", "F"], [], "S2", False, None),
        ("BG_Yno998_S2", ["B", "C", "D", "E", "F", "G"], ["Y549", "Y2001", "Y5197"], "S2", False, None),
    ]:
        re, y, sig, ser = build_dataset(rom, yao, rlbs, ylbs, ename, use_grid=ug, f_override=fo)
        sens[sname] = profile_p(re, y, sig, ser, p_grid)

    # 4-parameter fit A + B g_p + C / Re_tau on B-G
    fourp = {}
    for ename in ("S1", "S2"):
        re, y, sig, ser = build_dataset(rom, yao, ["B", "C", "D", "E", "F", "G"], [], ename)
        fourp[ename] = profile_p(re, y, sig, ser, p_grid, extra_col=1000.0 / re)

    loc = local_exponents(rom, yao)
    ext = extrap_be_to_fg(rom, p_grid)
    ctrls = mc_controls(rom, np.round(np.linspace(-1.0, 2.0, 601), 6))

    print("\n=== Local exponents ===")
    for r in loc:
        print(" ", r)
    print("\n=== B-E extrapolation ===")
    print(json.dumps(ext, indent=2))
    print("\n=== Controls ===")
    print(json.dumps(ctrls, indent=2))

    out = {
        "sapienza_peaks": rom,
        "yao_peaks": yao,
        "profiles": profiles,
        "sensitivities": sens,
        "four_param_bg": fourp,
        "local_exponents": loc,
        "extrap_be_to_fg": ext,
        "controls": ctrls,
    }
    Path(args.out).write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nSaved {args.out}")


if __name__ == "__main__":
    main()
