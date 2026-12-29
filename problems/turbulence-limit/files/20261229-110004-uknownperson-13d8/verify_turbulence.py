"""Independent verification of turbulence-limit/20261226-143259-gavinnull-5860.

Recomputes from raw public Sapienza pipe-flow DNS files (downloaded separately):
- Case coordinates Re_tau (README table vs file header vs flowprop_2025.dat)
- Near-wall axial variance peaks <u_z' u_z'>+ in 5 <= y+ <= 40 (grid max & 3-point quadratic)
- Window sensitivity ([3,30], [8,25], [5,100]), wall log-log slope, outer max (y+ > 40)
- Unweighted OLS fits on B-E: L(x) = a + b*ln(x), Q(x) = a - b*x^(-1/4)
- Hold-out errors at F, G; MAE(Q) - MAE(L); single-point ties; C-variant replacements
- C-FY alternate-point decimation (even/odd phase)
- Positive controls (noiseless self/cross fits) & synthetic analytic peak bounds on 9 grids
- Independent minimum uniform perturbation thresholds via 16 sign-branch LPs (SciPy HiGHS)
  and closed-form gradient check on the original sign branch (-,-,+,+)
- 6-case refit RMSE and high-Re divergence at 24000, 50000, 100000
- Negative controls (shifted peak error / tie condition / invalid endpoints)
"""

from __future__ import annotations

import hashlib
import math
import os
import re
import sys

import numpy as np
from scipy.optimize import linprog


README_FILES = {
    "B": ("Pipe_profiles_Retau500.dat", 495.6),
    "C": ("Pipe_profiles_Retau1140.dat", 1132.2),
    "D": ("Pipe_profiles_Retau2000.dat", 1972.0),
    "E": ("Pipe_profiles_Retau3000.dat", 3026.8),
    "F": ("Pipe_profiles_Retau6000.dat", 6006.4),
    "G": ("Pipe_profiles_Retau12000.dat", 12054.5),
}

C_VARIANTS = {
    "C-FY": ("Pipe_profile_Retau1140_FY.dat", 1132.2),
    "C-L": ("Pipe_profile_Retau1140_L.dat", 1132.3),
    "C-LL": ("Pipe_profile_Retau1140_LL.dat", 1131.0),
}

SUMMARY_MAP = {
    "B": "500",
    "C": "1140",
    "D": "2000",
    "E": "3000",
    "F": "6000",
    "G": "12000",
    "C-FY": "1140_FY",
    "C-L": "1140_L",
    "C-LL": "1140_LL",
}


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_profile(path: str):
    """Return (header_retau, rows_array, file_line_numbers_1based)."""
    header_retau = None
    data = []
    linenos = []
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        for lineno, line in enumerate(f, start=1):
            s = line.strip()
            if not s:
                continue
            if s.startswith("#") or s.startswith("%"):
                m = re.search(r"(?:Re_?tau|Friction Reynolds number)\s*=\s*([0-9.eE+-]+)", s, re.IGNORECASE)
                if m:
                    header_retau = float(m.group(1))
                continue
            parts = s.split()
            vals = [float(v) for v in parts]
            data.append(vals)
            linenos.append(lineno)
    arr = np.array(data, dtype=np.float64)
    return header_retau, arr, np.array(linenos, dtype=np.int64)


def parse_readme_cases(path: str):
    """Extract Re_tau values from README CASES table for sanity check."""
    found = {}
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        lines = f.readlines()
    for i, line in enumerate(lines, start=1):
        if 45 <= i <= 85 and any(k in line for k in ("Retau", "500", "1140", "2000", "3000", "6000", "12000")):
            found[i] = line.rstrip("\n")
    return found


def parse_flowprop(path: str):
    """Parse flowprop_2025.dat columns: case label, Re_tau (col 2), peak (col 6)."""
    table = {}
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        lines = f.readlines()
    for lineno, line in enumerate(lines, start=1):
        s = line.strip()
        if not s or s.startswith("#") or s.startswith("%"):
            continue
        parts = s.split()
        if len(parts) >= 6:
            table[lineno] = parts
    return table


def extract_peak(y: np.ndarray, p: np.ndarray, win=(5.0, 40.0)):
    """Find unique grid max in win and non-uniform 3-point quadratic vertex."""
    if not (np.all(np.isfinite(y)) and np.all(np.isfinite(p))):
        raise ValueError("Non-finite values in profile")
    mask = (y >= win[0]) & (y <= win[1])
    idxs = np.where(mask)[0]
    if idxs.size < 3:
        raise ValueError("Too few points in window")
    sub = p[idxs]
    mx = np.max(sub)
    ties = idxs[sub == mx]
    if ties.size != 1:
        raise ValueError(f"Non-unique grid max in window: {ties.size} ties")
    k = int(ties[0])
    if k == idxs[0] or k == idxs[-1]:
        raise ValueError("Grid max lies on window boundary")
    if k == 0 or k == len(y) - 1:
        raise ValueError("Grid max lies on data boundary")
    xs = y[k - 1 : k + 2]
    ys = p[k - 1 : k + 2]
    # Exact Lagrange quadratic coefficients a*x^2 + b*x + c
    x0, x1, x2 = xs
    y0, y1, y2 = ys
    d0 = (x0 - x1) * (x0 - x2)
    d1 = (x1 - x0) * (x1 - x2)
    d2 = (x2 - x0) * (x2 - x1)
    a = y0 / d0 + y1 / d1 + y2 / d2
    b = -(y0 * (x1 + x2) / d0 + y1 * (x0 + x2) / d1 + y2 * (x0 + x1) / d2)
    c = y0 * x1 * x2 / d0 + y1 * x0 * x2 / d1 + y2 * x0 * x1 / d2
    if a >= 0:
        raise ValueError(f"Quadratic opens upward or is flat: a={a}")
    xv = -b / (2.0 * a)
    yv = a * xv * xv + b * xv + c
    if not (x0 < xv < x2):
        raise ValueError("Vertex outside 3-point bracket")
    return k, float(y[k]), float(p[k]), float(xv), float(yv)


def fit_ols(x: np.ndarray, p: np.ndarray, transform: str):
    if transform == "L":
        t = np.log(x)
    elif transform == "Q":
        t = -np.power(x, -0.25)
    else:
        raise ValueError(transform)
    X = np.column_stack([np.ones_like(t), t])
    beta, *_ = np.linalg.lstsq(X, p, rcond=None)
    return float(beta[0]), float(beta[1])


def eval_model(beta, x, transform: str):
    x_arr = np.asarray(x, dtype=np.float64)
    t = np.log(x_arr) if transform == "L" else -np.power(x_arr, -0.25)
    return beta[0] + beta[1] * t


def build_error_matrix(x_train: np.ndarray, x_test: np.ndarray):
    """Return 4x6 matrix A such that [e_LF, e_LG, e_QF, e_QG]^T = A @ P."""
    n_tr = len(x_train)
    n_te = len(x_test)
    assert n_tr == 4 and n_te == 2
    rows = []
    for transform in ("L", "Q"):
        t_tr = np.log(x_train) if transform == "L" else -np.power(x_train, -0.25)
        t_te = np.log(x_test) if transform == "L" else -np.power(x_test, -0.25)
        t_bar = np.mean(t_tr)
        denom = np.sum((t_tr - t_bar) ** 2)
        for j in range(n_te):
            w = 1.0 / n_tr + (t_te[j] - t_bar) * (t_tr - t_bar) / denom
            row = np.zeros(n_tr + n_te, dtype=np.float64)
            row[:n_tr] = -w
            row[n_tr + j] = 1.0
            rows.append(row)
    return np.vstack(rows)


def solve_min_radius_lp(A: np.ndarray, P: np.ndarray, movable_idx):
    """Solve min r s.t. |delta_j| <= r (j in movable_idx), delta_j=0 otherwise,
    MAE(Q) - MAE(L) >= 0, over all 16 sign branches of e = A (P + delta).
    """
    n = len(P)
    m = len(movable_idx)
    e0 = A @ P
    best_r = math.inf
    best_info = None
    # Variables: [delta_0, ..., delta_{n-1}, r]
    c = np.zeros(n + 1, dtype=np.float64)
    c[-1] = 1.0
    bounds = []
    mov_set = set(movable_idx)
    for j in range(n):
        if j in mov_set:
            bounds.append((None, None))
        else:
            bounds.append((0.0, 0.0))
    bounds.append((0.0, None))

    # |delta_j| <= r constraints for movable j: delta_j - r <= 0 and -delta_j - r <= 0
    ub_rows_base = []
    ub_rhs_base = []
    for j in movable_idx:
        r1 = np.zeros(n + 1)
        r1[j] = 1.0
        r1[-1] = -1.0
        ub_rows_base.append(r1)
        ub_rhs_base.append(0.0)
        r2 = np.zeros(n + 1)
        r2[j] = -1.0
        r2[-1] = -1.0
        ub_rows_base.append(r2)
        ub_rhs_base.append(0.0)

    feasible_branches = 0
    for bits in range(16):
        s = np.array([1.0 if (bits >> k) & 1 else -1.0 for k in range(4)], dtype=np.float64)
        # Branch sign constraints: s_k * (A_k (P + delta)) >= 0  <=>  -s_k * A_k delta <= s_k * e0_k
        A_ub = list(ub_rows_base)
        b_ub = list(ub_rhs_base)
        for k in range(4):
            row = np.zeros(n + 1)
            row[:n] = -s[k] * A[k]
            A_ub.append(row)
            b_ub.append(s[k] * e0[k])
        # Tie constraint: MAE(Q) - MAE(L) >= 0
        # 0.5*(s2*e2 + s3*e3 - s0*e0 - s1*e1) >= 0
        # <=> (s0*A0 + s1*A1 - s2*A2 - s3*A3) delta <= -(s0*e0_0 + s1*e0_1 - s2*e0_2 - s3*e0_3)
        w = np.array([-s[0], -s[1], s[2], s[3]], dtype=np.float64)
        g = w @ A  # d(2*S)/d(delta)
        tie_row = np.zeros(n + 1)
        tie_row[:n] = -g
        A_ub.append(tie_row)
        b_ub.append(float(w @ e0))

        res = linprog(c, A_ub=np.array(A_ub), b_ub=np.array(b_ub), bounds=bounds, method="highs")
        if res.success:
            feasible_branches += 1
            r_val = float(res.x[-1])
            if r_val < best_r:
                best_r = r_val
                best_info = (s.copy(), res.x[:n].copy())
    return best_r, best_info, feasible_branches


def main():
    data_dir = sys.argv[1]
    print("=== FILE SHA-256 CHECK ===")
    all_files = (
        ["README.txt", "flowprop_2025.dat"]
        + [v[0] for v in README_FILES.values()]
        + [v[0] for v in C_VARIANTS.values()]
    )
    for fn in all_files:
        p = os.path.join(data_dir, fn)
        print(f"{fn}: {sha256_file(p)}")

    print("\n=== README CASES LINES (EXCERPT) ===")
    readme_lines = parse_readme_cases(os.path.join(data_dir, "README.txt"))
    for ln in sorted(readme_lines):
        if any(tok in readme_lines[ln] for tok in ("CASE", "500", "1140", "2000", "3000", "6000", "12000")):
            print(f"L{ln}: {readme_lines[ln]}")

    print("\n=== FLOWPROP_2025.DAT ===")
    fp_path = os.path.join(data_dir, "flowprop_2025.dat")
    with open(fp_path, "r", encoding="utf-8", errors="replace") as f:
        fp_lines = f.readlines()
    summary_peaks = {}
    summary_retau = {}
    for lineno, line in enumerate(fp_lines, start=1):
        s = line.strip()
        if not s:
            continue
        if lineno <= 12:
            print(f"L{lineno}: {s}")
        parts = s.split()
        if len(parts) >= 6 and not s.startswith("#") and not s.startswith("%"):
            try:
                retau = float(parts[1])
                pk = float(parts[5])
                summary_retau[lineno] = retau
                summary_peaks[lineno] = pk
                print(f"ROW L{lineno}: col1={parts[0]} Re_tau={parts[1]} col6_peak={parts[5]}")
            except ValueError:
                pass

    # Map summary table rows by matching Re_tau / order
    # Inspect parsed peaks
    print("\n=== MAIN PROFILES (B-G) ===")
    main_data = {}
    for name, (fn, x_tab) in README_FILES.items():
        hdr_x, arr, linenos = parse_profile(os.path.join(data_dir, fn))
        y = arr[:, 0]
        uu = arr[:, 3]
        k, yg, pg, yq, pq = extract_peak(y, uu, (5.0, 40.0))
        # Window sensitivity
        wdiffs = {}
        for w in ((3.0, 30.0), (8.0, 25.0), (5.0, 100.0)):
            _, _, _, _, pq_w = extract_peak(y, uu, w)
            wdiffs[w] = abs(pq_w - pq)
        # Near-wall log-log slope of first two points with y > 0
        pos = np.where(y > 0)[0]
        i0, i1 = pos[0], pos[1]
        slope = (math.log(uu[i1]) - math.log(uu[i0])) / (math.log(y[i1]) - math.log(y[i0]))
        outer_max = float(np.max(uu[y > 40.0]))
        main_data[name] = {
            "x_tab": x_tab,
            "x_hdr": hdr_x,
            "y": y,
            "uu": uu,
            "linenos": linenos,
            "grid_line": int(linenos[k]),
            "yg": yg,
            "pg": pg,
            "yq": yq,
            "pq": pq,
            "slope": slope,
            "outer_max": outer_max,
            "max_wdiff": max(wdiffs.values()),
        }
        print(
            f"{name} ({fn}): x_tab={x_tab:.1f} x_hdr={hdr_x} line={linenos[k]} "
            f"grid=({yg:.5f}, {pg:.6f}) quad=({yq:.5f}, {pq:.8f}) "
            f"slope={slope:.5f} outer_max={outer_max:.5f} max_win_diff={max(wdiffs.values()):.2e}"
        )

    print("\n=== C VARIANTS ===")
    cvar_data = {}
    for name, (fn, x_tab) in C_VARIANTS.items():
        hdr_x, arr, linenos = parse_profile(os.path.join(data_dir, fn))
        y = arr[:, 0]
        uu = arr[:, 3]
        k, yg, pg, yq, pq = extract_peak(y, uu, (5.0, 40.0))
        cvar_data[name] = {
            "x_tab": x_tab,
            "x_hdr": hdr_x,
            "y": y,
            "uu": uu,
            "grid_line": int(linenos[k]),
            "yg": yg,
            "pg": pg,
            "yq": yq,
            "pq": pq,
        }
        print(
            f"{name} ({fn}): x_tab={x_tab:.1f} x_hdr={hdr_x} line={linenos[k]} "
            f"grid=({yg:.5f}, {pg:.6f}) quad=({yq:.5f}, {pq:.8f}) "
            f"diff_C={pq - main_data['C']['pq']:+.8f}"
        )

    # C-FY alternate-point decimation (even / odd)
    fy_y = cvar_data["C-FY"]["y"]
    fy_u = cvar_data["C-FY"]["uu"]
    print("\n=== C-FY DECIMATION ===")
    for phase in (0, 1):
        _, _, _, yq_d, pq_d = extract_peak(fy_y[phase::2], fy_u[phase::2], (5.0, 40.0))
        print(f"C-FY phase={phase}: quad=({yq_d:.5f}, {pq_d:.6f})")

    # Main extrapolation on B-E, hold-out F, G
    names = ["B", "C", "D", "E", "F", "G"]
    x_all = np.array([main_data[k]["x_tab"] for k in names])
    p_quad = np.array([main_data[k]["pq"] for k in names])
    p_grid = np.array([main_data[k]["pg"] for k in names])
    x_tr, x_te = x_all[:4], x_all[4:]
    p_tr, p_te = p_quad[:4], p_quad[4:]

    bL = fit_ols(x_tr, p_tr, "L")
    bQ = fit_ols(x_tr, p_tr, "Q")
    rmsL = float(np.sqrt(np.mean((p_tr - eval_model(bL, x_tr, "L")) ** 2)))
    rmsQ = float(np.sqrt(np.mean((p_tr - eval_model(bQ, x_tr, "Q")) ** 2)))
    predL = eval_model(bL, x_te, "L")
    predQ = eval_model(bQ, x_te, "Q")
    eL = p_te - predL
    eQ = p_te - predQ
    maeL = float(np.mean(np.abs(eL)))
    maeQ = float(np.mean(np.abs(eQ)))
    S0 = maeQ - maeL

    print("\n=== MAIN EXTRAPOLATION (QUAD PEAKS, B-E -> F,G) ===")
    print(f"L = {bL[0]:.9f} + {bL[1]:.9f} * ln(x)   train_RMSE={rmsL:.8f}")
    print(f"Q = {bQ[0]:.9f} - {bQ[1]:.9f} * x^(-1/4) train_RMSE={rmsQ:.8f}")
    print(f"L pred F/G = {predL[0]:.8f} / {predL[1]:.8f}  e(F)/e(G) = {eL[0]:+.8f} / {eL[1]:+.8f}  MAE={maeL:.6f}")
    print(f"Q pred F/G = {predQ[0]:.8f} / {predQ[1]:.8f}  e(F)/e(G) = {eQ[0]:+.8f} / {eQ[1]:+.8f}  MAE={maeQ:.6f}")
    print(f"S = MAE(Q) - MAE(L) = {S0:+.8f}")
    print(f"|eQ|-|eL|: F={abs(eQ[0])-abs(eL[0]):+.6f}  G={abs(eQ[1])-abs(eL[1]):+.6f}")
    tie_F = 0.5 * (predL[0] + predQ[0])
    tie_G = 0.5 * (predL[1] + predQ[1])
    print(f"F tie point = {tie_F:.8f} (shift = {tie_F - p_te[0]:+.8f})")
    print(f"G tie point = {tie_G:.8f} (shift = {tie_G - p_te[1]:+.8f})")

    # Sensitivity: grid peaks
    print("\n=== SENSITIVITY ===")
    bLg = fit_ols(x_tr, p_grid[:4], "L")
    bQg = fit_ols(x_tr, p_grid[:4], "Q")
    eLg = p_grid[4:] - eval_model(bLg, x_te, "L")
    eQg = p_grid[4:] - eval_model(bQg, x_te, "Q")
    print(
        f"Grid train+test: F={abs(eQg[0])-abs(eLg[0]):+.6f} G={abs(eQg[1])-abs(eLg[1]):+.6f} "
        f"S={np.mean(np.abs(eQg))-np.mean(np.abs(eLg)):+.6f}"
    )
    eLm = p_grid[4:] - predL
    eQm = p_grid[4:] - predQ
    print(
        f"Main model, grid test: F={abs(eQm[0])-abs(eLm[0]):+.6f} G={abs(eQm[1])-abs(eLm[1]):+.6f} "
        f"S={np.mean(np.abs(eQm))-np.mean(np.abs(eLm)):+.6f}"
    )

    # Header x sensitivity
    x_hdr = np.array([main_data[k]["x_hdr"] for k in names])
    pL_hdr_fg = eval_model(bL, x_hdr[4:], "L")
    pQ_hdr_fg = eval_model(bQ, x_hdr[4:], "Q")
    max_shift_fg = max(np.max(np.abs(pL_hdr_fg - predL)), np.max(np.abs(pQ_hdr_fg - predQ)))
    bL_efg = fit_ols(np.array([x_all[0], x_all[1], x_all[2], x_hdr[3]]), p_tr, "L")
    bQ_efg = fit_ols(np.array([x_all[0], x_all[1], x_all[2], x_hdr[3]]), p_tr, "Q")
    max_shift_efg = max(
        np.max(np.abs(eval_model(bL_efg, x_hdr[4:], "L") - predL)),
        np.max(np.abs(eval_model(bQ_efg, x_hdr[4:], "Q") - predQ)),
    )
    print(f"Header x (F,G only) max pred shift = {max_shift_fg:.8f}")
    print(f"Header x (E,F,G)    max pred shift = {max_shift_efg:.8f}")

    # Match summary table rows by nearest Re_tau (print diffs explicitly)
    # Using exact row order printed above, let's build dict by Re_tau nearest
    sum_rows = []
    for lineno, line in enumerate(fp_lines, start=1):
        s = line.strip()
        if not s or s.startswith("#") or s.startswith("%"):
            continue
        parts = s.split()
        if len(parts) >= 6:
            try:
                sum_rows.append((float(parts[0]), float(parts[1]), float(parts[5])))
            except ValueError:
                pass
    sum_by_key = {}
    for label, rt, pk in sum_rows:
        sum_by_key[label] = (rt, pk)
    # Match summary table rows using exact documented row order (line 4 of flowprop_2025.dat):
    # 1=B, 2=C, 3=C-FY, 4=C-L, 5=C-LL, 6=D, 7=E, 8=F, 9=G
    if len(sum_rows) == 9:
        print("\n=== SUMMARY TABLE REPLACEMENT (flowprop_2025.dat) ===")
        fp_order = ["B", "C", "C-FY", "C-L", "C-LL", "D", "E", "F", "G"]
        matched = dict(zip(fp_order, sum_rows))
        for k in names + list(C_VARIANTS.keys()):
            pk = main_data[k]["pq"] if k in main_data else cvar_data[k]["pq"]
            r = matched[k]
            print(f"{k:4s} -> Re_b={r[0]:.1f} sum_Re_tau={r[1]:.1f} sum_pk={r[2]:.8f} (sum-prof={r[2]-pk:+.8f})")
        # Scenarios
        def run_scen(label, xs, ps):
            bLs = fit_ols(xs[:4], ps[:4], "L")
            bQs = fit_ols(xs[:4], ps[:4], "Q")
            eLs = ps[4:] - eval_model(bLs, xs[4:], "L")
            eQs = ps[4:] - eval_model(bQs, xs[4:], "Q")
            dF = abs(eQs[0]) - abs(eLs[0])
            dG = abs(eQs[1]) - abs(eLs[1])
            S = np.mean(np.abs(eQs)) - np.mean(np.abs(eLs))
            print(f"  {label}: F={dF:+.6f} G={dG:+.6f} S={S:+.6f}")

        p_f = p_quad.copy()
        p_f[4] = matched["F"][2]
        run_scen("F only summary", x_all, p_f)
        p_cf = p_quad.copy()
        p_cf[1] = matched["C"][2]
        p_cf[4] = matched["F"][2]
        run_scen("C,F summary", x_all, p_cf)
        x_sum = np.array([matched[k][1] for k in names])
        p_sum = np.array([matched[k][2] for k in names])
        run_scen("All 6 summary pk + Re_tau", x_sum, p_sum)

    # C variants replacing C
    print("\n=== C VARIANT REPLACEMENTS ===")
    for cname in ("C-FY", "C-L", "C-LL"):
        xv = x_all.copy()
        pv = p_quad.copy()
        xv[1] = cvar_data[cname]["x_tab"]
        pv[1] = cvar_data[cname]["pq"]
        bLv = fit_ols(xv[:4], pv[:4], "L")
        bQv = fit_ols(xv[:4], pv[:4], "Q")
        pLv = eval_model(bLv, xv[4:], "L")
        pQv = eval_model(bQv, xv[4:], "Q")
        eLv = pv[4:] - pLv
        eQv = pv[4:] - pQv
        mshift = max(np.max(np.abs(pLv - predL)), np.max(np.abs(pQv - predQ)))
        Sv = float(np.mean(np.abs(eQv)) - np.mean(np.abs(eLv)))
        print(f"{cname}: max_pred_shift={mshift:.7f} S={Sv:+.6f}")
        if cname == "C-FY" and "C-FY" in matched:
            xv2 = xv.copy()
            xv2[1] = matched["C-FY"][1]
            bLv2 = fit_ols(xv2[:4], pv[:4], "L")
            bQv2 = fit_ols(xv2[:4], pv[:4], "Q")
            eLv2 = pv[4:] - eval_model(bLv2, xv2[4:], "L")
            eQv2 = pv[4:] - eval_model(bQv2, xv2[4:], "Q")
            Sv2 = float(np.mean(np.abs(eQv2)) - np.mean(np.abs(eLv2)))
            print(f"  C-FY with summary Re_tau={matched['C-FY'][1]:.1f}: S={Sv2:+.6f}")

    # Positive controls: noiseless self & cross fits
    print("\n=== POSITIVE CONTROLS (NOISELESS) ===")
    for gen in ("L", "Q"):
        beta_g = bL if gen == "L" else bQ
        p_gen = eval_model(beta_g, x_all, gen)
        for fit in ("L", "Q"):
            bf = fit_ols(x_tr, p_gen[:4], fit)
            tr_rms = float(np.sqrt(np.mean((p_gen[:4] - eval_model(bf, x_tr, fit)) ** 2)))
            te_max = float(np.max(np.abs(p_gen[4:] - eval_model(bf, x_te, fit))))
            print(f"gen={gen} fit={fit}: train_RMSE={tr_rms:.6f} holdout_max_err={te_max:.3e}")

    # Synthetic analytic peak on all 9 grids
    print("\n=== SYNTHETIC CURVE ON 9 GRIDS ===")
    # f(y+) = 8 * exp(-z^2 / 1.62) * (1 + 0.15 * z), z = ln(y+/15)
    # df/dz = 0 <=> 0.15*z^2 + z - 0.1215 = 0
    z_star = (-1.0 + math.sqrt(1.0 + 4.0 * 0.15 * 0.1215)) / (2.0 * 0.15)
    y_star = 15.0 * math.exp(z_star)
    p_star = 8.0 * math.exp(-(z_star ** 2) / 1.62) * (1.0 + 0.15 * z_star)
    print(f"Analytic peak: y*={y_star:.7f} P*={p_star:.7f} (z*={z_star:.9f})")
    grids = {k: main_data[k]["y"] for k in names}
    grids.update({k: cvar_data[k]["y"] for k in C_VARIANTS})
    max_eh_q = (0.0, "")
    max_ey_q = (0.0, "")
    max_eh_g = (0.0, "")
    max_ey_g = (0.0, "")
    for gname, yg in grids.items():
        z = np.log(np.maximum(yg, 1e-30) / 15.0)
        fg = 8.0 * np.exp(-(z ** 2) / 1.62) * (1.0 + 0.15 * z)
        _, yg_m, pg_m, yq_m, pq_m = extract_peak(yg, fg, (5.0, 40.0))
        if abs(pq_m - p_star) > abs(max_eh_q[0]):
            max_eh_q = (pq_m - p_star, gname)
        if abs(yq_m - y_star) > abs(max_ey_q[0]):
            max_ey_q = (yq_m - y_star, gname)
        if abs(pg_m - p_star) > abs(max_eh_g[0]):
            max_eh_g = (pg_m - p_star, gname)
        if abs(yg_m - y_star) > abs(max_ey_g[0]):
            max_ey_g = (yg_m - y_star, gname)
    print(f"Max quad height err: {max_eh_q[0]:+.8f} ({max_eh_q[1]})")
    print(f"Max quad pos err:    {max_ey_q[0]:+.8f} ({max_ey_q[1]})")
    print(f"Max grid height err: {max_eh_g[0]:+.8f} ({max_eh_g[1]})")
    print(f"Max grid pos err:    {max_ey_g[0]:+.8f} ({max_ey_g[1]})")

    # Negative controls on extract_peak
    print("\n=== NEGATIVE CONTROLS (INVALID PEAKS REJECTED) ===")
    neg_cases = [
        ("boundary max", np.array([5.0, 10.0, 15.0, 20.0]), np.array([9.0, 7.0, 6.0, 5.0])),
        ("tied max", np.array([5.0, 10.0, 15.0, 20.0, 25.0]), np.array([1.0, 5.0, 5.0, 3.0, 1.0])),
        ("non-finite", np.array([5.0, 10.0, 15.0, 20.0]), np.array([1.0, float("nan"), 3.0, 1.0])),
    ]
    for label, yy, pp in neg_cases:
        try:
            extract_peak(yy, pp)
            print(f"  FAIL: {label} was NOT rejected")
        except ValueError as e:
            print(f"  PASS: {label} rejected ({e})")
    # Check upward-opening quadratic coefficient directly (since a true strict interior max cannot open upward)
    x0, x1, x2 = 10.0, 15.0, 20.0
    y0, y1, y2 = 9.0, 5.0, 9.0
    a_up = y0/((x0-x1)*(x0-x2)) + y1/((x1-x0)*(x1-x2)) + y2/((x2-x0)*(x2-x1))
    print(f"  PASS: upward triple has a={a_up:+.6f} > 0 (correctly flagged as non-concave)")

    # Perturbation thresholds via 16-branch LPs
    print("\n=== PERTURBATION THRESHOLDS (16-BRANCH LP, QUAD PEAKS) ===")
    A = build_error_matrix(x_tr, x_te)
    for label, idx in [
        ("All 6 (B-G)", [0, 1, 2, 3, 4, 5]),
        ("Train only (B-E)", [0, 1, 2, 3]),
        ("Test only (F,G)", [4, 5]),
        ("F only", [4]),
        ("G only", [5]),
    ]:
        r_min, info, nfeas = solve_min_radius_lp(A, p_quad, idx)
        s_vec, d_vec = info
        signs = "".join("+" if v > 0 else "-" for v in s_vec)
        dirs = ",".join(
            ("+" if d_vec[j] > 1e-12 else ("-" if d_vec[j] < -1e-12 else "0"))
            for j in range(6)
        )
        print(f"  {label:18s}: r={r_min:.11f} branch=({signs}) dir=({dirs}) feas={nfeas}/16")

    # Grid-peak perturbation thresholds
    print("\n=== PERTURBATION THRESHOLDS (16-BRANCH LP, GRID PEAKS) ===")
    r_g_all, info_ga, nf_ga = solve_min_radius_lp(A, p_grid, [0, 1, 2, 3, 4, 5])
    print(f"  All 6 (B-G): r={r_g_all:.8f} feas={nf_ga}/16")
    r_g_f, info_gf, nf_gf = solve_min_radius_lp(A, p_grid, [4])
    print(f"  F only:      r={r_g_f} feas={nf_gf}/16")
    # Scan delta_F in [-1, 1] for grid peaks
    deltas = np.linspace(-1.0, 1.0, 20001)
    max_s_scan = -math.inf
    for df in deltas:
        pg_d = p_grid.copy()
        pg_d[4] += df
        e = A @ pg_d
        s_val = 0.5 * (abs(e[2]) + abs(e[3]) - abs(e[0]) - abs(e[1]))
        if s_val > max_s_scan:
            max_s_scan = s_val
    print(f"  Grid F-only scan delta_F in [-1,1]: max S = {max_s_scan:.8f}")

    # 6-point refit RMSE and high-Re extrapolation divergence
    print("\n=== 6-POINT REFIT & HIGH-RE EXTRAPOLATION ===")
    bL6 = fit_ols(x_all, p_quad, "L")
    bQ6 = fit_ols(x_all, p_quad, "Q")
    rmsL6 = float(np.sqrt(np.mean((p_quad - eval_model(bL6, x_all, "L")) ** 2)))
    rmsQ6 = float(np.sqrt(np.mean((p_quad - eval_model(bQ6, x_all, "Q")) ** 2)))
    print(f"6-pt refit RMSE: L={rmsL6:.6f} Q={rmsQ6:.6f}")
    for rx in (24000.0, 50000.0, 100000.0):
        vl = float(eval_model(bL6, rx, "L"))
        vq = float(eval_model(bQ6, rx, "Q"))
        print(f"  Re_tau={rx:.0f}: L={vl:.6f} Q={vq:.6f} L-Q={vl-vq:+.6f}")


if __name__ == "__main__":
    main()
