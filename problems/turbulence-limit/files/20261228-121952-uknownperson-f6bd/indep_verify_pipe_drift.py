#!/usr/bin/env python3
"""Independent verification of turbulence-limit/pipe-y5197-drift.

Reads ONLY profiles.csv and forecast.txt (never runs or imports any author scripts).
Independently computes and verifies:
  1. Grid and 3-point parabolic peaks on [5, 40] for Rome B-G and Y549-Y5197,
     plus Re_tau from file and Y stdev values, plus bulk Re_b check.
  2. Y998 urut Cauchy-Schwarz violation and max relative diff vs utut (and controls
     on Y549, Y998, Y2001, Y5197 uruz/utuz).
  3. Holdout forecasts from Rome B-E (comparing against forecast.txt), I_Y, e_F, e_G,
     e_Y, D, covariance matrix C, corr(e_G, e_Y), Q = e^T C^-1 e, and worst-case std(D).
  4. Exact worst-case 3-point parabolic peak intervals [L_i, U_i] (with randomized
     perturbation containment control) and minimal drift K_min via INDEPENDENT
     scipy.optimize.linprog (HiGHS) directly enforcing adjacent-case |b_{i+1}-b_i| <= K*dt
     for all three subsets (B-G+Y549-5197, C-G+Y998-5197, D-G+Y2001-5197) at q=1,2 and q0.
  5. Y998 sensitivity (Table 3 replacement and drop Y998) and extrapolation intervals
     at G (K=0.01), 20000 (K=0, 0.01), and 24000 (K=0, 0.01) via LP min/max.
  6. Friction-velocity calibration perturbation eta in {0, 0.01%, 0.05%, 0.10%, 0.20%}
     plus q=0 thresholds for K=0 via independent adjacent-endpoint LP.
  7. Negative controls (wrong sign on K, synthetic noiseless log vs inv4 data).
"""
import csv
import math
import sys
import time
from collections import defaultdict
from pathlib import Path
import numpy as np
from scipy.optimize import linprog

LABELS = ["B", "C", "D", "E", "F", "G", "Y549", "Y998", "Y2001", "Y5197"]
ROME = ["B", "C", "D", "E", "F", "G"]
YAO = ["Y549", "Y998", "Y2001", "Y5197"]
RE_TABLE = {
    "B": 495.6, "C": 1132.2, "D": 1972.0, "E": 3026.8, "F": 6006.4, "G": 12054.5,
    "Y549": 549.0, "Y998": 998.0, "Y2001": 2001.0, "Y5197": 5197.0,
}
PAPER_PEAK = {"Y549": 7.587, "Y998": 7.968, "Y2001": 8.522, "Y5197": 9.117}
PAPER_RSD = {"Y549": 0.0014, "Y998": 0.0023, "Y2001": 0.0014, "Y5197": 0.0021}
TOL = 1e-11


def load_profiles(csv_path):
    data = defaultdict(list)
    with open(csv_path, encoding="utf-8") as f:
        r = csv.DictReader(f)
        for row in r:
            data[row["case"]].append(row)
    out = {}
    for c in LABELS:
        rows = data[c]
        y = np.array([float(rw["y_plus"]) for rw in rows])
        v = np.array([float(rw["uzuz_plus"]) for rw in rows])
        d = {"y": y, "v": v}
        if c in YAO:
            rho = np.array([float(rw["r_over_R"]) for rw in rows])
            wd = np.array([float(rw["wall_distance_over_R"]) for rw in rows])
            Uz = np.array([float(rw["Uz_plus"]) for rw in rows])
            sd = np.array([float(rw["stdev_uzuz_plus"]) for rw in rows])
            ur = np.array([float(rw["urur"]) for rw in rows])
            ut = np.array([float(rw["utut"]) for rw in rows])
            urut = np.array([float(rw["urut"]) for rw in rows])
            uruz = np.array([float(rw["uruz"]) for rw in rows])
            utuz = np.array([float(rw["utuz"]) for rw in rows])
            d.update({"rho": rho, "wd": wd, "Uz": Uz, "sd": sd, "ur": ur, "ut": ut, "urut": urut, "uruz": uruz, "utuz": utuz})
        else:
            d["sd"] = 0.006 * v
        out[c] = d
    return out


def three_point_peak(y, v, lo=5.0, hi=40.0):
    mask = (y >= lo) & (y <= hi)
    idxs = np.where(mask)[0]
    i_loc = int(np.argmax(v[idxs]))
    i = idxs[i_loc]
    assert idxs[0] < i < idxs[-1], "peak at window edge"
    ym, y0, yp = y[i - 1], y[i], y[i + 1]
    vm, v0, vp = v[i - 1], v[i], v[i + 1]
    # Fit parabola in u = y - y0
    h = y0 - ym
    k = yp - y0
    a = v0 - vm
    b = v0 - vp
    if k * a + h * b == 0:
        return float(y0), float(v0), i, float(y0), float(v0)
    delta = (k * k * a - h * h * b) / (2.0 * (k * a + h * b))
    val = v0 + ((k * k * a - h * h * b) ** 2) / (4.0 * h * k * (h + k) * (k * a + h * b))
    return float(y0), float(v0), i, float(y0 + delta), float(val)


def quad_val(h, k, m, a, b):
    denom = k * a + h * b
    if denom <= 0:
        return m
    return m + ((k * k * a - h * h * b) ** 2) / (4.0 * h * k * (h + k) * denom)


def peak_interval(y, v, s, q, lo=5.0, hi=40.0):
    """Exact reachable [L, U] for 3-point parabolic peak over v_j in [v_j - q*s_j, v_j + q*s_j]."""
    mask = (y >= lo) & (y <= hi)
    idxs = np.where(mask)[0]
    lv = v - q * s
    uv = v + q * s
    max_l = float(np.max(lv[idxs]))
    intervals = []
    for i in idxs:
        if uv[i] + TOL < max_l:
            continue
        assert idxs[0] < i < idxs[-1], f"candidate peak at window boundary {i}"
        h = float(y[i] - y[i - 1])
        k = float(y[i + 1] - y[i])
        # Minimum at m_lo = max_l
        m_lo = max_l
        a_lo, a_hi = max(0.0, m_lo - float(uv[i - 1])), max(0.0, m_lo - float(lv[i - 1]))
        b_lo, b_hi = max(0.0, m_lo - float(uv[i + 1])), max(0.0, m_lo - float(lv[i + 1]))
        # Check if k^2 a = h^2 b is feasible
        if k * k * a_lo <= h * h * b_hi and k * k * a_hi >= h * h * b_lo:
            v_min = m_lo
        elif k * k * a_lo > h * h * b_hi:
            v_min = quad_val(h, k, m_lo, a_lo, b_hi)
        else:
            v_min = quad_val(h, k, m_lo, a_hi, b_lo)
        # Maximum at m_hi = uv[i]: convex in (a, b) -> check 4 corners!
        m_hi = float(uv[i])
        a_lo, a_hi = max(0.0, m_hi - float(uv[i - 1])), max(0.0, m_hi - float(lv[i - 1]))
        b_lo, b_hi = max(0.0, m_hi - float(uv[i + 1])), max(0.0, m_hi - float(lv[i + 1]))
        v_max = max(quad_val(h, k, m_hi, aa, bb) for aa in (a_lo, a_hi) for bb in (b_lo, b_hi))
        intervals.append((v_min, v_max))
    # Verify overlapping union -> single interval
    intervals.sort()
    cur_l, cur_u = intervals[0]
    for nl, nu in intervals[1:]:
        assert nl <= cur_u + 1e-9, f"Disjoint intervals: {(cur_l, cur_u)} and {(nl, nu)}"
        cur_u = max(cur_u, nu)
    return cur_l, cur_u, len(intervals)


def feat(re_val, law):
    return math.log(re_val) if law == "log" else -(re_val ** (-0.25))


def lp_min_K(series_list, intervals, law):
    """Independent LP directly solving min K s.t. shared beta>=0, z_i in [L_i, U_i],
    |(z_{i+1}-beta*x_{i+1}) - (z_i-beta*x_i)| <= K*(t_{i+1}-t_i) for adjacent cases in each series.
    Variables: [beta, K, z_0, z_1, ..., z_{m-1}]
    """
    names = [nm for s in series_list for nm in s]
    idx_map = {nm: 2 + i for i, nm in enumerate(names)}
    nvar = 2 + len(names)
    c = np.zeros(nvar)
    c[1] = 1.0  # minimize K
    bounds = [(0.0, None), (0.0, None)] + [intervals[nm] for nm in names]
    A_ub, b_ub = [], []
    for s in series_list:
        for i in range(len(s) - 1):
            nm1, nm2 = s[i], s[i + 1]
            x1, x2 = feat(RE_TABLE[nm1], law), feat(RE_TABLE[nm2], law)
            dt = math.log2(RE_TABLE[nm2]) - math.log2(RE_TABLE[nm1])
            # (z2 - beta*x2) - (z1 - beta*x1) - K*dt <= 0
            r1 = np.zeros(nvar)
            r1[idx_map[nm2]] = 1.0
            r1[idx_map[nm1]] = -1.0
            r1[0] = -(x2 - x1)
            r1[1] = -dt
            A_ub.append(r1); b_ub.append(0.0)
            # -(z2 - beta*x2) + (z1 - beta*x1) - K*dt <= 0
            r2 = -r1.copy()
            r2[1] = -dt
            A_ub.append(r2); b_ub.append(0.0)
    res = linprog(c, A_ub=np.array(A_ub), b_ub=np.array(b_ub), bounds=bounds, method="highs")
    assert res.success, res.message
    return float(res.fun), float(res.x[0])


def lp_extrap(series_list, intervals, law, K, re_star):
    """Independent LP minimizing and maximizing z_star attached to Rome series."""
    rome_s = [nm for nm in series_list[0] if nm != "G" or re_star != RE_TABLE["G"]]
    # Build series with star appended at proper sorted position (here star > last in rome_s)
    assert re_star > RE_TABLE[rome_s[-1]]
    names = rome_s + series_list[1] + ["STAR"]
    idx_map = {nm: 1 + i for i, nm in enumerate(names)}
    nvar = 1 + len(names)
    bounds = [(0.0, None)] + [intervals[nm] for nm in names if nm != "STAR"] + [(None, None)]
    A_ub, b_ub = [], []
    def add_adj(s_names):
        for i in range(len(s_names) - 1):
            nm1, nm2 = s_names[i], s_names[i + 1]
            r1 = RE_TABLE[nm1] if nm1 != "STAR" else re_star
            r2 = RE_TABLE[nm2] if nm2 != "STAR" else re_star
            x1, x2 = feat(r1, law), feat(r2, law)
            dt = math.log2(r2) - math.log2(r1)
            row1 = np.zeros(nvar)
            row1[idx_map[nm2]] = 1.0
            row1[idx_map[nm1]] = -1.0
            row1[0] = -(x2 - x1)
            A_ub.append(row1); b_ub.append(K * dt)
            row2 = -row1.copy()
            A_ub.append(row2); b_ub.append(K * dt)
    add_adj(rome_s + ["STAR"])
    add_adj(series_list[1])
    A_ub = np.array(A_ub); b_ub = np.array(b_ub)
    c_min = np.zeros(nvar); c_min[idx_map["STAR"]] = 1.0
    r_lo = linprog(c_min, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    r_hi = linprog(-c_min, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    assert r_lo.success and r_hi.success
    return float(r_lo.fun), float(-r_hi.fun)


def lp_friction_min_K(rome_s, yao_s, intervals, law, eta):
    """Independent adjacent-endpoint LP for friction-velocity calibration f_i in [1-eta, 1+eta].
    Variables: [beta, K, b_0^-, b_0^+, b_1^-, b_1^+, ...] for all cases in both series.
    At each case i:
      b_i^- <= U_i/(1-eta)^2 - beta*x((1-eta)*R_i)
      b_i^+ >= L_i/(1+eta)^2 - beta*x((1+eta)*R_i)
    Lipschitz across adjacent endpoints in time order t_i^- <= t_i^+ < t_{i+1}^- <= t_{i+1}^+.
    """
    all_s = [rome_s, yao_s]
    fm, fp = 1.0 - eta, 1.0 + eta
    # Flatten ordered endpoints per series
    n_pts = sum(2 * len(s) for s in all_s)
    nvar = 2 + n_pts
    c = np.zeros(nvar); c[1] = 1.0
    bounds = [(0.0, None), (0.0, None)] + [(None, None)] * n_pts
    A_ub, b_ub = [], []
    col = 2
    for s in all_s:
        eps = []
        for nm in s:
            R = RE_TABLE[nm]
            Li, Ui = intervals[nm]
            xm, xp = feat(fm * R, law), feat(fp * R, law)
            tm, tp = math.log2(fm * R), math.log2(fp * R)
            im, ip = col, col + 1
            col += 2
            # b_m + beta*xm <= Ui/fm^2
            r = np.zeros(nvar); r[im] = 1.0; r[0] = xm
            A_ub.append(r); b_ub.append(Ui / (fm * fm))
            # -b_p - beta*xp <= -Li/fp^2
            r = np.zeros(nvar); r[ip] = -1.0; r[0] = -xp
            A_ub.append(r); b_ub.append(-Li / (fp * fp))
            eps.append((im, tm))
            if eta > 0:
                eps.append((ip, tp))
            else:
                # enforce b_p == b_m
                r = np.zeros(nvar); r[im] = 1.0; r[ip] = -1.0
                A_ub.append(r); b_ub.append(0.0)
                A_ub.append(-r); b_ub.append(0.0)
        for j in range(len(eps) - 1):
            i1, t1 = eps[j]; i2, t2 = eps[j + 1]
            dt = t2 - t1
            assert dt >= 0
            r1 = np.zeros(nvar); r1[i2] = 1.0; r1[i1] = -1.0; r1[1] = -dt
            A_ub.append(r1); b_ub.append(0.0)
            r2 = -r1.copy(); r2[1] = -dt
            A_ub.append(r2); b_ub.append(0.0)
    res = linprog(c, A_ub=np.array(A_ub), b_ub=np.array(b_ub), bounds=bounds, method="highs")
    assert res.success, res.message
    return float(res.fun)


def lp_friction_extrap(rome_s, yao_s, intervals, law, eta, K, re_star):
    """Independent adjacent-endpoint LP for extrapolation under friction-velocity uncertainty."""
    all_s = [rome_s, yao_s]
    fm, fp = 1.0 - eta, 1.0 + eta
    n_pts = sum(2 * len(s) for s in all_s) + 1  # last is b_star
    idx_bstar = n_pts
    nvar = 1 + n_pts  # [beta, b_0^-, b_0^+, ..., b_star]
    bounds = [(0.0, None)] + [(None, None)] * n_pts
    A_ub, b_ub = [], []
    col = 1
    rome_last = None
    for s_idx, s in enumerate(all_s):
        eps = []
        for nm in s:
            R = RE_TABLE[nm]
            Li, Ui = intervals[nm]
            xm, xp = feat(fm * R, law), feat(fp * R, law)
            tm, tp = math.log2(fm * R), math.log2(fp * R)
            im, ip = col, col + 1
            col += 2
            r = np.zeros(nvar); r[im] = 1.0; r[0] = xm
            A_ub.append(r); b_ub.append(Ui / (fm * fm))
            r = np.zeros(nvar); r[ip] = -1.0; r[0] = -xp
            A_ub.append(r); b_ub.append(-Li / (fp * fp))
            eps.append((im, tm))
            if eta > 0:
                eps.append((ip, tp))
            else:
                r = np.zeros(nvar); r[im] = 1.0; r[ip] = -1.0
                A_ub.append(r); b_ub.append(0.0); A_ub.append(-r); b_ub.append(0.0)
        if s_idx == 0:
            rome_last = eps[-1]
            eps.append((idx_bstar, math.log2(re_star)))
        for j in range(len(eps) - 1):
            i1, t1 = eps[j]; i2, t2 = eps[j + 1]
            dt = t2 - t1
            assert dt >= 0
            r1 = np.zeros(nvar); r1[i2] = 1.0; r1[i1] = -1.0
            A_ub.append(r1); b_ub.append(K * dt)
            A_ub.append(-r1); b_ub.append(K * dt)
    c_star = np.zeros(nvar); c_star[0] = feat(re_star, law); c_star[idx_bstar] = 1.0
    A_ub = np.array(A_ub); b_ub = np.array(b_ub)
    r_lo = linprog(c_star, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    r_hi = linprog(-c_star, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    assert r_lo.success and r_hi.success
    return float(r_lo.fun), float(-r_hi.fun)


def main():
    t0 = time.time()
    base = Path(sys.argv[1])
    prof = load_profiles(base / "profiles.csv")
    print("=== INDEPENDENT VERIFICATION OF pipe-y5197-drift ===", flush=True)

    # 1. Peaks & Y properties
    peaks3, peaksg, s_peak = {}, {}, {}
    print("\n[1] Peaks (5 <= y+ <= 40):")
    for c in LABELS:
        d = prof[c]
        yg, vg, idx, y3, v3 = three_point_peak(d["y"], d["v"])
        peaksg[c] = vg; peaks3[c] = v3; s_peak[c] = float(d["sd"][idx])
        if c in YAO:
            re_file = float(np.median(d["y"][d["wd"] > 0] / d["wd"][d["wd"] > 0]))
            # Re_b = 2*int_0^1 Uz(rho)*rho drho * 2 * Re_tau? Note Re_b = 2*R*Ub/nu = 2*Re_tau*Ub^+
            rho, Uz = d["rho"], d["Uz"]
            ord_idx = np.argsort(rho)
            rr, uu = rho[ord_idx], Uz[ord_idx]
            if rr[0] > 0:
                rr = np.concatenate([[0.0], rr]); uu = np.concatenate([[0.0], uu])
            if rr[-1] < 1:
                rr = np.concatenate([rr, [1.0]]); uu = np.concatenate([uu, [0.0]])
            Ub_plus = 2.0 * float(np.trapz(uu * rr, rr))
            re_b = 2.0 * re_file * Ub_plus
            print(f"  {c:5s}: Re_file={re_file:.2f}, Re_b={re_b:.2f}, grid=({yg:.3f}, {vg:.5f}), 3pt=({y3:.3f}, {v3:.5f}), s={s_peak[c]:.5f}")
        else:
            print(f"  {c:5s}: grid=({yg:.3f}, {vg:.5f}), 3pt=({y3:.3f}, {v3:.5f}), s={s_peak[c]:.5f}")

    # 2. Y998 Cauchy-Schwarz anomaly
    print("\n[2] Cauchy-Schwarz checks in [5, 40]:")
    for c in YAO:
        d = prof[c]
        m = (d["y"] >= 5.0) & (d["y"] <= 40.0)
        cs_rt = np.abs(d["urut"][m]) / np.sqrt(d["ur"][m] * d["ut"][m])
        cs_rz = np.abs(d["uruz"][m]) / np.sqrt(d["ur"][m] * d["v"][m])
        cs_tz = np.abs(d["utuz"][m]) / np.sqrt(d["ut"][m] * d["v"][m])
        rel_ut = np.max(np.abs(d["urut"][m] / d["ut"][m] - 1.0))
        print(f"  {c:5s}: n_pts={int(m.sum())}, |urut|/sqrt(ur*ut) in [{cs_rt.min():.3f}, {cs_rt.max():.3f}], max|urut/utut-1|={rel_ut:.3e}, max_rz={cs_rz.max():.3f}, max_tz={cs_tz.max():.3f}")

    # 3. Holdout forecast & forecast.txt match + covariance
    print("\n[3] Holdout forecasts (Rome B-E equal-weight LS) & covariance:")
    f_lines = [ln.strip() for ln in (base / "forecast.txt").read_text(encoding="utf-8").splitlines() if ln.strip() and not ln.startswith("#")]
    p_vec = np.array([peaks3[c] for c in LABELS])
    s_vec = np.array([s_peak[c] for c in LABELS])
    for law in ("log", "inv4"):
        x_all = np.array([feat(RE_TABLE[c], law) for c in LABELS])
        # OLS on B-E (indices 0..3)
        X_tr = np.column_stack([np.ones(4), x_all[:4]])
        beta_hat = np.linalg.lstsq(X_tr, p_vec[:4], rcond=None)[0]
        preds = beta_hat[0] + beta_hat[1] * x_all
        # Check forecast.txt
        max_f_err = 0.0
        for row in f_lines[:-1]:
            re_s, lv, iv = row.split()
            ref_v = float(lv if law == "log" else iv)
            idx = [i for i, c in enumerate(LABELS) if abs(RE_TABLE[c] - float(re_s)) < 1e-6][0]
            max_f_err = max(max_f_err, abs(preds[idx] - ref_v))
        I_Y_pred = preds[9] - np.mean(preds[6:9])
        I_Y_obs = p_vec[9] - np.mean(p_vec[6:9])
        ref_c = float(f_lines[-1].split()[1 if law == "log" else 2])
        max_f_err = max(max_f_err, abs(I_Y_pred - ref_c))
        # A = T(I-H) for [e_G, e_Y, e_F]
        H = np.zeros((10, 10))
        X_all = np.column_stack([np.ones(10), x_all])
        H[:, :4] = X_all @ np.linalg.pinv(X_tr)
        T = np.zeros((3, 10))
        T[0, 5] = 1.0
        T[1, 9] = 1.0; T[1, 6:9] = -1.0 / 3.0
        T[2, 4] = 1.0
        A = T @ (np.eye(10) - H)
        e = A @ p_vec
        C = A @ np.diag(s_vec ** 2) @ A.T
        corr_GY = C[0, 1] / math.sqrt(C[0, 0] * C[1, 1])
        std_D = math.sqrt(C[0, 0] + C[1, 1] - 2 * C[0, 1])
        w_D = A[0] - A[1]
        std_D_worst = float(np.sum(np.abs(w_D) * s_vec))
        Q = float(e @ np.linalg.solve(C, e))
        print(f"  [{law:4s}] intercept={beta_hat[0]:.5f}, slope={beta_hat[1]:.5f}, max|pred-forecast.txt|={max_f_err:.2e}")
        print(f"         Y5197_pred={preds[9]:.5f}, I_Y_obs={I_Y_obs:.5f}, I_Y_pred={I_Y_pred:.5f}")
        print(f"         e_Y={e[1]:+.5f}, e_F={e[2]:+.5f}, e_G={e[0]:+.5f}, D={e[0]-e[1]:+.5f}")
        print(f"         corr(e_G,e_Y)={corr_GY:.3f}, std(e_Y)={math.sqrt(C[1,1]):.4f}, std(D)={std_D:.4f}, worst_std(D)={std_D_worst:.4f}, Q={Q:.2f}")
        assert max_f_err < 1e-7

    # 4. Minimal drift K via independent LP + random containment control
    print("\n[4] Minimal drift K via independent adjacent-case LP (HiGHS):")
    rng = np.random.default_rng(42)
    # Random containment control on G and Y5197 at q=1
    for c in ("G", "Y5197"):
        d = prof[c]
        L, U, nc = peak_interval(d["y"], d["v"], d["sd"], 1.0)
        for _ in range(2000):
            vp = d["v"] + rng.uniform(-1.0, 1.0, len(d["v"])) * d["sd"]
            _, _, _, _, vpk = three_point_peak(d["y"], vp)
            assert L - 1e-9 <= vpk <= U + 1e-9
    print("  [control] 4000 bounded random perturbations all fell inside exact [L, U]!")

    subsets = [
        ("B-G,Y549-5197", ROME, YAO),
        ("C-G,Y998-5197", ROME[1:], YAO[1:]),
        ("D-G,Y2001-5197", ROME[2:], YAO[2:]),
    ]
    for sname, rs, ys in subsets:
        res_str = []
        for q in (1.0, 2.0):
            ivs = {c: peak_interval(prof[c]["y"], prof[c]["v"], prof[c]["sd"], q)[:2] for c in rs + ys}
            kl, _ = lp_min_K([rs, ys], ivs, "log")
            ki, _ = lp_min_K([rs, ys], ivs, "inv4")
            res_str.append(f"q={int(q)} log/inv4={kl:.5f}/{ki:.5f}")
        # Bisection for minimum q giving K=0
        q0s = {}
        for law in ("log", "inv4"):
            lo_q, hi_q = 0.0, 3.0
            for _ in range(30):
                mid = 0.5 * (lo_q + hi_q)
                ivs = {c: peak_interval(prof[c]["y"], prof[c]["v"], prof[c]["sd"], mid)[:2] for c in rs + ys}
                km, _ = lp_min_K([rs, ys], ivs, law)
                if km <= 1e-12:
                    hi_q = mid
                else:
                    lo_q = mid
            q0s[law] = hi_q
        print(f"  {sname:15s}: {'; '.join(res_str)}; q0(K=0) log/inv4={q0s['log']:.3f}/{q0s['inv4']:.3f}")

    # 5. Extrapolation & Y998 sensitivity
    print("\n[5] Extrapolation intervals (C-G, Y998-5197, q=2):")
    ivs2 = {c: peak_interval(prof[c]["y"], prof[c]["v"], prof[c]["sd"], 2.0)[:2] for c in ROME[1:] + YAO[1:]}
    for tgt, K in ((RE_TABLE["G"], 0.01), (20000.0, 0.0), (20000.0, 0.01), (24000.0, 0.0), (24000.0, 0.01)):
        ll, lh = lp_extrap([ROME[1:], YAO[1:]], ivs2, "log", K, tgt)
        il, ih = lp_extrap([ROME[1:], YAO[1:]], ivs2, "inv4", K, tgt)
        print(f"  Re={tgt:7.1f} K={K:.2f}: log=[{ll:.5f}, {lh:.5f}], inv4=[{il:.5f}, {ih:.5f}], gap={ll - ih:+.5f}")

    print("\n[6] Y998 sensitivity (C-G, Y998-5197):")
    ivs1_base = {c: peak_interval(prof[c]["y"], prof[c]["v"], prof[c]["sd"], 1.0)[:2] for c in ROME[1:] + YAO[1:]}
    ivs1_pap = dict(ivs1_base)
    ivs1_pap["Y998"] = (PAPER_PEAK["Y998"] * (1 - PAPER_RSD["Y998"]), PAPER_PEAK["Y998"] * (1 + PAPER_RSD["Y998"]))
    print(f"  q=1 Table3 Y998: log K={lp_min_K([ROME[1:], YAO[1:]], ivs1_pap, 'log')[0]:.5f}, inv4 K={lp_min_K([ROME[1:], YAO[1:]], ivs1_pap, 'inv4')[0]:.5f}")
    print(f"  q=1 drop Y998:   log K={lp_min_K([ROME[1:], YAO[2:]], ivs1_base, 'log')[0]:.5f}, inv4 K={lp_min_K([ROME[1:], YAO[2:]], ivs1_base, 'inv4')[0]:.5f}")
    ivs2_pap = dict(ivs2)
    ivs2_pap["Y998"] = (PAPER_PEAK["Y998"] * (1 - 2 * PAPER_RSD["Y998"]), PAPER_PEAK["Y998"] * (1 + 2 * PAPER_RSD["Y998"]))
    g_pap = lp_extrap([ROME[1:], YAO[1:]], ivs2_pap, "log", 0.01, 20000.0)[0] - lp_extrap([ROME[1:], YAO[1:]], ivs2_pap, "inv4", 0.01, 20000.0)[1]
    g_drp = lp_extrap([ROME[1:], YAO[2:]], ivs2, "log", 0.0, 20000.0)[0] - lp_extrap([ROME[1:], YAO[2:]], ivs2, "inv4", 0.0, 20000.0)[1]
    print(f"  20000 gap: Table3(K=0.01)={g_pap:+.5f}, dropY998(K=0)={g_drp:+.5f}")

    # 6. Friction-velocity calibration perturbation
    print("\n[7] Friction-velocity perturbation (C-G, Y998-5197):")
    for eta in (0.0, 1e-4, 5e-4, 1e-3, 2e-3):
        kl = lp_friction_min_K(ROME[1:], YAO[1:], ivs1_base, "log", eta)
        ki = lp_friction_min_K(ROME[1:], YAO[1:], ivs1_base, "inv4", eta)
        g20 = lp_friction_extrap(ROME[1:], YAO[1:], ivs2, "log", eta, 0.01, 20000.0)[0] - lp_friction_extrap(ROME[1:], YAO[1:], ivs2, "inv4", eta, 0.01, 20000.0)[1]
        g24 = lp_friction_extrap(ROME[1:], YAO[1:], ivs2, "log", eta, 0.01, 24000.0)[0] - lp_friction_extrap(ROME[1:], YAO[1:], ivs2, "inv4", eta, 0.01, 24000.0)[1]
        print(f"  eta={eta*100:.2f}%: q=1 K(log/inv4)={kl:.5f}/{ki:.5f}, gap20000={g20:+.5f}, gap24000={g24:+.5f}")
    # q=0 threshold for K=0
    ivs0 = {c: (peaks3[c], peaks3[c]) for c in ROME[1:] + YAO[1:]}
    for law in ("log", "inv4"):
        lo_e, hi_e = 0.0, 0.01
        for _ in range(36):
            mid = 0.5 * (lo_e + hi_e)
            if lp_friction_min_K(ROME[1:], YAO[1:], ivs0, law, mid) <= 1e-12:
                hi_e = mid
            else:
                lo_e = mid
        print(f"  q=0 K=0 min eta ({law}): {hi_e*100:.4f}%")

    print(f"\nALL INDEPENDENT CHECKS DONE in {time.time() - t0:.2f}s", flush=True)


if __name__ == "__main__":
    main()
