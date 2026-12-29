"""Independent verification of quantum-spin-liquid/j1j2-cylinder-holdout.

Reads vector PDF streams directly from the arXiv:2309.13630v3 source tarball
using only Python stdlib (tarfile, zlib, re) + NumPy + Fractions.
Does NOT execute or import any code from the original record or tarball.
"""
from fractions import Fraction
import math
import re
import sys
import tarfile
import zlib
import numpy as np


def get_page_stream(pdf_bytes):
    for m in re.finditer(rb"stream\r?\n(.*?)\r?\nendstream", pdf_bytes, re.S):
        try:
            s = zlib.decompress(m.group(1))
        except Exception:
            continue
        if b"/M0" in s and (b" Tj" in s or b" TJ" in s):
            return s.decode("latin1", errors="replace")
    raise RuntimeError("page content stream not found")


def clean_num_text(tokens):
    s = "".join(tokens)
    s = s.replace(":", ".").replace("\x00", "-").replace("\u2212", "-")
    return s


def parse_ticks_and_axes(stream):
    """Extract x-ticks, y-ticks, vertical lines, and /M0, /M1 marker coordinates."""
    lines = stream.splitlines()
    # Find axis box (rectangle after /A1 gs or largest h f rect)
    x_ticks = []
    y_ticks = []
    v_lines = []  # (x, y1, y2)
    h_lines = []  # (y, x1, x2)
    markers = {}  # name -> list of (x, y)

    # Track graphics state stack for cm translations
    ctm_stack = [(1.0, 0.0, 0.0, 1.0, 0.0, 0.0)]
    def mul_cm(a, b):
        return (
            a[0]*b[0] + a[2]*b[1],
            a[1]*b[0] + a[3]*b[1],
            a[0]*b[2] + a[2]*b[3],
            a[1]*b[2] + a[3]*b[3],
            a[0]*b[4] + a[2]*b[5] + a[4],
            a[1]*b[4] + a[3]*b[5] + a[5],
        )

    i = 0
    last_seg = None
    in_bt = False
    bt_tokens = []
    while i < len(lines):
        l = lines[i].strip()
        if l == "q":
            ctm_stack.append(ctm_stack[-1])
        elif l == "Q":
            if len(ctm_stack) > 1:
                ctm_stack.pop()
        elif " cm" in l:
            mc = re.search(r"([0-9.eE+-]+)\s+([0-9.eE+-]+)\s+([0-9.eE+-]+)\s+([0-9.eE+-]+)\s+([0-9.eE+-]+)\s+([0-9.eE+-]+)\s+cm", l)
            if mc:
                vals = tuple(float(mc.group(g)) for g in range(1, 7))
                ctm_stack[-1] = mul_cm(ctm_stack[-1], vals)
                mm = re.search(r"(/M\d+)\s+Do", l)
                if mm:
                    name = mm.group(1)
                    markers.setdefault(name, []).append((ctm_stack[-1][4], ctm_stack[-1][5]))
        elif re.match(r"^[0-9.eE+-]+\s+[0-9.eE+-]+\s+m$", l) and i + 1 < len(lines):
            nxt = lines[i + 1].strip()
            if re.match(r"^[0-9.eE+-]+\s+[0-9.eE+-]+\s+l$", nxt):
                # Check if simple two-point segment (not closed rect)
                if not (i + 2 < len(lines) and re.match(r"^[0-9.eE+-]+\s+[0-9.eE+-]+\s+l$", lines[i + 2].strip())):
                    x1, y1, _ = l.split()
                    x2, y2, _ = nxt.split()
                    x1, y1, x2, y2 = float(x1), float(y1), float(x2), float(y2)
                    if abs(x1 - x2) < 1e-6 and abs(y1 - y2) > 0.1:
                        last_seg = ("v", x1, min(y1, y2), max(y1, y2))
                        v_lines.append((x1, min(y1, y2), max(y1, y2)))
                    elif abs(y1 - y2) < 1e-6 and abs(x1 - x2) > 0.1:
                        last_seg = ("h", y1, min(x1, x2), max(x1, x2))
                        h_lines.append((y1, min(x1, x2), max(x1, x2)))
        elif l == "BT":
            in_bt = True
            bt_tokens = []
        elif l == "ET":
            in_bt = False
            if last_seg is not None and bt_tokens:
                txt = clean_num_text(bt_tokens)
                try:
                    val = float(txt)
                    if last_seg[0] == "v" and (last_seg[3] - last_seg[2]) < 6.0:
                        x_ticks.append((last_seg[1], val))
                    elif last_seg[0] == "h" and (last_seg[3] - last_seg[2]) < 6.0:
                        y_ticks.append((last_seg[1], val))
                except ValueError:
                    pass
                last_seg = None
        elif in_bt:
            for m in re.finditer(r"\(([^)]*)\)\s*Tj", l):
                bt_tokens.append(m.group(1))
        i += 1

    # Also handle markers drawn on same line after cm inside q...Q without newline split? Already handled.
    # Notice in matplotlib, consecutive `dx dy cm /M0 Do` accumulate in the SAME state (no q/Q between them)!
    return x_ticks, y_ticks, v_lines, h_lines, markers


def affine_fit(pairs):
    xs = np.array([p[0] for p in pairs], dtype=float)
    ys = np.array([p[1] for p in pairs], dtype=float)
    A = np.column_stack([xs, np.ones_like(xs)])
    slope, intercept = np.linalg.lstsq(A, ys, rcond=None)[0]
    resid = np.max(np.abs(A @ np.array([slope, intercept]) - ys))
    return slope, intercept, resid


def extract_paired_figure(tf, filename, power_x):
    stream = get_page_stream(tf.extractfile(filename).read())
    xt, yt, v_lines, h_lines, markers = parse_ticks_and_axes(stream)
    sx, ix, rx = affine_fit(xt)
    sy, iy, ry = affine_fit(yt)
    assert rx < 1e-6 and ry < 1e-6, f"Bad tick fit in {filename}: rx={rx}, ry={ry}"

    # Convert /M0 (Q) and /M1 (T)
    Ls = [6, 8, 10, 12, 14]
    def convert_series(name):
        pts = [(sx * x + ix, sy * y + iy, x, y) for x, y in markers[name]]
        pts.sort(key=lambda t: t[0], reverse=True)
        out = []
        for xv, yv, xp, yp in pts:
            # Find matching vertical error bar at same x containing y
            eb = [
                0.5 * (y2 - y1) * sy
                for vx, y1, y2 in v_lines
                if abs(vx - xp) < 1e-4 and y1 - 1e-3 <= yp <= y2 + 1e-3 and (y2 - y1) > 4.0
            ]
            # Pick the one closest in midpoint to yp
            if eb:
                cands = [
                    (abs(0.5 * (y1 + y2) - yp), 0.5 * (y2 - y1) * sy)
                    for vx, y1, y2 in v_lines
                    if abs(vx - xp) < 1e-4 and y1 - 1e-3 <= yp <= y2 + 1e-3 and (y2 - y1) > 4.0
                ]
                cands.sort(key=lambda c: c[0])
                assert cands[0][0] < 1e-3, f"Error bar midpoint mismatch in {filename}: {cands[0][0]}"
                err = cands[0][1]
            else:
                err = 0.0
            out.append((xv, yv, err))
        assert len(out) == 5, f"expected 5 pts for {name} in {filename}, got {len(out)}"
        for L, (xv, _, _) in zip(Ls, out):
            assert abs(xv - L ** (-power_x)) < 1e-8, f"x mismatch in {filename}: {xv} vs {L**(-power_x)}"
        return [o[1] for o in out], [o[2] for o in out]

    Q, eQ = convert_series("/M0")
    T, eT = convert_series("/M1")
    return np.array(Ls, dtype=float), np.array(Q), np.array(T), np.array(eQ), np.array(eT)


def parse_sm5_panel(tf, filename, x_scale=1.0):
    """Extract x (truncation error) and y (energy) for /M0 (excited singlet) and /M1 (triplet/quintuplet)."""
    stream = get_page_stream(tf.extractfile(filename).read())
    xt, yt, v_lines, h_lines, markers = parse_ticks_and_axes(stream)
    sx, ix, rx = affine_fit(xt)
    sy, iy, ry = affine_fit(yt)
    assert rx < 1e-5 and ry < 1e-5, f"Bad tick fit {filename}: {rx}, {ry}"
    def series(name):
        pts = sorted([( (sx * x + ix) * x_scale, sy * y + iy ) for x, y in markers[name]], key=lambda t: t[0])
        return np.array([p[0] for p in pts]), np.array([p[1] for p in pts])
    # Identify which marker corresponds to which label from legend text (we'll inspect order and verify against dashed intercepts)
    x0, y0 = series("/M0")
    x1, y1 = series("/M1")
    # Also extract dashed line y-intercepts at x=0 (tau=0)
    return (x0, y0), (x1, y1), (sx, ix, sy, iy, stream)


def ols_extrap(x, y):
    A = np.column_stack([np.ones_like(x), x])
    a, b = np.linalg.lstsq(A, y, rcond=None)[0]
    return float(a), float(b)


def holdout_stats(Ls, Q, T, powers, train_mask, test_mask):
    """Compute exact holdout metrics and B diagnostic."""
    X_all = np.column_stack([Ls ** (-p) for p in powers])
    X_tr = X_all[train_mask]
    X_te = X_all[test_mask]
    d_tr = T[train_mask] - Q[train_mask]
    d_te = T[test_mask] - Q[test_mask]
    m_tr = 0.5 * (T[train_mask] + Q[train_mask])
    m_te = 0.5 * (T[test_mask] + Q[test_mask])

    # Midpoint fit (shared between single-point and two-boundary models)
    Z_tr = np.column_stack([np.ones(np.sum(train_mask)), X_tr])
    Z_te = np.column_stack([np.ones(np.sum(test_mask)), X_te])
    bm = np.linalg.lstsq(Z_tr, m_tr, rcond=None)[0]
    m_pred = Z_te @ bm

    # Unrestricted difference fit: d = w + X beta
    bd_free = np.linalg.lstsq(Z_tr, d_tr, rcond=None)[0]
    w_free = float(bd_free[0])
    d_pred_free = Z_te @ bd_free

    # Common-intercept difference fit: d = X beta
    bd_0 = np.linalg.lstsq(X_tr, d_tr, rcond=None)[0]
    d_pred_0 = X_te @ bd_0

    # Ordered (w >= 0) fit
    if w_free >= 0:
        d_pred_pos = d_pred_free
    else:
        d_pred_pos = d_pred_0

    def rmse_both(m_p, d_p):
        q_p = m_p - 0.5 * d_p
        t_p = m_p + 0.5 * d_p
        errs = np.concatenate([q_p - Q[test_mask], t_p - T[test_mask]])
        return float(np.sqrt(np.mean(errs ** 2)))

    # B diagnostic
    M = X_te @ np.linalg.pinv(X_tr)
    q = np.ones(np.sum(test_mask)) - M @ np.ones(np.sum(train_mask))
    qq = float(q @ q)
    B = float(2.0 * (q @ (d_te - M @ d_tr)) / qq)
    # Weights c such that B = c^T d_all
    c = np.zeros(len(Ls))
    c[test_mask] = 2.0 * q / qq
    c[train_mask] = -2.0 * (M.T @ q) / qq
    rho_unif = abs(B) / (2.0 * float(np.sum(np.abs(c))))

    # Verify algebraic identity MSE(w) - MSE(0) = (qq / (4h)) * w * (w - B) at w = 0.005
    h = int(np.sum(test_mask))
    w_test = 0.005
    bd_w = np.linalg.lstsq(X_tr, d_tr - w_test, rcond=None)[0]
    d_pred_w = w_test + X_te @ bd_w
    lhs = rmse_both(m_pred, d_pred_w) ** 2 - rmse_both(m_pred, d_pred_0) ** 2
    rhs = (qq / (4.0 * h)) * w_test * (w_test - B)
    assert abs(lhs - rhs) < 1e-15

    return {
        "w_free": w_free,
        "rmse0": rmse_both(m_pred, d_pred_0),
        "rmse_free": rmse_both(m_pred, d_pred_free),
        "rmse_pos": rmse_both(m_pred, d_pred_pos),
        "B": B,
        "rho_unif": rho_unif,
        "d_err_0": d_pred_0 - d_te,
        "d_err_pos": d_pred_pos - d_te,
        "c": c,
    }


def min_e_linear_exact(Ls, ys, rs, p):
    """Exact rational min extra e and intercept interval function for y = a + b * L^-p."""
    xs = [Fraction(1, int(L) ** p) for L in Ls]
    Y = [Fraction(round(float(y) * 10**8), 10**8) for y in ys]
    R = [Fraction(round(float(r) * 10**8), 10**8) for r in rs]
    # Pairwise bounds: lo(e) = A_ij - C_ij * e, hi(e) = B_ij + C_ij * e
    lows = []
    highs = []
    for i in range(len(Ls)):
        for j in range(i + 1, len(Ls)):
            xi, xj = xs[i], xs[j]
            m = (xi * Y[j] - xj * Y[i]) / (xi - xj)
            h0 = (xi * R[j] + xj * R[i]) / (xi - xj)
            c = (xi + xj) / (xi - xj)
            lows.append((m - h0, c))
            highs.append((m + h0, c))
    def interval_at(e):
        lo = max(l0 - c * e for l0, c in lows)
        hi = min(h0 + c * e for h0, c in highs)
        return lo, hi
    # Exact min e where max_lo <= min_hi: l0 - c1*e <= h0 + c2*e => e >= (l0 - h0)/(c1 + c2)
    e_min = Fraction(0)
    for l0, c1 in lows:
        for h0, c2 in highs:
            cand = (l0 - h0) / (c1 + c2)
            if cand > e_min:
                e_min = cand
    return e_min, interval_at


def main():
    tar_path = sys.argv[1]
    with tarfile.open(tar_path, "r:*") as tf:
        print("=== [1] Direct vector extraction from arXiv:2309.13630v3 source PDFs ===")
        Ls, Q2a, T2a, eQ2a, eT2a = extract_paired_figure(tf, "MPS_SU2_crossing_L1.pdf", power_x=1)
        _, Q2b, T2b, eQ2b, eT2b = extract_paired_figure(tf, "MPS_SU2_crossing_L2.pdf", power_x=2)
        _, Q3a, T3a, eQ3a, eT3a = extract_paired_figure(tf, "MPS_SU2_crossing1.pdf", power_x=1)
        print("2a Q:", [round(v, 8) for v in Q2a])
        print("2a T:", [round(v, 8) for v in T2a])
        print("2b - 2a at L=14 Q: center =", f"{Q2b[4]-Q2a[4]:+.8f}", "half-height =", f"{eQ2b[4]-eQ2a[4]:+.8f}")
        print("max |2b - 2a| elsewhere:", f"{max(np.max(np.abs(Q2b[:4]-Q2a[:4])), np.max(np.abs(T2b-T2a))):.2e}")
        print("max |3a - 2b| all 10:", f"{max(np.max(np.abs(Q3a-Q2b)), np.max(np.abs(T3a-T2b))):.2e}")

        # Full-data OLS comparison against paper 0.537(4), 0.533(1)
        invL = 1.0 / Ls
        aQ, bQ = ols_extrap(invL, Q2a)
        aT, bT = ols_extrap(invL, T2a)
        print(f"2a full OLS (p=1): a_Q={aQ:.8f}, a_T={aT:.8f}, w={aT-aQ:+.8f}")

        # Check SM Fig. 5 panels (a-h)
        print("\n=== [2] SM Fig. 5 linear truncation-error extrapolations ===")
        panels = [
            ("12Q", 0.44, "demo_crossing_extro12_11.pdf", 1e-5),
            ("12Q", 0.45, "demo_crossing_extro12_12.pdf", 1e-5),
            ("12T", 0.50, "demo_crossing_extro12_21.pdf", 1e-5),
            ("12T", 0.51, "demo_crossing_extro12_22.pdf", 1e-5),
            ("14Q", 0.45, "demo_crossing_extro14_11.pdf", 1.0),
            ("14Q", 0.46, "demo_crossing_extro14_12.pdf", 1.0),
            ("14T", 0.50, "demo_crossing_extro14_21.pdf", 1.0),
            ("14T", 0.52, "demo_crossing_extro14_22.pdf", 1.0),
        ]
        F_map = {}
        for key, gval, fn, xscl in panels:
            (x0, y0), (x1, y1), _ = parse_sm5_panel(tf, fn, x_scale=xscl)
            assert len(x0) == 4 and len(x1) == 4
            # Check order: /M0 vs /M1 -> match sign against known physical convention (higher spin - excited singlet)
            # In matplotlib legend of SM Fig. 5: S=0 is first curve (/M0), S=1 or S=2 is second curve (/M1)
            for win, sl in (("all4", slice(0, 4)), ("low3", slice(0, 3)), ("high3", slice(1, 4)), ("low2", slice(0, 2))):
                e0, _ = ols_extrap(x0[sl], y0[sl])
                e1, _ = ols_extrap(x1[sl], y1[sl])
                F_map[(key, gval, win)] = e1 - e0
        all4_roots = {}
        for key, gl, gh in (("12Q", 0.44, 0.45), ("12T", 0.50, 0.51), ("14Q", 0.45, 0.46), ("14T", 0.50, 0.52)):
            Fl = F_map[(key, gl, "all4")]
            Fh = F_map[(key, gh, "all4")]
            line = f"  {key} [{gl},{gh}]: F_lo={Fl:+.6f} F_hi={Fh:+.6f}"
            for win in ("all4", "low3", "high3", "low2"):
                fl, fh = F_map[(key, gl, win)], F_map[(key, gh, win)]
                r = gl - (gh - gl) * fl / (fh - fl)
                line += f"  {win}={r:.6f}"
                if win == "all4":
                    all4_roots[key] = r
            print(line)

        print("\n=== [3] Holdout OLS Table (Fig. 2a, units 1e-3) ===")
        splits = [
            (6, 12, 14, 14),
            (8, 12, 14, 14),
            (6, 10, 12, 14),
            (8, 10, 12, 14),
            (6, 10, 12, 12),
            (8, 10, 12, 12),
            (6, 8, 10, 12),
        ]
        for tr0, tr1, te0, te1 in splits:
            tr = (Ls >= tr0) & (Ls <= tr1)
            te = (Ls >= te0) & (Ls <= te1)
            s1 = holdout_stats(Ls, Q2a, T2a, [1], tr, te)
            s2 = holdout_stats(Ls, Q2a, T2a, [2], tr, te)
            print(f"  {tr0}-{tr1} -> {te0}-{te1}: p1 w={s1['w_free']*1e3:+.3f} rmse={s1['rmse0']*1e3:.3f}/{s1['rmse_pos']*1e3:.3f} B={s1['B']:.5f} rho={s1['rho_unif']:.6f} | "
                  f"p2 w={s2['w_free']*1e3:+.3f} rmse={s2['rmse0']*1e3:.3f}/{s2['rmse_pos']*1e3:.3f}")
            if (tr0, tr1, te0, te1) == (6, 10, 12, 14):
                print(f"    6-10->12-14 d_err(0)={s1['d_err_0']}  d_err(+)={s1['d_err_pos']}")
        # 2+6 check for 6-12 -> 14 and 8-12 -> 14
        for tr0 in (6, 8):
            tr = (Ls >= tr0) & (Ls <= 12)
            te = Ls == 14
            s26 = holdout_stats(Ls, Q2a, T2a, [2, 6], tr, te)
            print(f"  2+6 {tr0}-12 -> 14: w={s26['w_free']:.5f} rmse0={s26['rmse0']:.6f} rmse+={s26['rmse_pos']:.6f}")

        # Swap in all4, low3, high3, low2 for L=12,14 in 6-10 -> 12-14 (p=1)
        print("\n=== [3b] Truncation window sensitivity on 6-10 -> 12-14 (p=1) ===")
        for win in ("all4", "low3", "high3", "low2"):
            Qm, Tm = Q2a.copy(), T2a.copy()
            for idx, Lstr in ((3, "12"), (4, "14")):
                fl_q, fh_q = F_map[(Lstr+"Q", 0.44 if Lstr=="12" else 0.45, win)], F_map[(Lstr+"Q", 0.45 if Lstr=="12" else 0.46, win)]
                fl_t, fh_t = F_map[(Lstr+"T", 0.50, win)], F_map[(Lstr+"T", 0.51 if Lstr=="12" else 0.52, win)]
                g0q, g1q = (0.44, 0.45) if Lstr=="12" else (0.45, 0.46)
                g0t, g1t = (0.50, 0.51) if Lstr=="12" else (0.50, 0.52)
                Qm[idx] = g0q - (g1q - g0q) * fl_q / (fh_q - fl_q)
                Tm[idx] = g0t - (g1t - g0t) * fl_t / (fh_t - fl_t)
            s = holdout_stats(Ls, Qm, Tm, [1], (Ls >= 6) & (Ls <= 10), (Ls >= 12) & (Ls <= 14))
            print(f"  {win:5s}: Q14={Qm[4]:.6f} rmse0={s['rmse0']:.6f} rmse+={s['rmse_pos']:.6f}")
            if win == "low2":
                s14 = holdout_stats(Ls, Qm, Tm, [1], (Ls >= 6) & (Ls <= 12), Ls == 14)
                print(f"    low2 6-12->14: w_free={s14['w_free']:.5f} B={s14['B']:+.5f}")

        print("\n=== [4] Exact rational feasibility (zero baseline) ===")
        for p in (1, 2):
            eQ, iQ = min_e_linear_exact(Ls, Q2a, np.zeros(5), p)
            eT, iT = min_e_linear_exact(Ls, T2a, np.zeros(5), p)
            e_free = max(eQ, eT)
            # min e for common intercept: bisect or exact pair check
            lo, hi = e_free, Fraction(1, 20)
            for _ in range(80):
                mid = (lo + hi) / 2
                q0, q1 = iQ(mid)
                t0, t1 = iT(mid)
                if max(q0, t0) <= min(q1, t1):
                    hi = mid
                else:
                    lo = mid
            print(f"  p={p}: e_free={float(e_free):.8f}, e_common={float(hi):.8f}")
            if p == 1:
                q0, q1 = iQ(Fraction(3, 1000))
                t0, t1 = iT(Fraction(3, 1000))
                print(f"    at e=0.003: w in [{float(t0-q1):.8f}, {float(t1-q0):.8f}]")

        print("\n=== [5] Four-point certificate and explicit counterexamples ===")
        e3 = Fraction(3, 1000)
        for f_str in ("0", "0.04361", "0.04362", "0.05"):
            f = Fraction(f_str)
            def X(t, s):
                return t * (1 + s * t)
            def R(L1, L2, s):
                return X(Fraction(6, L1), s) / X(Fraction(6, L2), s)
            # Q: L=10,14 at s=+f; upper at 10, lower at 14 -> min a_Q
            y10u = Fraction(round(float(Q2a[2])*10**8), 10**8) + e3
            y14l = Fraction(round(float(Q2a[4])*10**8), 10**8) - e3
            rQ = R(10, 14, f)
            aQ_min = (rQ * y14l - y10u) / (rQ - 1)
            # T: L=6,12 at s=-f; lower at 6, upper at 12 -> max a_T
            y6l = Fraction(round(float(T2a[0])*10**8), 10**8) - e3
            y12u = Fraction(round(float(T2a[3])*10**8), 10**8) + e3
            rT = R(6, 12, -f)
            aT_max = (rT * y12u - y6l) / (rT - 1)
            w_max = aT_max - aQ_min
            print(f"  f={f_str:7s}: min_aQ={float(aQ_min):.8f}, max_aT={float(aT_max):.8f}, w_max={float(w_max):.11f}")

        # Explicit counterexamples vs 2a, 2b, all4
        Q_all4 = Q2a.copy(); T_all4 = T2a.copy()
        Q_all4[3], Q_all4[4] = all4_roots["12Q"], all4_roots["14Q"]
        T_all4[3], T_all4[4] = all4_roots["12T"], all4_roots["14T"]
        ts = 6.0 / Ls
        q_ce = 0.53808 - 0.17713 * ts
        t0_ce = 0.53808 - 0.05092 * ts
        t1_ce = 0.54808 - 0.07825 * ts + 0.01640 * ts * ts
        for lbl, t_ce in (("T0 (w=0)", t0_ce), ("T1 (w=0.010)", t1_ce)):
            d_2a = max(np.max(np.abs(q_ce - Q2a)), np.max(np.abs(t_ce - T2a)))
            d_2b = max(np.max(np.abs(q_ce - Q2b)), np.max(np.abs(t_ce - T2b)))
            d_a4 = max(np.max(np.abs(q_ce - Q_all4)), np.max(np.abs(t_ce - T_all4)))
            print(f"  CE {lbl:12s}: max_err 2a={d_2a:.8f}, 2b={d_2b:.8f}, all4={d_a4:.8f}")
        print(f"  CE |c/b| for T1 = {0.01640/0.07825:.8f}")

        print("\n=== [6] Paired two-size bound & exact rational cubic counterexamples ===")
        e = Fraction(3, 1000)
        x = Fraction(3, 8)
        for N, eta_exp, gam_exp in (
            (30, Fraction(287, 631000), Fraction(0)),
            (32, Fraction(271, 528000), Fraction(0)),
            (32, Fraction(1, 2000), Fraction(112, 73125)),
        ):
            z = Fraction(6, N)
            A = x * z / ((1 - x) * (1 - z))
            B = z / ((x - 1) * (x - z))
            C = x / ((z - 1) * (z - x))
            R = 2 * e * A + 2 * eta_exp * (C - B) + gam_exp * x * z
            assert R == Fraction(1, 200), f"R={R} != 1/200"
            # Solve exact cubic h(t) = c0 + c1 t + c2 t^2 + c3 t^3 with h(0)=-1/200, h(1)=-2e, h(x)=2eta, h(z)=-2eta
            pts = [(Fraction(0), Fraction(-1, 200)), (Fraction(1), -2*e), (x, 2*eta_exp), (z, -2*eta_exp)]
            # Build rational Vandermonde via Gaussian elimination
            mat = [[p[0]**k for k in range(4)] + [p[1]] for p in pts]
            for col in range(4):
                piv = mat[col][col]
                mat[col] = [v / piv for v in mat[col]]
                for row in range(4):
                    if row != col:
                        fac = mat[row][col]
                        mat[row] = [mat[row][j] - fac * mat[col][j] for j in range(5)]
            hcoef = [mat[r][4] for r in range(4)]
            assert hcoef[3] == gam_exp, f"h3={hcoef[3]} != {gam_exp}"
            # Check monotonicity & old-data spare tolerance across 2a, 2b, all4
            q_c = [Fraction(556, 1000), Fraction(-240, 1000), Fraction(5091421, 100000000), Fraction(0)]
            r_c = [Fraction(556, 1000), Fraction(-104, 1000), Fraction(3418183, 100000000), Fraction(0)]
            u_c = [Fraction(0), Fraction(0), gam_exp / 2, -gam_exp / 2]
            Q0 = [q_c[k] + u_c[k] for k in range(4)]
            T0 = [r_c[k] - u_c[k] for k in range(4)]
            Q1 = [Q0[k] + hcoef[k] for k in range(4)]
            T1 = [T0[k] - hcoef[k] for k in range(4)]
            def evalp(c, t):
                return sum(c[k] * (t**k) for k in range(4))
            # Check every column strictly decreasing in t: b + 2|c| + 3|k| < 0
            for nm, c in (("Q0", Q0), ("T0", T0), ("Q1", Q1), ("T1", T1)):
                assert c[1] + 2*abs(c[2]) + 3*abs(c[3]) < 0, f"monotonicity failed for {nm}"
            # Check spare past L=6
            min_spare = Fraction(1)
            for ds_Q, ds_T in ((Q2a, T2a), (Q2b, T2b), (Q_all4, T_all4)):
                for idx, L in enumerate((6, 8, 10, 12, 14)):
                    t = Fraction(6, L)
                    yq = Fraction(round(float(ds_Q[idx])*10**8), 10**8)
                    yt = Fraction(round(float(ds_T[idx])*10**8), 10**8)
                    for c, obs in ((Q0, yq), (T0, yt), (Q1, yq), (T1, yt)):
                        err = abs(evalp(c, t) - obs)
                        assert err <= e + Fraction(1, 10**10), f"L={L} err={float(err)}"
                        if L > 6:
                            min_spare = min(min_spare, e - err)
            print(f"  N={N} eta={eta_exp} ({float(eta_exp):.10f}) gamma={gam_exp}: weights=({A},{B},{C}) R=1/200 EXACT, h={[str(v) for v in hcoef]}, min_spare_past_L6={float(min_spare):.6f}")


if __name__ == "__main__":
    main()
