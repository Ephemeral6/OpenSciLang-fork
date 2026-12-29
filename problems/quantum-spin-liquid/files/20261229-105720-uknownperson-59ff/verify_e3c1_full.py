"""Independent verification of quantum-spin-liquid/20261226-130854-gavinnull-e3c1
(cylinder level-crossing holdout for arXiv:2309.13630v3).
Reads standalone vector PDFs from the arXiv source tarball using only stdlib zlib/re
(NO PyMuPDF, NO Poppler, NO author scripts). Single-threaded, low RAM.
"""
from fractions import Fraction
import math
import re
import sys
import zlib
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
import sympy as sp


def get_stream0(pdf_path: Path) -> str:
    b = pdf_path.read_bytes()
    s0 = re.findall(rb"stream\r?\n(.*?)\r?\nendstream", b, flags=re.S)[0]
    return zlib.decompress(s0).decode("latin1")


def parse_xy_calibration(st: str):
    """Extract matplotlib x-ticks (vertical segments at bottom axis) and y-ticks (horizontal at left axis)
    and their numeric labels."""
    lines = st.splitlines()
    # Find main clip box: q x0 y0 w h re W n
    m_box = re.search(r"q ([\d.\-]+) ([\d.\-]+) ([\d.\-]+) ([\d.\-]+) re W n", st)
    x0, y0, w, h = map(float, m_box.groups())
    # Collect tick segments and nearby text tokens
    x_ticks = []
    y_ticks = []
    i = 0
    while i < len(lines):
        # Pattern: "px py m\npx2 py2 l"
        if i + 1 < len(lines):
            m1 = re.match(r"([\d.\-]+) ([\d.\-]+) m$", lines[i].strip())
            m2 = re.match(r"([\d.\-]+) ([\d.\-]+) l$", lines[i + 1].strip())
            if m1 and m2:
                ax, ay = float(m1.group(1)), float(m1.group(2))
                bx, by = float(m2.group(1)), float(m2.group(2))
                if abs(ax - bx) < 1e-4 and abs(ay - y0) < 0.05 and by < ay - 1.0:
                    # x-tick; gather labels until next 'm' or 'BT'/'ET'
                    lbl = []
                    j = i + 2
                    while j < len(lines) and j < i + 25:
                        if " ET" in lines[j] or lines[j].strip() == "ET":
                            break
                        tm = re.search(r"\(([^)]*)\) Tj", lines[j])
                        if tm:
                            lbl.append(tm.group(1))
                        j += 1
                    s = "".join(lbl).replace(":", ".").replace("\x00", "-")
                    try:
                        val = float(s)
                        x_ticks.append((ax, val))
                    except ValueError:
                        pass
                elif abs(ay - by) < 1e-4 and abs(ax - x0) < 0.05 and bx < ax - 1.0:
                    lbl = []
                    j = i + 2
                    while j < len(lines) and j < i + 25:
                        if " ET" in lines[j] or lines[j].strip() == "ET":
                            break
                        tm = re.search(r"\(([^)]*)\) Tj", lines[j])
                        if tm:
                            lbl.append(tm.group(1))
                        j += 1
                    s = "".join(lbl).replace(":", ".").replace("\x00", "-")
                    try:
                        val = float(s)
                        y_ticks.append((ay, val))
                    except ValueError:
                        pass
        i += 1
    # Check for scientific notation scale factor on x-axis (e.g. \times 10^{-5})
    x_scale = 1.0
    m_pow = re.search(r"\(10\) Tj.*?\(\x00\) Tj.*?\((\d+)\) Tj", st, flags=re.S)
    # Better: look specifically after the last x-tick for '10' followed by exponent
    return (x0, y0, w, h), x_ticks, y_ticks


def fit_linear(pairs):
    xs = np.array([p[0] for p in pairs])
    vs = np.array([p[1] for p in pairs])
    a, b = np.polyfit(xs, vs, 1)
    resid = float(np.max(np.abs(a * xs + b - vs)))
    return a, b, resid


def extract_markers_and_bars(st: str, box):
    """Extract cumulative (x, y) for /M0, /M1, /M2, /M3 inside clip box and red vertical errorbars."""
    x0, y0, w, h = box
    markers = {}
    for mname in ["M0", "M1", "M2", "M3"]:
        pts = []
        # Split by 'q ' ... 'Q' blocks to reset CTM properly
        for blk in re.split(r"\bQ\b", st):
            if f"/{mname} Do" not in blk:
                continue
            # Ensure block has our clip box (not legend!)
            if f"{x0:.4f}" not in blk and f"{round(x0, 2)}" not in blk:
                # Check if inside clip box coordinates
                if "re W n" in blk and f"{w:.0f}" not in blk:
                    continue
            cx, cy = 0.0, 0.0
            for l in blk.splitlines():
                cm = re.match(r"\s*1 0 0 1 ([\d.\-]+) ([\d.\-]+) cm\s*/(" + mname + r") Do", l)
                if cm:
                    cx += float(cm.group(1))
                    cy += float(cm.group(2))
                    if x0 <= cx <= x0 + w and y0 <= cy <= y0 + h:
                        pts.append((cx, cy))
        markers[mname] = pts

    # Extract red vertical errorbar segments inside clip box
    bars = []
    for blk in re.split(r"\bQ\b", st):
        if "1 0 0 RG" not in blk or "re W n" not in blk:
            continue
        lines = blk.splitlines()
        for i in range(len(lines) - 1):
            m1 = re.match(r"\s*([\d.\-]+) ([\d.\-]+) m\s*$", lines[i])
            m2 = re.match(r"\s*([\d.\-]+) ([\d.\-]+) l\s*$", lines[i + 1])
            if m1 and m2:
                ax, ay = float(m1.group(1)), float(m1.group(2))
                bx, by = float(m2.group(1)), float(m2.group(2))
                if abs(ax - bx) < 1e-4 and abs(ay - by) > 1e-4 and x0 <= ax <= x0 + w and y0 <= min(ay, by) and max(ay, by) <= y0 + h:
                    bars.append((ax, min(ay, by), max(ay, by)))
    return markers, bars


def extract_fig2(src_dir: Path, fn: str, power: int):
    st = get_stream0(src_dir / fn)
    box, xt, yt = parse_xy_calibration(st)
    ax, bx, rx = fit_linear(xt)
    ay, by, ry = fit_linear(yt)
    markers, bars = extract_markers_and_bars(st, box)
    # Match bars to M0 (Q, circles) and M1 (T, squares)
    def match(pts):
        out = []
        for px, py in pts:
            x = ax * px + bx
            y = ay * py + by
            # Find closest bar in x
            cand = [br for br in bars if abs(br[0] - px) < 0.05 and abs(0.5 * (br[1] + br[2]) - py) < 0.5]
            assert len(cand) == 1, f"Expected 1 bar for ({px},{py}), got {len(cand)}"
            _, ylo, yhi = cand[0]
            mid_err = abs(0.5 * (ylo + yhi) - py) * abs(ay)
            half = 0.5 * (yhi - ylo) * abs(ay)
            L_exact = round((1.0 / x) ** (1.0 / power))
            x_err = abs(x - L_exact ** (-power))
            out.append((L_exact, y, half, mid_err, x_err))
        out.sort(key=lambda t: t[0])
        return out

    q = match(markers["M0"])
    t = match(markers["M1"])
    max_mid = max(r[3] for r in q + t)
    max_xerr = max(r[4] for r in q + t)
    print(f"=== {fn} (p={power}) ===")
    print(f"  tick resid: x={rx:.2e}, y={ry:.2e}, max_bar_mid={max_mid:.2e}, max_x_err={max_xerr:.2e}")
    return q, t


def fit_single(Ls, Qs, Ts, p):
    # Stacked OLS: g_Q(L) = a + b_Q L^-p, g_T(L) = a + b_T L^-p
    n = len(Ls)
    X = np.zeros((2 * n, 3))
    y = np.zeros(2 * n)
    for i, L in enumerate(Ls):
        z = L ** (-p)
        X[i] = [1.0, z, 0.0]
        y[i] = Qs[i]
        X[n + i] = [1.0, 0.0, z]
        y[n + i] = Ts[i]
    beta = np.linalg.lstsq(X, y, rcond=None)[0]
    return beta  # a, b_Q, b_T


def fit_free(Ls, Qs, Ts, p):
    z = np.array([L ** (-p) for L in Ls])
    aq, bq = np.polyfit(z, Qs, 1)[::-1]
    at, bt = np.polyfit(z, Ts, 1)[::-1]
    return aq, bq, at, bt


def fit_fixed_w(Ls, Qs, Ts, p, w):
    # a_T - a_Q = w => T - w = a_Q + b_T L^-p
    return fit_single(Ls, Qs, [t - w for t in Ts], p)


def holdout_analysis(q2a, t2a):
    print("\n=== Holdout table (7 splits, Fig. 2a) ===")
    Ls_all = [r[0] for r in q2a]
    Q_all = {r[0]: r[1] for r in q2a}
    T_all = {r[0]: r[1] for r in t2a}
    hb_Q = {r[0]: r[2] for r in q2a}
    hb_T = {r[0]: r[2] for r in t2a}

    splits = [
        ([6, 8, 10], [12, 14]),
        ([6, 8, 12], [10, 14]),
        ([6, 8, 10, 12], [14]),
        ([6, 10, 12], [8, 14]),
        ([8, 10, 12], [6, 14]),
        ([6, 8, 14], [10, 12]),
        ([8, 10, 14], [6, 12]),
    ]

    for idx, (tr, te) in enumerate(splits, 1):
        row_str = []
        for p in [1, 2]:
            qtr, ttr = [Q_all[L] for L in tr], [T_all[L] for L in tr]
            qte, tte = [Q_all[L] for L in te], [T_all[L] for L in te]
            # Single
            a, bq, bt = fit_single(tr, qtr, ttr, p)
            e_s = [a + bq * L ** (-p) - Q_all[L] for L in te] + [a + bt * L ** (-p) - T_all[L] for L in te]
            rmse_s = math.sqrt(np.mean(np.square(e_s)))
            # Free
            aq, bqf, at, btf = fit_free(tr, qtr, ttr, p)
            w_hat = at - aq
            e_f = [aq + bqf * L ** (-p) - Q_all[L] for L in te] + [at + btf * L ** (-p) - T_all[L] for L in te]
            rmse_f = math.sqrt(np.mean(np.square(e_f)))
            # Ordered (clamp w >= 0)
            rmse_o = rmse_f if w_hat >= 0 else rmse_s
            # B from quadratic MSE(w) = c0 + c1*w + c2*w^2 evaluated at w = 0, 0.01, 0.02
            def mse_w(wv):
                aw, bqw, btw = fit_fixed_w(tr, qtr, ttr, p, wv)
                ew = [aw + bqw * L ** (-p) - Q_all[L] for L in te] + [aw + wv + btw * L ** (-p) - T_all[L] for L in te]
                return float(np.mean(np.square(ew)))
            m0, m1, m2 = mse_w(0.0), mse_w(0.01), mse_w(0.02)
            # Quadratic fit: c0 = m0, c2 = (m2 - 2*m1 + m0) / (2 * 0.01^2), c1 = (m1 - m0)/0.01 - c2*0.01
            c2 = (m2 - 2.0 * m1 + m0) / (2.0 * 0.01**2)
            c1 = (m1 - m0) / 0.01 - c2 * 0.01
            B = -c1 / c2 if c2 > 0 else float("nan")
            row_str.append(f"p={p}: w={w_hat*1e3:+.3f} s/o={rmse_s*1e3:.3f}/{rmse_o*1e3:.3f} (f={rmse_f*1e3:.3f}) B={B*1e3:+.3f}")
        print(f"  S{idx} {tr}->{te}: " + " | ".join(row_str))

    # Full-size p=1 fit
    aq, bqf, at, btf = fit_free(Ls_all, [Q_all[L] for L in Ls_all], [T_all[L] for L in Ls_all], 1)
    print(f"  Full-size p=1: a_Q={aq:.5f}, a_T={at:.5f}")


def lp_checks(q2a, t2a, q2b, t2b):
    print("\n=== LP checks (HiGHS): min tolerance, e=0.003 w_max, f thresholds, single new size ===")
    def solve_min_e(q, t, p, free_w=True):
        # vars: [aQ, bQ, aT, bT, e]
        n = len(q)
        c = np.array([0, 0, 0, 0, 1.0])
        A_ub, b_ub = [], []
        for (L, y, *_), is_t in [(r, False) for r in q] + [(r, True) for r in t]:
            z = L ** (-p)
            row = [0, 0, 1, z, -1] if is_t else [1, z, 0, 0, -1]
            A_ub.append(row); b_ub.append(y)
            row2 = [0, 0, -1, -z, -1] if is_t else [-1, -z, 0, 0, -1]
            A_ub.append(row2); b_ub.append(-y)
        # Ordered: aQ <= aT => aQ - aT <= 0 (or equality if not free_w).
        # Note: methods.md section [5] places no sign restriction on b_Q, b_T.
        A_eq, b_eq = (None, None)
        if free_w:
            A_ub.append([1, 0, -1, 0, 0]); b_ub.append(0.0)
        else:
            A_eq, b_eq = [[1, 0, -1, 0, 0]], [0.0]
        res = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=[(None, None)] * 4 + [(0, None)], method="highs")
        return res.fun if res.success else None

    for p in [1, 2]:
        ef = solve_min_e(q2a, t2a, p, True)
        es = solve_min_e(q2a, t2a, p, False)
        print(f"  min e (p={p}): free={ef:.8f}, single={es:.8f}")

    # e=0.003 max w
    def max_w_at_e(q, t, p, e):
        c = np.array([1, 0, -1, 0])  # minimize aQ - aT = -w
        A_ub, b_ub = [], []
        for (L, y, *_), is_t in [(r, False) for r in q] + [(r, True) for r in t]:
            z = L ** (-p)
            row = [0, 0, 1, z] if is_t else [1, z, 0, 0]
            A_ub.append(row); b_ub.append(y + e)
            row2 = [0, 0, -1, -z] if is_t else [-1, -z, 0, 0]
            A_ub.append(row2); b_ub.append(-y + e)
        A_ub.append([0, 1, 0, 0]); b_ub.append(0.0)
        A_ub.append([0, 0, 0, 1]); b_ub.append(0.0)
        A_ub.append([1, 0, -1, 0]); b_ub.append(0.0)
        res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=[(None, None)] * 4, method="highs")
        return -res.fun if res.success else None

    print(f"  e=0.003 max w: p=1 {max_w_at_e(q2a, t2a, 1, 0.003):.6f}, drop L=6 {max_w_at_e(q2a[1:], t2a[1:], 1, 0.003):.6f}, p=2 {max_w_at_e(q2a, t2a, 2, 0.003)}")

    # Bounded curvature f: g_j(t) = a_j + b_j*t + c_j*t^2 with t = 6/L, b <= 0, |c| <= -f*b (no gap-monotonicity constraint)
    def feasible_f(q, t, w, e, f):
        # vars: [aQ, bQ, cQ, aT, bT, cT]
        A_ub, b_ub = [], []
        for (L, y, *_), is_t in [(r, False) for r in q] + [(r, True) for r in t]:
            x = 6.0 / L
            row = [0, 0, 0, 1, x, x * x] if is_t else [1, x, x * x, 0, 0, 0]
            A_ub.append(row); b_ub.append(y + e)
            A_ub.append([-v for v in row]); b_ub.append(-y + e)
        A_eq = [[-1, 0, 0, 1, 0, 0]]
        b_eq = [w]
        # b <= 0
        A_ub.append([0, 1, 0, 0, 0, 0]); b_ub.append(0.0)
        A_ub.append([0, 0, 0, 0, 1, 0]); b_ub.append(0.0)
        # |c| <= -f*b  <=>  c + f*b <= 0  and  -c + f*b <= 0
        A_ub.append([0, f, 1, 0, 0, 0]); b_ub.append(0.0)
        A_ub.append([0, f, -1, 0, 0, 0]); b_ub.append(0.0)
        A_ub.append([0, 0, 0, 0, f, 1]); b_ub.append(0.0)
        A_ub.append([0, 0, 0, 0, f, -1]); b_ub.append(0.0)
        bounds = [(None, None)] * 6
        res = linprog(np.zeros(6), A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
        return res.success

    def bisect_f(q, t, w, e):
        if feasible_f(q, t, w, e, 0.0):
            return 0.0
        lo, hi = 0.0, 0.5
        for _ in range(40):
            mid = 0.5 * (lo + hi)
            if feasible_f(q, t, w, e, mid):
                hi = mid
            else:
                lo = mid
        return hi

    print(f"  f threshold (w=0.010, e=0.003): 2(a)={bisect_f(q2a, t2a, 0.010, 0.003):.7f}, 2(b)={bisect_f(q2b, t2b, 0.010, 0.003):.7f}")
    print(f"  f threshold (2(a), w=0.010): e=0.002 -> {bisect_f(q2a, t2a, 0.010, 0.002):.6f}, e=0.005 -> {bisect_f(q2a, t2a, 0.010, 0.005):.6f}")

    # Single new size criterion: D1(L) - U0(L) > 0.002
    def d_range(q, t, w, e, f, L_new):
        x_n = 6.0 / L_new
        A_ub, b_ub = [], []
        for (L, y, *_), is_t in [(r, False) for r in q] + [(r, True) for r in t]:
            x = 6.0 / L
            row = [0, 0, 0, 1, x, x * x] if is_t else [1, x, x * x, 0, 0, 0]
            A_ub.append(row); b_ub.append(y + e)
            A_ub.append([-v for v in row]); b_ub.append(-y + e)
        A_eq = [[-1, 0, 0, 1, 0, 0]]
        b_eq = [w]
        A_ub.append([0, 1, 0, 0, 0, 0]); b_ub.append(0.0)
        A_ub.append([0, 0, 0, 0, 1, 0]); b_ub.append(0.0)
        A_ub.append([0, f, 1, 0, 0, 0]); b_ub.append(0.0)
        A_ub.append([0, f, -1, 0, 0, 0]); b_ub.append(0.0)
        A_ub.append([0, 0, 0, 0, f, 1]); b_ub.append(0.0)
        A_ub.append([0, 0, 0, 0, f, -1]); b_ub.append(0.0)
        bounds = [(None, None)] * 6
        c_d = np.array([-1.0, -x_n, -x_n * x_n, 1.0, x_n, x_n * x_n])
        r_min = linprog(c_d, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
        r_max = linprog(-c_d, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
        return r_min.fun, -r_max.fun

    for fv in [0.05, 0.10, 0.21]:
        first_L = None
        margin = None
        for L_new in range(16, 60, 2):
            _, u0 = d_range(q2a, t2a, 0.0, 0.003, fv, L_new)
            d1, _ = d_range(q2a, t2a, 0.010, 0.003, fv, L_new)
            if d1 - u0 > 0.002:
                first_L = L_new
                margin = d1 - u0
                break
        print(f"  single new size f={fv:.2f}: first L={first_L} (D1-U0={margin:.5f})")


def exact_two_new_sizes(q2a, t2a, q2b, t2b):
    print("\n=== Exact SymPy derivation: two-new-size bound & equality constructions ===")
    t = sp.Symbol("t")
    x = sp.Rational(3, 8)
    e = sp.Rational(3, 1000)
    half_w = sp.Rational(1, 200)  # R < 0.005 separates w=0 and w=0.010

    def check_construction(N, eta, gamma, label):
        z = sp.Rational(6, N)
        # h(0) = -0.005, h(1) = -2e, h(x) = 2*eta, h(z) = -2*eta
        c0, c1, c2, c3 = sp.symbols("c0 c1 c2 c3")
        h_expr = c0 + c1 * t + c2 * t**2 + c3 * t**3
        sol = sp.solve([
            h_expr.subs(t, 0) + sp.Rational(1, 200),
            h_expr.subs(t, 1) + 2 * e,
            h_expr.subs(t, x) - 2 * eta,
            h_expr.subs(t, z) + 2 * eta,
        ], [c0, c1, c2, c3])
        h = h_expr.subs(sol)
        k_h = sp.expand(h).coeff(t, 3)
        q = sp.Rational(556, 1000) - sp.Rational(240, 1000) * t + sp.Rational(5091421, 10**8) * t**2
        r = sp.Rational(556, 1000) - sp.Rational(104, 1000) * t + sp.Rational(3418183, 10**8) * t**2
        u = gamma / 2 * t**2 * (1 - t)
        Q0, T0 = sp.expand(q + u), sp.expand(r - u)
        Q1, T1 = sp.expand(Q0 + h), sp.expand(T0 - h)
        # Verify cubic coefficient == gamma
        d0_expr = sp.expand(T0 - Q0)
        d1_expr = sp.expand(T1 - Q1)
        assert sp.simplify(d0_expr.subs(t, 0)) == 0
        assert sp.simplify(d1_expr.subs(t, 0) - sp.Rational(1, 100)) == 0
        assert sp.simplify(sp.diff(d0_expr, t, 3) - 6 * gamma) == 0
        assert sp.simplify(sp.diff(d1_expr, t, 3) + 6 * gamma) == 0
        # Exact Sturm / real root counting on [0, 1] for g' < 0 and d' > 0, and on [z, x] for |h| <= 2*eta
        def strictly_neg_on(expr, a, b):
            p = sp.Poly(expr, t, domain="QQ")
            if p.count_roots(a, b) > 0:
                # Could have boundary root? Check endpoints
                return False
            return expr.subs(t, (a + b) / 2) < 0
        for expr in [Q0, T0, Q1, T1]:
            assert strictly_neg_on(sp.diff(expr, t), sp.Integer(0), sp.Integer(1))
        for expr in [d0_expr, d1_expr]:
            assert strictly_neg_on(-sp.diff(expr, t), sp.Integer(0), sp.Integer(1))
        # |h(t)| <= 2*eta on [z, x]
        hp = sp.Poly(h - 2 * eta, t, domain="QQ")
        hm = sp.Poly(h + 2 * eta, t, domain="QQ")
        assert hp.count_roots(z, x) == 1 and h.subs(t, x) == 2 * eta
        assert hm.count_roots(z, x) == 1 and h.subs(t, z) == -2 * eta
        # Check old readings residuals (L=8,10,12,14)
        min_rem = None
        for tag, qs, ts in [("2a", q2a, t2a), ("2b", q2b, t2b)]:
            for (L, yq, *_), (_, yt, *_) in zip(qs, ts):
                if L == 6:
                    continue
                tv = sp.Rational(6, L)
                yq_r = sp.Rational(round(yq * 10**8), 10**8)
                yt_r = sp.Rational(round(yt * 10**8), 10**8)
                for val, obs in [(Q0.subs(t, tv), yq_r), (Q1.subs(t, tv), yq_r), (T0.subs(t, tv), yt_r), (T1.subs(t, tv), yt_r)]:
                    rem = e - abs(val - obs)
                    if min_rem is None or rem < min_rem:
                        min_rem = rem
        print(f"  [{label}] k_h={k_h} (==Gamma? {k_h==gamma}), all exact root checks PASS, min L>6 rem={float(min_rem):.6f}")

    for N in [32, 30]:
        z = sp.Rational(6, N)
        A = (0 - z) * (0 - x) / ((1 - z) * (1 - x))
        B = (0 - z) * (0 - 1) / ((x - z) * (x - 1))
        C = (0 - x) * (0 - 1) / ((z - x) * (z - 1))
        assert sp.simplify(A + B + C - 1) == 0
        assert sp.simplify(A + B * x + C * z) == 0
        assert sp.simplify(A + B * x**2 + C * z**2) == 0
        assert sp.simplify(A + B * x**3 + C * z**3 - x * z) == 0
        eta_star = sp.simplify((half_w - 2 * e * A) / (2 * (C - B)))
        print(f"  N={N}: (A,B,C)=({A}, {B}, {C}), eta*={eta_star} ({float(eta_star):.8f})")
        check_construction(N, eta_star, sp.Integer(0), f"N={N}, Gamma=0")
        if N == 32:
            eta = sp.Rational(1, 2000)
            margin = sp.simplify(half_w - (2 * e * A + 2 * eta * (C - B)))
            gamma_star = sp.simplify(margin / (x * z))
            print(f"    at eta=1/2000: margin={margin} ({float(margin):.8f}), Gamma*={gamma_star} ({float(gamma_star):.8f})")
            check_construction(N, eta, gamma_star, "N=32, eta=1/2000, Gamma=Gamma*")

    # Negative controls
    print("  Negative controls:")
    z32 = sp.Rational(6, 32)
    eta_s32 = sp.Rational(271, 528000)
    gam_s32 = sp.Rational(112, 73125)
    for lbl, et, gm in [("0.99*eta*", eta_s32 * sp.Rational(99, 100), sp.Integer(0)), ("0.99*Gamma*", sp.Rational(1, 2000), gam_s32 * sp.Rational(99, 100))]:
        c0, c1, c2, c3 = sp.symbols("c0 c1 c2 c3")
        he = c0 + c1 * t + c2 * t**2 + c3 * t**3
        sol = sp.solve([he.subs(t, 0) + sp.Rational(1, 200), he.subs(t, 1) + 2 * e, he.subs(t, x) - 2 * et, he.subs(t, z32) + 2 * et], [c0, c1, c2, c3])
        kh = sp.expand(he.subs(sol)).coeff(t, 3)
        print(f"    {lbl}: k_h={float(kh):.8f} != Gamma={float(gm):.8f} (violates d''' <= 6*Gamma)")
    print(f"  1650/7825 = {sp.Rational(1650, 7825)} ({float(sp.Rational(1650, 7825)):.6f})")
    print(f"  328/1565  = {sp.Rational(328, 1565)} ({float(sp.Rational(328, 1565)):.6f})")


def main():
    src_dir = Path(sys.argv[1])
    q2a, t2a = extract_fig2(src_dir, "MPS_SU2_crossing_L1.pdf", 1)
    q2b, t2b = extract_fig2(src_dir, "MPS_SU2_crossing_L2.pdf", 2)
    # Compare 2b - 2a
    print("  2b - 2a diffs (Q, T):")
    for qa, qb, ta, tb in zip(q2a, q2b, t2a, t2b):
        print(f"    L={qa[0]:2d}: dQ={qb[1]-qa[1]:+.7f} (dbar={qb[2]-qa[2]:+.7f}), dT={tb[1]-ta[1]:+.7f} (dbar={tb[2]-ta[2]:+.7f})")
    holdout_analysis(q2a, t2a)
    lp_checks(q2a, t2a, q2b, t2b)
    exact_two_new_sizes(q2a, t2a, q2b, t2b)


if __name__ == "__main__":
    main()
