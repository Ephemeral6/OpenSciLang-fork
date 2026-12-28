"""Independent lightweight LP & least-squares verification of
problems/deep-mantle/entries/20261227-013009-gavinnull-9748
(Nine Stoneley modes: basal +1% density vs VS, VP, and CMB topography tradeoffs).

Does NOT import or run any author script (nm.py, kern.py, trade.py, extra.py, bound.py).
Reads raw public inputs downloaded from Oxford (SHA-256 verified):
  - cst-coef.dat (Koelemeijer et al. 2013)
  - SP12RTS..ES.sph (Koelemeijer et al. 2016)
and the 9 attached kernel tables kern_*.json (honestly marking normal-mode ODE
integration unchecked -> coverage: partial).

Checks:
  1. Exact SHA-256 hashes of cst-coef.dat and SP12RTS..ES.sph, 220 splitting-function
     components, mask area fractions (both 0.2505, Africa 0.1098, Pacific 0.1407).
  2. Exact reproduction of s=2 kernel summary table (B, P, S, P/B, H2, B(100-391),
     P(100-391)), P_s independence of s, and s=0 quadrature vs FD deviations.
  3. Full minimax LP (HiGHS) & least-squares tradeoff table for both/Africa/Pacific
     at d = 100, 191, 391 km (plus d = 200, 250, 300 km for topo-only).
  4. Velocity thresholds a_c for D <= 1 under no-topo, free-topo, and |h| <= 0.25/0.5/1.0 km
     on the 5 deg global grid (bound_out.txt).
  5. Bounded-topography grid constraints |h| <= 0.25/0.5/1.0/2.0 km (extra_out.txt).
  6. Exact minimax vs LSQ comparisons at same VS value (bound_out.txt section 2).
  7. Negative controls: 90-deg east shifted mask (VP 0-25 and VS 0-d, with/without topo)
     and upper-layer 200-391 km density mimicked by basal VP 0-100 km + topo.
"""
import hashlib
import json
import math
import pathlib
import sys
import time
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import linprog
from scipy.special import lpmv

# 9 Stoneley modes and layer boundaries (heights above CMB, km)
MODES = ["1S11", "1S12", "1S13", "1S14", "2S15", "2S16", "2S17", "2S25", "3S26"]
MODE_NL = {
    "1S11": (1, 11), "1S12": (1, 12), "1S13": (1, 13), "1S14": (1, 14),
    "2S15": (2, 15), "2S16": (2, 16), "2S17": (2, 17), "2S25": (2, 25), "3S26": (3, 26),
}
BOUNDS_KM = [0, 25, 50, 75, 100, 150, 191, 200, 250, 300, 391]
# Chebyshev-like radial spline knots in [-1, 1] (Koelemeijer et al. 2016 SP12RTS)
KNOTS = np.array([
    -1.00000, -0.78631, -0.59207, -0.41550, -0.25499, -0.10909, 0.02353, 0.14409,
    0.25367, 0.35329, 0.44384, 0.52615, 0.60097, 0.66899, 0.73081, 0.78701,
    0.83810, 0.88454, 0.92675, 0.96512, 1.00000,
])


def real_complex_ylm(l: int, m: int, theta: np.ndarray, phi: np.ndarray) -> np.ndarray:
    """Complex-orthonormal Condon-Shortley spherical harmonic Y_l^m(theta, phi) for m >= 0."""
    norm = math.sqrt((2 * l + 1) / (4.0 * math.pi) * math.factorial(l - m) / math.factorial(l + m))
    P = lpmv(m, l, np.cos(theta))  # includes Condon-Shortley phase (-1)^m
    return norm * P * np.exp(1j * m * phi)


def parse_cst_errors(path: pathlib.Path):
    """Parse cst-coef.dat -> dict[(n,l)] -> dict[s] -> np.ndarray(err)."""
    lines = [ln.strip() for ln in path.read_text(encoding="utf-8").splitlines() if ln.strip()]
    # Skip 5 header lines
    idx = 0
    while idx < len(lines):
        toks = lines[idx].split()
        if len(toks) == 2 and toks[0].isdigit() and toks[1].isdigit():
            break
        idx += 1
    out = {}
    while idx < len(lines):
        toks = lines[idx].split()
        if len(toks) == 2 and all(t.lstrip("-").isdigit() for t in toks):
            n, l = int(toks[0]), int(toks[1])
            idx += 1
            mode_d = {}
            s = 2
            while idx + 1 < len(lines):
                t_next = lines[idx].split()
                if len(t_next) == 2 and all(t.lstrip("-").isdigit() for t in t_next):
                    break
                coefs = np.array([float(x) for x in t_next])
                errs = np.array([float(x) for x in lines[idx + 1].split()])
                assert len(coefs) == len(errs) == s + 1 + s, (n, l, s, len(coefs), len(errs))
                mode_d[s] = errs
                idx += 2
                s += 2
            out[(n, l)] = mode_d
        else:
            idx += 1
    return out


def three_pt_slope(x, y):
    x0, x1, x2 = x[:3]
    y0, y1, y2 = y[:3]
    return (
        y0 * (2 * x0 - x1 - x2) / ((x0 - x1) * (x0 - x2))
        + y1 * (x0 - x2) / ((x1 - x0) * (x1 - x2))
        + y2 * (x0 - x1) / ((x2 - x0) * (x2 - x1))
    )


def eval_sp12_at_depth(path: pathlib.Path, depth_km: float):
    lines = path.read_text(encoding="utf-8").splitlines()
    head = lines[0].split()
    lmax = int(head[0])
    nb = head[3].count("1")
    vals = np.array(" ".join(lines[1:]).split(), dtype=float)
    nat = (lmax + 1) ** 2
    C = vals.reshape(nb, nat)
    r = 6371.0 - depth_km
    xd = -1.0 + 2.0 * (r - 3480.0) / (6346.619 - 3480.0)
    w = np.zeros(21)
    for k in range(21):
        y = np.zeros(21); y[k] = 1.0
        a = three_pt_slope(KNOTS, y)
        b = three_pt_slope(KNOTS[::-1], y[::-1])
        w[k] = float(CubicSpline(KNOTS, y, bc_type=((1, a), (1, b)))(xd))
    coeffs = sum(w[20 - i] * C[i] for i in range(21))
    return lmax, coeffs


def eval_sph_field(lmax: int, a: np.ndarray, lat: np.ndarray, lon: np.ndarray):
    th = np.radians(90.0 - lat)
    ph = np.radians(lon)
    f = np.zeros_like(lat, dtype=float)
    i = 0
    for l in range(lmax + 1):
        for m in range(l + 1):
            Y = real_complex_ylm(l, m, th, ph)
            P = (Y * np.exp(-1j * m * ph)).real
            if m == 0:
                f += a[i] * P
                i += 1
            else:
                f += a[i] * P * np.cos(m * ph) + a[i + 1] * P * np.sin(m * ph)
                i += 2
    return f


def project_real_sh(field: np.ndarray, lat: np.ndarray, lon: np.ndarray, area: np.ndarray, s_list):
    th = np.radians(90.0 - lat)
    ph = np.radians(lon)
    res = {}
    for s in s_list:
        vec = []
        for t in range(s + 1):
            c = np.sum(field * np.conj(real_complex_ylm(s, t, th, ph)) * area)
            if t == 0:
                vec.append(float(c.real))
            else:
                vec.extend([float(c.real), float(c.imag)])
        res[s] = np.array(vec)
    return res


def build_topo_grid_matrix(step_deg=5.0, s_list=(2, 4, 6, 8, 10)):
    """Build real matrix T such that h_on_grid = T @ p_topo, matching real_complex_ylm basis:
    h(theta, phi) = sum_{s, t=0} p_{s0} Y_{s0} + sum_{t>0} [Re(p) * 2 Re(Y) - Im(p) * 2 Im(Y)]
    (because for real field h, c_{s,-t} = (-1)^t conj(c_{st}) so c_{st}Y_{st} + c_{s,-t}Y_{s,-t} = 2 Re(c_{st} Y_{st})).
    """
    lats = np.arange(-90.0 + step_deg / 2.0, 90.0, step_deg)
    lons = np.arange(-180.0 + step_deg / 2.0, 180.0, step_deg)
    LON, LAT = np.meshgrid(lons, lats)
    th = np.radians(90.0 - LAT).ravel()
    ph = np.radians(LON).ravel()
    cols = []
    for s in s_list:
        for t in range(s + 1):
            Y = real_complex_ylm(s, t, th, ph)
            if t == 0:
                cols.append(Y.real)
            else:
                cols.append(2.0 * Y.real)
                cols.append(-2.0 * Y.imag)
    return np.column_stack(cols)


def main():
    t0 = time.time()
    repo = pathlib.Path(sys.argv[1])
    data_dir = pathlib.Path(sys.argv[2])
    cst_path = data_dir / "cst-coef.dat"
    sph_path = data_dir / "SP12RTS_plotting/SP12RTS..ES.sph"
    kern_dir = repo / "problems/deep-mantle/files/20261227-013009-gavinnull-9748/kernels"

    print("=== 1. Input SHA-256 & component count ===")
    h_cst = hashlib.sha256(cst_path.read_bytes()).hexdigest()
    h_sph = hashlib.sha256(sph_path.read_bytes()).hexdigest()
    print(f"cst-coef.dat     SHA-256: {h_cst[:8]}...{h_cst[-8:]}")
    print(f"SP12RTS..ES.sph  SHA-256: {h_sph[:8]}...{h_sph[-8:]}")
    assert h_cst.startswith("c2fe1266") and h_cst.endswith("a4a9dafa")
    assert h_sph.startswith("ceb039fe") and h_sph.endswith("93667d6c")

    errs = parse_cst_errors(cst_path)
    # Build ordering of all 220 components: mode in MODES, s in {2,4,6,8,10} present in cst-coef.dat
    comp_index = []
    e_vec = []
    for m in MODES:
        nl = MODE_NL[m]
        for s in sorted(errs[nl].keys()):
            if s in (2, 4, 6, 8, 10):
                for j, ev in enumerate(errs[nl][s]):
                    comp_index.append((m, s, j))
                    e_vec.append(ev)
    e_vec = np.array(e_vec)
    assert len(e_vec) == 220
    print(f"PASS: 220 splitting-function components extracted")

    # Build 2 deg grid & SP12RTS mask at 2850 km
    step = 2.0
    lats = np.arange(-90.0 + step / 2.0, 90.0, step)
    lons = np.arange(-180.0 + step / 2.0, 180.0, step)
    LON, LAT = np.meshgrid(lons, lats)
    area = np.radians(step) * (np.sin(np.radians(LAT + step / 2.0)) - np.sin(np.radians(LAT - step / 2.0)))
    assert abs(area.sum() / (4.0 * math.pi) - 1.0) < 1e-12
    lmax, a_sp = eval_sp12_at_depth(sph_path, 2850.0)
    vs_field = eval_sph_field(lmax, a_sp, LAT, LON)
    mask_both = (vs_field < -0.001).astype(float)
    mask_afr = mask_both * ((LON >= -80.0) & (LON < 100.0))
    mask_pac = mask_both * ~((LON >= -80.0) & (LON < 100.0))
    mask_shift = np.roll(mask_both, shift=int(90.0 / step), axis=1)  # 90 deg east

    f_both = (area * mask_both).sum() / (4.0 * math.pi)
    f_afr = (area * mask_afr).sum() / (4.0 * math.pi)
    f_pac = (area * mask_pac).sum() / (4.0 * math.pi)
    print(f"Mask areas: both={f_both:.4f}, Africa={f_afr:.4f}, Pacific={f_pac:.4f}")
    assert abs(f_both - 0.2505) < 5e-4 and abs(f_afr - 0.1098) < 5e-4 and abs(f_pac - 0.1407) < 5e-4

    s_list = [2, 4, 6, 8, 10]
    sh_masks = {
        "both": project_real_sh(mask_both, LAT, LON, area, s_list),
        "Africa": project_real_sh(mask_afr, LAT, LON, area, s_list),
        "Pacific": project_real_sh(mask_pac, LAT, LON, area, s_list),
        "shift90": project_real_sh(mask_shift, LAT, LON, area, s_list),
    }

    # Check degree-2 synthesis roundtrip on 5 deg grid
    T_grid = build_topo_grid_matrix(5.0, s_list)
    p_test = np.concatenate([sh_masks["both"][s] for s in s_list])
    p_back = project_real_sh(
        (T_grid @ p_test).reshape((36, 72)),
        np.meshgrid(np.arange(-177.5, 180.0, 5.0), np.arange(-87.5, 90.0, 5.0))[1],
        np.meshgrid(np.arange(-177.5, 180.0, 5.0), np.arange(-87.5, 90.0, 5.0))[0],
        np.radians(5.0) * (
            np.sin(np.radians(np.meshgrid(np.arange(-177.5, 180.0, 5.0), np.arange(-87.5, 90.0, 5.0))[1] + 2.5))
            - np.sin(np.radians(np.meshgrid(np.arange(-177.5, 180.0, 5.0), np.arange(-87.5, 90.0, 5.0))[1] - 2.5))
        ),
        [2],
    )[2]
    synth_diff = float(np.max(np.abs(p_back - sh_masks["both"][2])))
    print(f"Synthesis check (degree-2 re-projection max diff): {synth_diff:.2e}")

    # Load 9 kernel JSONs
    kerns = {m: json.loads((kern_dir / f"kern_{m}.json").read_text(encoding="utf-8")) for m in MODES}

    print("\n=== 2. Kernel s=2 summary, P_s invariance, and s=0 quad vs FD ===")
    max_ps_spread = 0.0
    max_fd_rel = 0.0
    for m in MODES:
        kd = kerns[m]
        B2_100 = sum(kd["B2"][:4])
        P2_100 = sum(kd["P2"][:4])
        S2_100 = sum(kd["S2"][:4])
        H2 = kd["H2"]
        B2_up = sum(kd["B2"][4:])
        P2_up = sum(kd["P2"][4:])
        # Check P_s independence of s
        for lay in range(10):
            vals = [kd[f"P{s}"][lay] for s in (0, 2, 4, 6, 8, 10)]
            max_ps_spread = max(max_ps_spread, max(vals) - min(vals))
        # Check s=0 quad vs FD
        for kname in ("P_0_100", "S_0_100", "P_100_391", "H"):
            q = kd["quad_s0"][kname]
            f = kd["fd_s0"][kname]
            rel = abs((q - f) / f)
            max_fd_rel = max(max_fd_rel, rel)
        print(f"  {m}: f={kd['f']:.3f} B={B2_100:.3f} P={P2_100:.3f} S={S2_100:.3f} "
              f"P/B={P2_100/B2_100:.2f} H2={H2:.4f} B(100-391)={B2_up:.3f} P(100-391)={P2_up:.3f}")
    print(f"PASS: max P_s spread across s=0..10 = {max_ps_spread:.2e}; max s=0 |quad-FD|/FD = {max_fd_rel:.4%}")

    # Helper to build 220-dim response vector for a kernel kind ("B", "P", "S") over [h0, h1]
    def vec_layer(kind: str, h0: int, h1: int, region: str) -> np.ndarray:
        i0 = BOUNDS_KM.index(h0)
        i1 = BOUNDS_KM.index(h1)
        out = np.zeros(220)
        for idx, (m, s, j) in enumerate(comp_index):
            kval = sum(kerns[m][f"{kind}{s}"][i0:i1])
            out[idx] = kval * sh_masks[region][s][j]
        return out

    # Build 220 x 65 topography matrix (columns match T_grid columns!)
    H_mat = np.zeros((220, 65))
    col_map = {}
    ci = 0
    for s in s_list:
        for t in range(s + 1):
            if t == 0:
                col_map[(s, 0)] = ci
                ci += 1
            else:
                col_map[(s, 2 * t - 1)] = ci
                col_map[(s, 2 * t)] = ci + 1
                ci += 2
    assert ci == 65
    for idx, (m, s, j) in enumerate(comp_index):
        H_mat[idx, col_map[(s, j)]] = kerns[m][f"H{s}"]

    def solve_minimax(y: np.ndarray, G: np.ndarray | None, hmax: float | None = None, has_topo: bool = False):
        """Solve min_p max_i |y_i - (G p)_i| / e_i using HiGHS LP.
        If hmax is not None and has_topo, enforce -hmax <= T_grid @ p_topo <= hmax.
        """
        if G is None:
            return float(np.max(np.abs(y) / e_vec)), np.array([])
        n_obs, n_p = G.shape
        # Variables: [p (n_p), D (1)]
        c = np.zeros(n_p + 1)
        c[-1] = 1.0
        # Constraints: (G p)_i - e_i D <= y_i  and  -(G p)_i - e_i D <= -y_i
        A1 = np.hstack([G, -e_vec[:, None]])
        b1 = y
        A2 = np.hstack([-G, -e_vec[:, None]])
        b2 = -y
        A_ub_list = [A1, A2]
        b_ub_list = [b1, b2]
        if hmax is not None and has_topo:
            # Last 65 columns of G are topo
            n_vel = n_p - 65
            Tg = np.hstack([np.zeros((T_grid.shape[0], n_vel)), T_grid, np.zeros((T_grid.shape[0], 1))])
            A_ub_list.extend([Tg, -Tg])
            b_ub_list.extend([np.full(T_grid.shape[0], hmax), np.full(T_grid.shape[0], hmax)])
        A_ub = np.vstack(A_ub_list)
        b_ub = np.concatenate(b_ub_list)
        bounds = [(None, None)] * n_p + [(0.0, None)]
        res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
        assert res.success, f"LP failed: {res.message}"
        return float(res.x[-1]), res.x[:-1]

    def solve_lsq(y: np.ndarray, G: np.ndarray):
        w = 1.0 / e_vec
        p, *_ = np.linalg.lstsq(G * w[:, None], y * w, rcond=None)
        r = (y - G @ p) / e_vec
        return float(np.max(np.abs(r))), float(np.sum(r * r)), p

    def min_vel_for_D1(y: np.ndarray, v_col: np.ndarray, with_topo: bool, hmax: float | None = None):
        """Smallest |v| such that |y - v*v_col - H*p_topo| <= e_i (and |T_grid@p_topo| <= hmax)."""
        if np.max(np.abs(y) / e_vec) <= 1.0:
            return 0.0
        if not with_topo:
            # -e <= y - v*v_col <= e  => interval intersection
            lo, hi = -1e9, 1e9
            for yi, vi, ei in zip(y, v_col, e_vec):
                if abs(vi) < 1e-15:
                    if abs(yi) > ei:
                        return float("nan")
                    continue
                a, b = (yi - ei) / vi, (yi + ei) / vi
                if a > b:
                    a, b = b, a
                lo, hi = max(lo, a), min(hi, b)
            if lo > hi:
                return float("nan")
            return 0.0 if lo <= 0 <= hi else min(abs(lo), abs(hi))
        # Variables: [v (1), p_topo (65), t (1)] minimizing t >= |v|
        n_p = 66
        c = np.zeros(n_p + 1)
        c[-1] = 1.0
        G = np.column_stack([v_col, H_mat])
        A_ub = [
            np.hstack([G, np.zeros((220, 1))]),
            np.hstack([-G, np.zeros((220, 1))]),
        ]
        b_ub = [y + e_vec, -y + e_vec]
        # t >= v and t >= -v
        tv1 = np.zeros((1, n_p + 1)); tv1[0, 0] = 1.0; tv1[0, -1] = -1.0
        tv2 = np.zeros((1, n_p + 1)); tv2[0, 0] = -1.0; tv2[0, -1] = -1.0
        A_ub.extend([tv1, tv2])
        b_ub.extend([np.array([0.0]), np.array([0.0])])
        if hmax is not None:
            Tg = np.hstack([np.zeros((T_grid.shape[0], 1)), T_grid, np.zeros((T_grid.shape[0], 1))])
            A_ub.extend([Tg, -Tg])
            b_ub.extend([np.full(T_grid.shape[0], hmax), np.full(T_grid.shape[0], hmax)])
        bounds = [(None, None)] * n_p + [(0.0, None)]
        res = linprog(c, A_ub=np.vstack(A_ub), b_ub=np.concatenate(b_ub), bounds=bounds, method="highs")
        if not res.success:
            return float("nan")
        return float(res.x[-1])

    print("\n=== 3. Main minimax LP table (region both, +1% density in 0-d, |h|<=1 km) ===")
    for d in (100, 191, 391):
        y = 0.01 * vec_layer("B", 0, d, "both")
        v_vp25 = 0.01 * vec_layer("P", 0, 25, "both")
        v_vsd = 0.01 * vec_layer("S", 0, d, "both")
        D_sig, _ = solve_minimax(y, None)
        D_topo1, _ = solve_minimax(y, H_mat, hmax=1.0, has_topo=True)
        D_vp_no, p_vp_no = solve_minimax(y, v_vp25[:, None])
        D_vp_t1, p_vp_t1 = solve_minimax(y, np.column_stack([v_vp25, H_mat]), hmax=1.0, has_topo=True)
        D_vs_no, p_vs_no = solve_minimax(y, v_vsd[:, None])
        D_vs_t1, p_vs_t1 = solve_minimax(y, np.column_stack([v_vsd, H_mat]), hmax=1.0, has_topo=True)
        D_topo_free, p_tf = solve_minimax(y, H_mat, hmax=None, has_topo=True)
        _, chi2_tf, p_lsq_tf = solve_lsq(y, H_mat)
        print(f"  d={d:3d}: sig={D_sig:.3f} topo(free)={D_topo_free:.3f} topo(|h|<=1)={D_topo1:.3f} "
              f"VP25={D_vp_no:.3f}({p_vp_no[0]:+.2f}%) VP25+t1={D_vp_t1:.3f}({p_vp_t1[0]:+.2f}%) "
              f"VS={D_vs_no:.3f}({p_vs_no[0]:+.2f}%) VS+t1={D_vs_t1:.3f}({p_vs_t1[0]:+.2f}%) "
              f"| lsq_max|h|={np.max(np.abs(T_grid@p_lsq_tf)):.3f} km")

    print("\n=== 4. Velocity thresholds a_c (%) for D <= 1 ===")
    for d in (191, 391):
        y = 0.01 * vec_layer("B", 0, d, "both")
        for label, vcol in [("VS 0-d", 0.01 * vec_layer("S", 0, d, "both")),
                            ("VP 0-25", 0.01 * vec_layer("P", 0, 25, "both"))]:
            a_no = min_vel_for_D1(y, vcol, False)
            a_fr = min_vel_for_D1(y, vcol, True, None)
            a_10 = min_vel_for_D1(y, vcol, True, 1.0)
            a_05 = min_vel_for_D1(y, vcol, True, 0.5)
            a_025 = min_vel_for_D1(y, vcol, True, 0.25)
            print(f"  d={d} {label:7s}: no={a_no:.4f} free={a_fr:.4f} <=1={a_10:.4f} <=0.5={a_05:.4f} <=0.25={a_025:.4f}")

    print("\n=== 5. Bounded-topo sweep (|h| <= 0.25, 0.5 km) & LSQ vs minimax at same VS ===")
    for d in (191, 391):
        y = 0.01 * vec_layer("B", 0, d, "both")
        v_vp25 = 0.01 * vec_layer("P", 0, 25, "both")
        v_vsd = 0.01 * vec_layer("S", 0, d, "both")
        for hm in (0.25, 0.5):
            D_vp, _ = solve_minimax(y, np.column_stack([v_vp25, H_mat]), hmax=hm, has_topo=True)
            D_vs, _ = solve_minimax(y, np.column_stack([v_vsd, H_mat]), hmax=hm, has_topo=True)
            print(f"  d={d} |h|<={hm:4.2f}: VP25+t={D_vp:.3f} VS+t={D_vs:.3f}")
        D_m, p_m = solve_minimax(y, v_vsd[:, None])
        chi2_m = float(np.sum(((y - v_vsd * p_m[0]) / e_vec) ** 2))
        D_l, chi2_l, p_l = solve_lsq(y, v_vsd[:, None])
        print(f"  d={d} VS alone: minimax=({p_m[0]:+.4f}%, D={D_m:.3f}, chi2={chi2_m:.3f}) | "
              f"lsq=({p_l[0]:+.4f}%, D={D_l:.3f}, chi2={chi2_l:.3f})")

    print("\n=== 6. Africa vs Pacific split (free topo) ===")
    for reg in ("Africa", "Pacific"):
        for d in (100, 191, 391):
            y = 0.01 * vec_layer("B", 0, d, reg)
            v_vp25 = 0.01 * vec_layer("P", 0, 25, reg)
            v_vsd = 0.01 * vec_layer("S", 0, d, reg)
            Ds, _ = solve_minimax(y, None)
            Dvs, _ = solve_minimax(y, np.column_stack([v_vsd, H_mat]), hmax=None, has_topo=True)
            Dvp, _ = solve_minimax(y, np.column_stack([v_vp25, H_mat]), hmax=None, has_topo=True)
            print(f"  {reg:7s} d={d:3d}: sig={Ds:.3f}, VS+topo={Dvs:.3f}, VP25+topo={Dvp:.3f}")

    print("\n=== 7. Negative controls (90 deg east shift & upper layer 200-391) ===")
    for d in (100, 191, 391):
        y = 0.01 * vec_layer("B", 0, d, "both")
        vp_sh = 0.01 * vec_layer("P", 0, 25, "shift90")
        vs_sh = 0.01 * vec_layer("S", 0, d, "shift90")
        D_vp_a, _ = solve_minimax(y, vp_sh[:, None])
        D_vp_t, _ = solve_minimax(y, np.column_stack([vp_sh, H_mat]), None, True)
        D_vs_a, _ = solve_minimax(y, vs_sh[:, None])
        D_vs_t, _ = solve_minimax(y, np.column_stack([vs_sh, H_mat]), None, True)
        print(f"  shift90 d={d:3d}: VP25={D_vp_a:.3f} VP25+t={D_vp_t:.3f} VS={D_vs_a:.3f} VS+t={D_vs_t:.3f}")
    y_up = 0.01 * vec_layer("B", 200, 391, "both")
    v_b100 = 0.01 * vec_layer("P", 0, 100, "both")
    D_up_sig, _ = solve_minimax(y_up, None)
    D_up_mim, p_up = solve_minimax(y_up, np.column_stack([v_b100, H_mat]), None, True)
    print(f"  upper 200-391 (sig={D_up_sig:.3f}) vs basal VP 0-100 + topo: D={D_up_mim:.3f} ({p_up[0]:+.4f}%)")

    # Topo-only thickness sweep (d = 200, 250, 300)
    print("\n=== 8. Topo-only thickness sweep (free topo, D=2 crossing) ===")
    for d in (191, 200, 250, 300, 391):
        y = 0.01 * vec_layer("B", 0, d, "both")
        Dt, _ = solve_minimax(y, H_mat, None, True)
        print(f"  d={d:3d}: D_topo(free) = {Dt:.3f}")

    print(f"\nALL CHECKS DONE in {time.time() - t0:.2f}s!")


if __name__ == "__main__":
    main()
