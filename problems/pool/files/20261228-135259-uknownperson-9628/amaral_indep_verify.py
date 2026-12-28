"""Independent verification of legacy-447be93e1a20
(Amaral et al. 2026, Wind Energy Science 11(9), 3401-3426, doi:10.5194/wes-11-3401-2026).

Usage:
    python amaral_indep_verify.py <path_to_wes-11-3401-2026-f21.png>
"""
import math
import sys
import numpy as np
from PIL import Image


def find_panels(img):
    # Locate the 6 rectangular axes boxes in the 2x3 Fig. C1 grid
    gray = img.mean(axis=2)
    dark = gray < 80
    H, W = dark.shape
    # Find horizontal border lines spanning > 18% of width
    h_rows = np.where(dark.sum(axis=1) > 0.55 * W)[0]
    # Cluster contiguous rows
    h_groups = np.split(h_rows, np.where(np.diff(h_rows) > 10)[0] + 1)
    h_centers = [int(round(g.mean())) for g in h_groups]
    # Restrict to plot area (exclude legend box at bottom)
    h_centers = [y for y in h_centers if y < 0.85 * H]
    print("detected h_centers:", h_centers)
    row_pairs = [(h_centers[0], h_centers[1]), (h_centers[2], h_centers[3])]

    # Find vertical border lines inside first row spanning > 60% of row height
    y0, y1 = row_pairs[0]
    v_cols = np.where(dark[y0:y1, :].sum(axis=0) > 0.8 * (y1 - y0))[0]
    v_groups = np.split(v_cols, np.where(np.diff(v_cols) > 10)[0] + 1)
    v_centers = [int(round(g.mean())) for g in v_groups]
    col_pairs = [(v_centers[0], v_centers[1]), (v_centers[2], v_centers[3]), (v_centers[4], v_centers[5])]
    panels = []
    for r, (yt, yb) in enumerate(row_pairs):
        for c, (xl, xr) in enumerate(col_pairs):
            panels.append((r, c, xl, xr, yt, yb))
    return panels


def measure_bars(img, panel, ymin, ymax, cases):
    r, c, xl, xr, yt, yb = panel
    # Crop just inside border lines
    sub = img[yt + 4 : yb - 3, xl + 4 : xr - 4, :].astype(int)
    H, W, _ = sub.shape
    R, G, B = sub[:, :, 0], sub[:, :, 1], sub[:, :, 2]
    # Color masks: matplotlib default blue #1f77b4, black #000000, pure red
    m_blue = (B - R > 60) & (B > 130) & (R < 90)
    m_black = (R < 25) & (G < 25) & (B < 25)
    m_red = (R > 190) & (G < 50) & (B < 50)

    def extract_bars(mask):
        cols = np.where(mask.sum(axis=0) > 2)[0]
        if len(cols) == 0:
            return []
        groups = np.split(cols, np.where(np.diff(cols) > 5)[0] + 1)
        bars = []
        for g in groups:
            if len(g) < 6:
                continue
            xmid = int(round(g.mean()))
            # Scan contiguous colored pixels from bottom up near center columns
            band = mask[:, g[0] + 1 : g[-1]].sum(axis=1) > max(1, (len(g) - 2) * 0.5)
            ys = np.where(band)[0]
            if len(ys) == 0 or ys.max() < 0.85 * H:
                continue
            top_y = int(ys.min())
            clipped = top_y <= 2
            # Convert top_y relative to inner frame (yt+3..yb-1 -> true span yb-yt)
            frac = ((yb - yt) - (top_y + 4)) / float(yb - yt)
            bars.append((xmid, frac, clipped))
        return bars

    b_bars = extract_bars(m_blue)
    k_bars = extract_bars(m_black)
    r_bars = extract_bars(m_red)
    # Match red bars to nearest case (blue/black always have all len(cases))
    out = []
    for i, name in enumerate(cases):
        sim = ymin + b_bars[i][1] * (ymax - ymin)
        exp = ymin + k_bars[i][1] * (ymax - ymin)
        # Find red bar closest to black bar xmid (within 8% of panel width)
        re_val, clipped = 0.0, False
        for xm, frac, clp in r_bars:
            if 0 < xm - k_bars[i][0] < 0.14 * W:
                re_val = frac * 30.0
                clipped = clp
                break
        out.append((name, sim, exp, re_val, clipped))
    return out


def verify_fig_c1(path):
    img = np.array(Image.open(path).convert("RGB"))
    panels = find_panels(img)
    specs = [
        ("<T>", 30.0, 40.0, ["FB", "SuLS", "SuHS", "PiLS", "PiHS"], False),
        ("T'", 0.0, 1.5, ["SuLS", "SuHS", "PiLS", "PiHS"], False),
        ("phi_T", 60.0, 120.0, ["SuLS", "SuHS", "PiLS", "PiHS"], True),
        ("<M>", 2.5, 3.5, ["FB", "SuLS", "SuHS", "PiLS", "PiHS"], False),
        ("M'", 0.0, 0.6, ["SuLS", "SuHS", "PiLS", "PiHS"], False),
        ("phi_M", 60.0, 120.0, ["SuLS", "SuHS", "PiLS", "PiHS"], True),
    ]
    print("=== A. FIG. C1 BAR MEASUREMENT (ALL 26 BARS) ===")
    err_load_sim, err_load_exp = [], []
    err_phi_exp, err_phi_sim = [], []
    sign_match_sim = 0
    for panel, (lbl, ymin, ymax, cases, is_phi) in zip(panels, specs):
        bars = measure_bars(img, panel, ymin, ymax, cases)
        for name, sim, exp, re_bar, clipped in bars:
            re_exp = abs(sim - exp) / exp * 100.0
            re_sim = abs(sim - exp) / sim * 100.0
            d_exp = re_bar - re_exp
            d_sim = re_bar - re_sim
            tag = " [CLIPPED@30]" if clipped else ""
            print(f"  {lbl:5s} {name:4s}: Sim={sim:6.3f}, Exp={exp:6.3f}, |RE|_bar={re_bar:5.2f}%, "
                  f"/Exp={re_exp:6.2f}% (d={d_exp:+6.2f}), /Sim={re_sim:6.2f}% (d={d_sim:+6.2f}){tag}")
            if not clipped:
                if is_phi:
                    err_phi_exp.append(abs(d_exp))
                    err_phi_sim.append(abs(d_sim))
                else:
                    err_load_exp.append(abs(d_exp))
                    err_load_sim.append(abs(d_sim))
                    if abs(d_sim) < abs(d_exp):
                        sign_match_sim += 1
    print(f"\nLoad |RE| (n={len(err_load_sim)} non-clipped): MAE(/Sim)={np.mean(err_load_sim):.3f} pp, "
          f"MAE(/Exp)={np.mean(err_load_exp):.3f} pp, closer-to-/Sim={sign_match_sim}/{len(err_load_sim)}")
    print(f"Phase |RE| (n={len(err_phi_exp)}): MAE(/Exp)={np.mean(err_phi_exp):.3f} pp, "
          f"MAE(/Sim)={np.mean(err_phi_sim):.3f} pp")


def verify_geometry():
    print("\n=== B. ANALYTICAL & GEOMETRY CHECKS ===")
    D, U0, rpm = 2.381, 4.0, 240.0
    R = D / 2.0
    # Blockage
    b_tunnel = math.pi * R ** 2 / (13.84 * 3.84) * 100.0
    b_58_16 = (math.pi / 4.0) / (5.8 * 1.6) * 100.0
    print(f"Blockage: 13.84x3.84 m -> {b_tunnel:.4f}% | 5.8Dx1.6D ({5.8*D:.4f}x{1.6*D:.4f} m) -> {b_58_16:.4f}% (Table 3: 8.46%)")
    # Tip clearance
    z_trans, z_rot, H = 2.086, 0.730 + 1.458, 3.84
    c_trans, c_rot = H - (z_trans + R), H - (z_rot + R)
    print(f"z_rc: Translation={z_trans:.3f} m, Rotation={z_rot:.3f} m (delta={z_rot-z_trans:.3f} m)")
    print(f"Top-tip clearance: Trans={c_trans:.4f} m, Rot={c_rot:.4f} m (shrink={(c_trans-c_rot)/c_trans*100:.2f}%)")
    # TSR
    lam = math.pi * D * (rpm / 60.0) / U0
    lam_lo = math.pi * (D - 0.0005) * (rpm / 60.0) / U0
    lam_hi = math.pi * (D + 0.0005) * (rpm / 60.0) / U0
    print(f"TSR: exact={lam:.6f}, half-ULP=[{lam_lo:.4f}, {lam_hi:.4f}], Table 1=7.476")
    # DTU 10 MW scaling (lambda_L=75, lambda_UR=3)
    print(f"DTU 10 MW U_R/lambda_UR = 11.4/3 = {11.4/3:.2f} m/s vs 4.0 m/s (+{(4.0-3.8)/3.8*100:.2f}%)")
    # Cross-DOF Yaw vs Roll/Pitch lever arm ratio (Table 2: L2=0.267, R=1.1905; L1=1.458)
    L1, L2 = 1.458, 0.267
    r_yaw_tip = math.hypot(L2, R)
    r_yaw_rc = L2
    print(f"Yaw lever arm: blade-tip sqrt(L2^2+R^2)={r_yaw_tip:.4f} m vs rotor-center L2={r_yaw_rc:.4f} m (ratio={r_yaw_tip/r_yaw_rc:.4f}x)")


if __name__ == "__main__":
    verify_fig_c1(sys.argv[1])
    verify_geometry()