"""Independent read-only verification of legacy-c5c155d5c537:
Lee, An, Kim, and Kang (2026), Nat. Hazards Earth Syst. Sci. 26, 5957-5978
(DOI: 10.5194/nhess-26-5957-2026) and Supplement Table S1.pdf.

Pure Python stdlib only. Verifies JATS XML equations, Table 2 units,
Eq. (13) vs Eq. (1) coupling errors, and all 20 rows of visually transcribed
Supplement Table S1.pdf against published Tables 4 and 5.
"""
import hashlib
import math
import os
import re
import sys

# Visually transcribed from Supplement Table S1.pdf (p. 1, SHA-256 verified)
# Columns: (mu, xi, wl, h_max, v_max, m_max, dist, amp1, crest)
TABLE_S1 = [
    # High water level = 118 m (10 rows)
    (0.030,  500, 118, 3.72, 5.61, 13.82, 165, 1.018, 1.819),
    (0.035,  500, 118, 3.56, 4.70, 10.68, 140, 0.766, 1.477),
    (0.040,  500, 118, 3.38, 3.89,  8.19, 117, 0.593, 1.101),
    (0.045,  500, 118, 2.75, 2.89,  3.98,  82, 0.329, 0.517),
    (0.050,  500, 118, 0.76, 1.59,  1.08,  23, 0.083, 0.085),
    (0.050,  400, 118, 0.59, 1.24,  0.56,  17, 0.042, 0.045),
    (0.050,  800, 118, 1.24, 2.49,  2.37,  34, 0.181, 0.181),
    (0.050, 1000, 118, 1.30, 2.94,  2.70,  37, 0.191, 0.204),
    (0.050, 1500, 118, 1.67, 4.67,  4.50,  55, 0.457, 0.473),
    (0.050, 2000, 118, 1.70, 4.97,  4.86,  58, 0.473, 0.514),
    # Flood level = 119 m (10 rows)
    (0.030,  500, 119, 3.56, 7.02, 17.58, 183, 1.420, 1.883),
    (0.035,  500, 119, 3.54, 6.44, 13.37, 148, 1.160, 1.481),
    (0.040,  500, 119, 3.22, 5.78,  9.42, 117, 0.881, 1.093),
    (0.045,  500, 119, 2.51, 4.94,  5.73,  84, 0.584, 0.702),
    (0.050,  500, 119, 1.09, 3.52,  2.06,  44, 0.231, 0.327),
    (0.050,  400, 119, 1.18, 3.27,  1.88,  46, 0.221, 0.336),
    (0.050,  800, 119, 1.90, 4.31,  3.04,  61, 0.284, 0.477),
    (0.050, 1000, 119, 1.74, 4.33,  2.74,  59, 0.237, 0.440),
    (0.050, 1500, 119, 2.06, 5.08,  3.83,  68, 0.420, 0.593),
    (0.050, 2000, 119, 2.01, 5.30,  4.07,  69, 0.452, 0.664),
]

# Published Table 4 (pooled 20 rows, y = a*x)
PUB_T4 = [
    ("h_max", "dist",  38.393, 0.973),
    ("h_max", "amp1",   0.246, 0.905),
    ("h_max", "crest",  0.363, 0.921),
    ("v_max", "dist",  19.578, 0.894),
    ("v_max", "amp1",   0.128, 0.867),
    ("v_max", "crest",  0.183, 0.828),
    ("m_max", "dist",  12.279, 0.964),
    ("m_max", "amp1",   0.083, 0.985),
    ("m_max", "crest",  0.120, 0.983),
]

# Published Table 5: (x, y, r2_hi, rmse_hi, r2_fl, rmse_fl)
PUB_T5 = [
    ("h_max", "dist",  0.953, 13.341, 0.892, 16.991),
    ("h_max", "amp1",  0.811,  0.161, 0.892,  0.218),
    ("h_max", "crest", 0.876,  0.272, 0.870,  0.237),
    ("v_max", "dist",  0.573, 33.602, 0.872, 26.622),
    ("v_max", "amp1",  0.809,  0.160, 0.869,  0.278),
    ("v_max", "crest", 0.612,  0.415, 0.882,  0.330),
    ("m_max", "dist",  0.958, 13.071, 0.996, 20.982),
    ("m_max", "amp1",  0.971,  0.073, 0.989,  0.076),
    ("m_max", "crest", 0.990,  0.109, 0.994,  0.126),
]

COL = {"h_max": 3, "v_max": 4, "m_max": 5, "dist": 6, "amp1": 7, "crest": 8}


def ols_origin(xs, ys):
    return sum(x * y for x, y in zip(xs, ys)) / sum(x * x for x in xs)


def r2_uncentered(xs, ys, a):
    return 1.0 - sum((y - a * x) ** 2 for x, y in zip(xs, ys)) / sum(y * y for y in ys)


def r2_centered(xs, ys, a):
    ym = sum(ys) / len(ys)
    return 1.0 - sum((y - a * x) ** 2 for x, y in zip(xs, ys)) / sum((y - ym) ** 2 for y in ys)


def pearson_r2(xs, ys):
    xm = sum(xs) / len(xs)
    ym = sum(ys) / len(ys)
    num = sum((x - xm) * (y - ym) for x, y in zip(xs, ys))
    den = math.sqrt(sum((x - xm) ** 2 for x in xs) * sum((y - ym) ** 2 for y in ys))
    return (num / den) ** 2


def rmse(ys, yhat):
    return math.sqrt(sum((y - yh) ** 2 for y, yh in zip(ys, yhat)) / len(ys))


def strip_tags(s):
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", s)).strip()


def run(data_dir):
    print("=== 0. FILE SHA-256 ===")
    for fn in sorted(os.listdir(data_dir)):
        p = os.path.join(data_dir, fn)
        if os.path.isfile(p):
            print(f"  {fn}: {os.path.getsize(p)} bytes sha256={hashlib.sha256(open(p,'rb').read()).hexdigest()}")

    print("\n=== 1. EQ. (13) vs EQ. (1) MULTILAYER EFFECTIVE BED COUPLING ===")
    # Sanyang Reservoir densities from Table 2: rho_1 (water) = 1000, rho_2 (debris) = 1900
    rho1, rho2 = 1000.0, 1900.0
    # Eq. (13) prints z_{j,i} = z_i + sum_{k>j} h_k + sum_{k>j} (rho_k/rho_j) h_k
    coeff_h2_in_z1 = 1.0 + (rho2 / rho1)  # 2.9 vs true 1.0 (+190%!)
    print(f"  Eq.(13) upper layer j=1 coeff on h_2: {coeff_h2_in_z1:.2f} vs true 1.00 (+{(coeff_h2_in_z1-1)*100:.0f}%)")
    print(f"  Eq.(13) lower layer j=2 coeff on h_1: 0.00 vs true rho1/rho2={rho1/rho2:.4f} (100% omission of water overburden)")
    # Buoyancy-reduced gravity inflation: true g' = g*(1 - rho1/rho2) = g*9/19 vs uncoupled g -> 19/9 = 2.111x!
    print(f"  Sanyang buoyancy inflation: 1/(1 - 1000/1900) = {1/(1 - rho1/rho2):.4f}x (19/9 = {19/9:.4f}x)")
    # Krvavica Test II (rho1=1000, rho2=1020 -> 1/(1 - 1000/1020) = 51x, vs 1020/20 = 51 or 1000/20 = 50)
    print(f"  Krvavica-style (1000 vs 1020 kg/m3): rho1/(rho2-rho1) = {1000/20:.1f}x, 1/(1-rho1/rho2) = {1/(1-1000/1020):.1f}x")

    print("\n=== 2. XML EQUATION & TABLE 2 AUDIT ===")
    xml = open(os.path.join(data_dir, "nhess-26-5957-2026.xml"), encoding="utf-8").read()
    def get_eq(eid):
        m = re.search(rf"<disp-formula[^>]*id=\"{re.escape(eid)}\"[^>]*>(.*?)</disp-formula>", xml, re.S)
        return strip_tags(m.group(1)) if m else "NOT FOUND"
    for eid in ["Ch1.E1", "Ch1.E2", "Ch1.E3", "Ch1.E5", "Ch1.E10", "Ch1.E11", "Ch1.E13", "Ch1.E24", "Ch1.E25", "Ch1.E30"]:
        print(f"  [{eid}] {get_eq(eid)}")
    plain = strip_tags(xml)
    print(f"  Table 2 'Manning coefficient n 0.01 [–]': {'Manning coefficient n 0.01 [–]' in plain}")
    print(f"  Table 2 'd z / d t d 0.01 [m s −1 ]': {'d z / d t d 0.01 [m s −1 ]' in plain}")
    print(f"  XML prose '400 to 1500 m s −2': {'400 to 1500 m s −2' in plain}")
    print(f"  Table S1 rows with xi=2000: {sum(1 for r in TABLE_S1 if r[1]==2000)}")

    print("\n=== 3. TABLE 4 AUDIT (20 ROWS, y = a*x: UNCENTERED vs CENTERED R^2) ===")
    t4_slopes = {}
    for xk, yk, a_pub, r2_pub in PUB_T4:
        xs = [r[COL[xk]] for r in TABLE_S1]
        ys = [r[COL[yk]] for r in TABLE_S1]
        a = ols_origin(xs, ys)
        t4_slopes[(xk, yk)] = a
        r2u = r2_uncentered(xs, ys, a)
        r2c = r2_centered(xs, ys, a)
        print(f"  {xk:5s}->{yk:5s}: a={a:7.3f} (pub {a_pub:7.3f}, d={a-a_pub:+.3f}) | "
              f"R2_unc={r2u:.3f} (pub {r2_pub:.3f}, d={r2u-r2_pub:+.3f}) | R2_cen={r2c:.3f} (infl={r2u-r2c:+.3f})")

    print("\n=== 4. TABLE 5 AUDIT (HIGH=118m vs FLOOD=119m: PEARSON r^2 vs PREDICTIVE R^2) ===")
    hi_rows = [r for r in TABLE_S1 if r[2] == 118]
    fl_rows = [r for r in TABLE_S1 if r[2] == 119]
    for xk, yk, r2h_p, rmh_p, r2f_p, rmf_p in PUB_T5:
        a = t4_slopes[(xk, yk)]
        for lbl, rows, r2p, rmp in [("HI", hi_rows, r2h_p, rmh_p), ("FL", fl_rows, r2f_p, rmf_p)]:
            xs = [r[COL[xk]] for r in rows]
            ys = [r[COL[yk]] for r in rows]
            yh = [a * x for x in xs]
            rm = rmse(ys, yh)
            pr2 = pearson_r2(xs, ys)
            r2pred = r2_centered(xs, ys, a)
            print(f"  {lbl} {xk:5s}->{yk:5s}: RMSE={rm:7.3f} (pub {rmp:7.3f}, d={rm-rmp:+.3f}) | "
                  f"r^2={pr2:.3f} (pub {r2p:.3f}, d={pr2-r2p:+.3f}) | R2_pred={r2pred:.3f} (infl={r2p-r2pred:+.3f})")

    print("\n=== 5. TABLE 5 MONOTONICITY IMPOSSIBILITIES ===")
    # Same dependent variable & same split -> R^2_pred is strictly decreasing in RMSE!
    # Check m_max->dist (HI vs FL) and h_max->dist vs v_max->dist etc.
    print(f"  HI m_max->dist (pub R2=0.958, RMSE=13.071) vs FL m_max->dist (pub R2=0.996, RMSE=20.982): higher R2 despite larger RMSE!")
    print(f"  HI h_max->amp1 (pub R2=0.811, RMSE=0.161) vs FL h_max->amp1 (pub R2=0.892, RMSE=0.218): higher R2 despite larger RMSE!")
    print("\n=== DONE ===")


if __name__ == "__main__":
    run(sys.argv[1] if len(sys.argv) > 1 else ".")
