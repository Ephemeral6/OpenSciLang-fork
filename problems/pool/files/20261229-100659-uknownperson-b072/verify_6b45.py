"""Independent verification of pool/20261226-060851-gavinnull-6b45
(Makar et al. 2021, Atmos. Chem. Phys. 21, 12291-12316).
Does not import or execute digitize_fig4b.py or verify_makar2021.py.
Usage:
  python verify_6b45.py [optional_path_to_fig4b_points.txt]
"""
import math, sys
import numpy as np


META = {
    "cars": (1.5, 2.4, 1.8, 2.43, 0.0240, 13.56),
    "mid": (1.9, 6.2, 2.2, 15.58, 0.118, 6.25),
    "trucks": (4.11, 14.8, 20.4, 20.43, 0.0361, 11.28),
}


def check_eq3_inversion() -> dict:
    inv = {}
    for name, (h, e2, e4, p_pr, k_pr, l_pr) in META.items():
        d2, d4 = (2.0 - h) ** 2, (4.0 - h) ** 2
        k_eq3 = math.log(e2 / e4) / (d4 - d2)
        p_eq3 = e2 * math.exp(k_eq3 * d2)
        l_1pct = math.sqrt(math.log(100) / k_pr)
        inv[name] = (h, p_eq3, k_eq3, p_pr, k_pr, l_pr)
        assert abs(round(k_eq3 / 2, 3 if name == "mid" else 4) - k_pr) < 1e-12
        print(f"  {name:6s}: k_eq3={k_eq3:.6f}, half={k_eq3/2:.6f} vs pr={k_pr}, "
              f"P_eq3={p_eq3:.4f} (x sqrt(2pi)={p_eq3*math.sqrt(2*math.pi):.3f} vs {p_pr}), "
              f"sqrt(ln100/k_pr)={l_1pct:.4f} vs {l_pr}")
    # Check lowest-layer [0, 49.8 m] mid-only ratio (fixed l_q)
    zs = np.linspace(0, 49.8, 4981)
    h, p_eq3, k_eq3, p_pr, k_pr, _ = inv["mid"]
    r_mid = float(np.mean(np.sqrt(p_pr * np.exp(-k_pr * (zs - h) ** 2))) /
                  np.mean(np.sqrt(p_eq3 * np.exp(-k_eq3 * (zs - h) ** 2))))
    assert abs(r_mid - 2.022) < 0.002
    # Equal-F_q fleet ratio on [0, 49.8 m]
    def avg_unit(use_pr):
        s = np.zeros_like(zs)
        for nm, (hh, pe, ke, pp, kp, _) in inv.items():
            s += (pp if use_pr else pe) * np.exp(-(kp if use_pr else ke) * (zs - hh) ** 2)
        return float(np.mean(np.sqrt(s)))
    r_fleet_eq = avg_unit(True) / avg_unit(False)
    print(f"[PASS] Eq. (3) inversion: mid ratio={r_mid:.3f}, equal-F fleet ratio={r_fleet_eq:.3f}.")
    return inv


def check_table2_and_coe_ioa() -> None:
    # North America Table 2 relative changes
    checks = [
        ("NO2 RMSE", 7.089, 5.665, 20.09, 25.14),
        ("NO2 MGE", 4.226, 3.542, 16.19, 19.31),
        ("NO2 IOA", 0.459, 0.546, 18.95, 15.93),
        ("PM2.5 RMSE", 7.933, 7.300, 7.98, 8.67),
        ("O3 |MB|", 0.097, 0.080, 17.53, 21.25),
    ]
    for nm, no, vit, e_no, e_v in checks:
        assert abs(abs(vit - no) / no * 100 - e_no) < 0.01
        assert abs(abs(vit - no) / vit * 100 - e_v) < 0.01
    # Table 3 July PM2.5 VIT (COE=-0.061, IOA=0.467)
    assert abs(0.467 - (1 - 0.061) / 2) > 0.00075
    print("[PASS] Table 2 NA relative-change denominators & Table 3 July PM2.5 VIT COE/IOA deviation.")


def check_fig4b_points(path: str, inv: dict) -> None:
    pts = {}
    with open(path, encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            p = line.split()
            pts.setdefault(p[0], []).append((float(p[1]), float(p[2])))
    peaks = {}
    for k in ("cars", "mid", "trucks"):
        h, p_eq3, k_eq3, p_pr, k_pr, l_pr = inv[k]
        arr = np.array(pts[k])
        arr = arr[arr[:, 1] >= 1.0]
        x = -((arr[:, 0] - h) ** 2)
        sl, ic = np.polyfit(x, np.log(arr[:, 1]), 1)
        K0 = math.exp(ic)
        peaks[k] = K0
        rm1 = math.sqrt(float(np.mean((arr[:, 1] - K0 * np.exp(0.5 * k_pr * x)) ** 2)))
        rm2 = math.sqrt(float(np.mean((arr[:, 1] - K0 * np.exp(0.5 * k_eq3 * x)) ** 2)))
        rm3 = math.sqrt(float(np.mean((arr[:, 1] - K0 * np.exp(k_pr * x)) ** 2)))
        assert 0.98 < (2 * sl / k_pr) < 1.01 and rm1 < 0.05 and rm2 > 1.5 and rm3 > 1.5
        print(f"  fig4b {k:6s}: n={len(arr):2d}, 2*slope={2*sl:.5f} ({2*sl/k_pr:.3f}x pr, {2*sl/k_eq3:.3f}x eq3), "
              f"RMSE H1={rm1:.3f}, H2={rm2:.2f}, H3={rm3:.2f}")
    comb = np.array(pts["combined"])
    comb = comb[comb[:, 1] >= 1.0]
    def comb_pred(pm_val):
        PF = {k: (peaks[k] / (0.4 * inv[k][5])) ** 2 for k in ("cars", "mid", "trucks")}
        F = {"cars": PF["cars"] / inv["cars"][3], "mid": PF["mid"] / pm_val, "trucks": PF["trucks"] / inv["trucks"][3]}
        lbar = sum(inv[k][5] * F[k] for k in PF) / sum(F.values())
        E = sum(PF[k] * np.exp(-inv[k][4] * (comb[:, 0] - inv[k][0]) ** 2) for k in PF)
        return 0.4 * lbar * np.sqrt(E)
    rm_1558 = math.sqrt(float(np.mean((comb[:, 1] - comb_pred(15.58)) ** 2)))
    rm_621 = math.sqrt(float(np.mean((comb[:, 1] - comb_pred(6.2146)) ** 2)))
    assert rm_1558 < 0.35 and rm_621 > 1.6
    print(f"[PASS] Fig. 4(b) combined curve: Pm=15.58 RMSE={rm_1558:.3f}, Pm=6.2146 RMSE={rm_621:.3f}.")


if __name__ == "__main__":
    inv = check_eq3_inversion()
    check_table2_and_coe_ioa()
    if len(sys.argv) > 1:
        check_fig4b_points(sys.argv[1], inv)
    print("ALL INDEPENDENT CHECKS PASSED.")
