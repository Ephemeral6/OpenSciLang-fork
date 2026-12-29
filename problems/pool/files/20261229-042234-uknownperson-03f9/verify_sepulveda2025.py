"""Independent verification script for legacy-6a171ad4578e (Sepulveda Araya et al. 2025, ACP 25, 8943-8958).

No author code is executed. Pure Python standard library (math) + analytical checks.
"""

import math


def np_grad(f, x):
    n = len(f)
    out = [0.0] * n
    out[0] = (f[1] - f[0]) / (x[1] - x[0])
    out[-1] = (f[-1] - f[-2]) / (x[-1] - x[-2])
    for i in range(1, n - 1):
        hs, hd = x[i] - x[i - 1], x[i + 1] - x[i]
        out[i] = (hs * hs * f[i + 1] + (hd * hd - hs * hs) * f[i] - hd * hd * f[i - 1]) / (hs * hd * (hs + hd))
    return out


def fv_crh(cre, p, g, cp):
    return [-(g / cp) * ((cre[k + 1] - cre[k]) / (p[k + 1] - p[k])) * 86400.0 for k in range(len(p) - 1)]


def main():
    G_A, CP_A = 9.8, 1080.0
    G_S, CP_S = 9.80665, 1004.709
    print("== [F1] Dry-air specific heat capacity cp=1080 bias ==")
    rat = (G_A / CP_A) / (G_S / CP_S)
    print(f"  author/IFS = {rat:.6f} ({100*(rat-1):.2f}%)  IFS/author = {1/rat:.6f}x (+{100*(1/rat-1):.2f}%)")
    r_lo = (9.8 / 1080.0) / (9.81 / 1004.5)
    r_hi = (9.8 / 1080.0) / (9.8 / 1005.0)
    print(f"  textbook range: [{100*(r_lo-1):.2f}%, {100*(r_hi-1):.2f}%]")

    print("\n== [F2] Staggered-grid np.gradient vs conservative np.diff (Test 1 col 0, Fu 201 K) ==")
    phl = [9586.25, 10018.75, 10451.25, 10883.75, 11362.5, 11887.5, 12412.5, 12937.5, 13500, 14100, 14700, 15300]
    fu = [135.811010761194, 135.929835621551, 136.062581193824, 139.341444996891, 138.673926835134, 134.0156741722, 125.586940308271, 112.816296427335, 92.6226480262559, 59.6670080222722, 59.3287971439925, 59.0077691700773]
    arch = [-0.228012970152685, -3.09214075175315, -2.6038364363817, 3.88964526645553, 9.77161660672414, 15.8288687161663, 23.4516841532593, 35.3631573669993, 21.7519825764121, 0.430702716767336]
    ga = [-(G_A / CP_A) * v * 86400.0 for v in np_grad(fu, phl)[1:-1]]
    fva = fv_crh(fu, phl, G_A, CP_A)
    fvs = fv_crh(fu, phl, G_S, CP_S)
    print(f"  max |recomputed_grad - archived_T1_C0| = {max(abs(a-b) for a,b in zip(ga, arch)):.2e} K/d")
    print(f"  layer 15 (top):  auth={ga[1]:+.3f}  fv_1080={fva[2]:+.3f}  fv_IFS={fvs[2]:+.3f} ({100*(ga[1]/fvs[2]-1):+.1f}%)")
    print(f"  layer 16 (2nd):  auth={ga[2]:+.3f}  fv_1080={fva[3]:+.3f}  fv_IFS={fvs[3]:+.3f} (SIGN FLIP)")
    print(f"  layer 21 (bot):  auth={ga[7]:+.3f}  fv_1080={fva[8]:+.3f}  fv_IFS={fvs[8]:+.3f} ({100*(ga[7]/fvs[8]-1):+.1f}%)")
    print(f"  layer 22 (clr):  auth={ga[8]:+.3f}  fv_1080={fva[9]:+.3f}  fv_IFS={fvs[9]:+.3f} ({ga[8]/fvs[9]:.1f}x phantom)")

    print("\n== [F3] Off-by-one [1:] shift in cloud-averaged LW CRH_bar (Test 1 col 21, 236 K) ==")
    p21 = [22575, 23425, 24275, 25187.5, 26162.5, 27137.5, 28112.5, 29137.5, 30212.5, 31287.5, 32362.5, 33512.5]
    fu21 = [92.6750816118997, 92.8963512605354, 93.1751332568514, 105.92665008771, 113.251787517721, 115.892547221753, 114.790831385245, 109.769927717526, 99.2733834036941, 81.5209193248164, 79.1734903556509, 76.8781048192499]
    b16_21 = [88.2517598381375, 88.5019125744045, 88.8225125897399, 99.7432029509196, 105.469118667947, 106.914330210691, 105.082094908034, 100.002249019263, 90.7750102892533, 76.7865764943858, 74.6170936166139, 72.4889396174639]
    g21_fu = [-(G_A / CP_A) * v * 86400.0 for v in np_grad(fu21, p21)]
    g21_b16 = [-(G_A / CP_A) * v * 86400.0 for v in np_grad(b16_21, p21)]
    dp_cl = [p21[k + 1] - p21[k] for k in range(2, 9)]
    # Exact conservative over cloudy layers k=2..8 (7 layers)
    crh_bar_fu_exact = -(G_S / CP_S) * ((fu21[9] - fu21[2]) / (p21[9] - p21[2])) * 86400.0
    crh_bar_b16_exact = -(G_S / CP_S) * ((b16_21[9] - b16_21[2]) / (p21[9] - p21[2])) * 86400.0
    crh_bar_fu_shift = sum(g21_fu[k] * dp_cl[k - 3] for k in range(3, 10)) / sum(dp_cl)
    crh_bar_b16_shift = sum(g21_b16[k] * dp_cl[k - 3] for k in range(3, 10)) / sum(dp_cl)
    crh_bar_fu_prev = sum(g21_fu[k] * dp_cl[k - 2] for k in range(2, 9)) / sum(dp_cl)
    flx_exact = fu21[2] - fu21[9]
    flx_shift = sum(g21_fu[k] * dp_cl[k - 3] for k in range(3, 10)) * CP_A / (G_A * 86400.0)
    print(f"  Fu LW CRH_bar: [1:]={crh_bar_fu_shift:+.3f} vs exact={crh_bar_fu_exact:+.3f} ({100*(crh_bar_fu_shift/crh_bar_fu_exact-1):+.1f}%) vs [:-1]={crh_bar_fu_prev:+.3f} (swing {crh_bar_fu_shift/crh_bar_fu_prev:.2f}x)")
    print(f"  Fu LW cloud flux budget: [1:]={flx_shift:+.3f} W/m^2 vs exact={flx_exact:+.3f} W/m^2 ({100*(flx_shift/flx_exact-1):+.1f}%)")
    print(f"  Baran16 - Fu LW CRH_bar: [1:]={crh_bar_b16_shift-crh_bar_fu_shift:+.3f} vs exact={crh_bar_b16_exact-crh_bar_fu_exact:+.3f} (ORDER FLIP)")

    print("\n== [F4] Confounded IWP ratios from archived 1-ecrad_inputs.zip ==")
    print(f"  Test 2a: 46.048/31.373 = {46.048/31.373:.3f}x (+{100*(46.048/30-1):.2f}% vs +{100*(31.373/30-1):.2f}%)")
    print(f"  Test 2b: 44.538/31.373 = {44.538/31.373:.3f}x (+{100*(44.538/30-1):.2f}% vs +{100*(31.373/30-1):.2f}%)")

    print("\n== [F5] Tripleclouds FSD=1 Gamma split & VMR/MMR factors ==")
    s_thin = 0.025 + 0.975 * math.exp(-1.0 * (1.0 + 0.5 * (1.0 + 0.5)))
    s_thick = 2.0 - s_thin
    print(f"  Gamma PDF (FSD=1): s_thin={s_thin:.4f} s_thick={s_thick:.4f} contrast={s_thick/s_thin:.2f}x")
    print(f"  CO2 MMR/VMR = {44.01/28.97:.3f}x  O2 MMR/VMR = {32.00/28.97:.3f}x")
    print(f"  Keshtgar et al. (2024) cv=718: cp_IFS/cv={CP_S/718:.3f}x  cp_1080/cv={CP_A/718:.3f}x")
    print("DONE.")


if __name__ == "__main__":
    main()
