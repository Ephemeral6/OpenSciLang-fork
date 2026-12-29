"""Independent verification script for OpenSciLang record legacy-e356d06b5487
(Aschonitis et al., 2022, Earth Syst. Sci. Data 14, 163-177;
doi:10.5194/essd-14-163-2022; Supplement; PANGAEA 10.1594/PANGAEA.932638).

Written independently without executing any author-supplied code.
Uses pure Python stdlib plus tifffile (for reading GeoTIFF rasters when present
in --data-dir). All checks run single-threaded in < 5 s and < 60 MB RAM.
"""
from __future__ import annotations

import argparse
import datetime
from fractions import Fraction as F
import math
import os
import re
import struct
import xml.etree.ElementTree as ET


def verify_exact(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(f"MISMATCH: {msg}")


def parse_dbf(path: str) -> list[dict[str, object]]:
    with open(path, "rb") as f:
        data = f.read()
    num_rec, hdr_len, rec_len = struct.unpack_from("<IHH", data, 4)
    fields = []
    pos = 32
    while data[pos] != 0x0D:
        name = data[pos : pos + 11].split(b"\x00", 1)[0].decode("ascii")
        ftype = chr(data[pos + 11])
        flen = data[pos + 16]
        fields.append((name, ftype, flen))
        pos += 32
    rows = []
    offset = hdr_len
    for _ in range(num_rec):
        rec = data[offset : offset + rec_len]
        offset += rec_len
        if rec[:1] == b"*":
            continue
        c = 1
        d: dict[str, object] = {}
        for name, ftype, flen in fields:
            raw = rec[c : c + flen].decode("ascii", "replace").strip()
            c += flen
            if ftype in ("N", "F") and raw:
                d[name.upper()] = float(raw) if "." in raw or "e" in raw.lower() else int(raw)
            else:
                d[name.upper()] = raw
        rows.append(d)
    return rows


def parse_aux_stats(path: str) -> dict[str, float]:
    txt = open(path, "r", encoding="utf-8", errors="ignore").read()
    out = {}
    for k in ("STATISTICS_MINIMUM", "STATISTICS_MAXIMUM", "STATISTICS_MEAN", "STATISTICS_STDDEV"):
        m = re.search(rf'key="{k}">([^<]+)</MDI>', txt)
        if m:
            out[k] = float(m.group(1))
    return out


def thornthwaite_series(temps: list[float], lat_deg: float, denom: float = 360.0,
                        trunc_alpha: bool = False, cap_high_t: bool = False) -> tuple[float, float, list[float]]:
    days = [31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]
    djs = [15, 46, 74, 105, 135, 166, 196, 227, 258, 288, 319, 349]
    big_j = sum((t / 5.0) ** 1.514 if t > 0.0 else 0.0 for t in temps)
    if trunc_alpha:
        alpha = 6.75e-7 * big_j**3 - 7.71e-5 * big_j**2 + 1.79e-2 * big_j + 0.492
    else:
        alpha = 6.75e-7 * big_j**3 - 7.71e-5 * big_j**2 + 1.792e-2 * big_j + 0.49239
    phi = math.radians(lat_deg)
    out = []
    for t, n, dj in zip(temps, days, djs):
        delta = 0.409 * math.sin(2.0 * math.pi * dj / 365.0 - 1.39)
        x = 1.0 - (math.tan(phi) ** 2) * (math.tan(delta) ** 2)
        if x <= 0.0:
            x = 0.00001
        ws = math.pi / 2.0 - math.atan(-math.tan(phi) * math.tan(delta) / math.sqrt(x))
        daylight = (24.0 / math.pi) * ws
        if t <= 0.0:
            unadj = 0.0
        elif cap_high_t and t >= 26.5:
            unadj = -415.85 + 32.24 * t - 0.43 * t * t
        else:
            unadj = 16.0 * ((10.0 * t / big_j) ** alpha)
        out.append(unadj * (daylight * n / denom))
    return big_j, alpha, out


def check_equations_and_tables() -> None:
    print("== CE1: Thornthwaite Eq. (1)-(3c) ==")
    ep_ratio = F(360, 365)
    cth_ratio = F(365, 360)
    print(f"  360/365 = {ep_ratio} ({float(ep_ratio - 1)*100:+.4f}%), 365/360-1 = {cth_ratio - 1} ({float(cth_ratio - 1)*100:+.4f}%)")
    verify_exact(ep_ratio == F(72, 73) and cth_ratio - 1 == F(1, 72), "360/365 exact ratios")

    jc = (complex(-5.0, 0.0) / 5.0) ** 1.514
    print(f"  Eq. (2b) at T=-5 C: {jc.real:+.4f}{jc.imag:+.4f}j")
    verify_exact(abs(jc.imag) > 0.99, "Eq. 2b complex at -5 C")

    t_prof = [26.5, 27.5, 29.0, 30.5, 29.5, 28.5, 28.0, 28.0, 27.5, 27.5, 27.0, 26.0]
    j_std, a_std, ep_std = thornthwaite_series(t_prof, 10.0, 360.0, False, False)
    _, _, ep_asc = thornthwaite_series(t_prof, 10.0, 365.0, True, False)
    _, _, ep_wil = thornthwaite_series(t_prof, 10.0, 360.0, False, True)
    print(f"  10N tropical profile: std/360={sum(ep_std):.2f}, asc/365+trunc={sum(ep_asc):.2f} ({(sum(ep_asc)/sum(ep_std)-1)*100:+.2f}%), Willmott cap={sum(ep_wil):.2f}")
    print(f"  Uncapped vs Willmott: annual={(sum(ep_std)/sum(ep_wil)-1)*100:+.2f}%, Apr(30.5 C)={(ep_std[3]/ep_wil[3]-1)*100:+.2f}%")

    print("\n== CE2: p.w.a. Eq. (10) Cauchy-Schwarz Bias & Lake Garda (Fig. S5a) ==")
    ep2 = [F(100), F(100)]
    er2 = [F(80), F(120)]
    c_sum2 = sum(er2) / sum(ep2)
    c_ols2 = sum(r * p for r, p in zip(er2, ep2)) / sum(p * p for p in ep2)
    c_pwa2 = sum(r * (r / p) for r, p in zip(er2, ep2)) / sum(er2)
    var2 = sum(p * ((r / p - c_sum2) ** 2) for r, p in zip(er2, ep2)) / sum(ep2)
    print(f"  2-month witness: C_sum={c_sum2}, C_OLS={c_ols2}, C_pwa={c_pwa2} ({float(c_pwa2):.4f}), Var/C_sum={var2/c_sum2}")
    verify_exact(c_pwa2 - c_sum2 == var2 / c_sum2 and c_pwa2 == F(26, 25), "Cauchy-Schwarz identity")

    # Exact values visually read from Supplement PDF p. 15 Fig. S5(a)
    ep_lg = [F(x) for x in ("0.9", "7.0", "27.0", "52.3", "89.5", "122.1", "142.1", "124.7", "86.2", "46.4", "16.3", "4.0")]
    er_lg = [F(x) for x in ("10.7", "20.9", "47.0", "66.9", "94.0", "116.0", "135.0", "116.0", "81.0", "45.0", "22.0", "14.0")]
    act_strict = [i for i in range(12) if ep_lg[i] > 45 and er_lg[i] > 45]
    act_ge = [i for i in range(12) if ep_lg[i] >= 45 and er_lg[i] >= 45]
    c_pwa_s = sum(er_lg[i] * (er_lg[i] / ep_lg[i]) for i in act_strict) / sum(er_lg[i] for i in act_strict)
    c_sum_s = sum(er_lg[i] for i in act_strict) / sum(ep_lg[i] for i in act_strict)
    c_pwa_ge = sum(er_lg[i] * (er_lg[i] / ep_lg[i]) for i in act_ge) / sum(er_lg[i] for i in act_ge)
    c_ols_lg = sum(r * p for r, p in zip(er_lg, ep_lg)) / sum(p * p for p in ep_lg)
    ybar = sum(er_lg) / 12
    sse_ols = sum((r - c_ols_lg * p) ** 2 for r, p in zip(er_lg, ep_lg))
    sst_c = sum((r - ybar) ** 2 for r in er_lg)
    r2_lg = 1 - float(sse_ols / sst_c)
    unw_mean = sum(r / p for r, p in zip(er_lg, ep_lg)) / 12
    cold = [i for i in range(12) if i not in act_strict]
    cold_er = sum(er_lg[i] for i in cold)
    cold_ep = sum(ep_lg[i] for i in cold)
    err_ep = sum(ep_lg) - sum(er_lg)
    err_eps = F("0.99") * sum(ep_lg) - sum(er_lg)
    rmse_ep = math.sqrt(float(sum((p - r) ** 2 for p, r in zip(ep_lg, er_lg)) / 12))
    rmse_eps = math.sqrt(float(sum((F("0.99") * p - r) ** 2 for p, r in zip(ep_lg, er_lg)) / 12))
    print(f"  Lake Garda strict >45 (Apr-Sep, n={len(act_strict)}): C_pwa={float(c_pwa_s):.6f} > C_sum={float(c_sum_s):.6f} (bias={float(c_pwa_s - c_sum_s):+.6f})")
    print(f"  Lake Garda >=45 (Apr-Oct, n={len(act_ge)}): C_pwa={float(c_pwa_ge):.6f}; OLS={float(c_ols_lg):.6f}, centered R2={r2_lg:.6f}")
    print(f"  Lake Garda unweighted mean={float(unw_mean):.4f}, *142.1={float(unw_mean*F('142.1')):.2f} (diff={float(unw_mean*F('142.1')-135):.2f})")
    print(f"  Lake Garda cold 6 months: Er={float(cold_er):.1f}, Ep={float(cold_ep):.1f}, deficit={float(cold_er-cold_ep):.1f} mm")
    print(f"  Lake Garda annual: Er={float(sum(er_lg)):.1f}, Ep={float(sum(ep_lg)):.1f} (err={float(err_ep):+.2f}), Eps(0.99)={float(F('0.99')*sum(ep_lg)):.3f} (err={float(err_eps):+.3f}, {(float(err_eps/err_ep)-1)*100:+.2f}% worse)")
    print(f"  Lake Garda monthly RMSE: Ep={rmse_ep:.3f} vs Eps(0.99)={rmse_eps:.3f} (diff={rmse_eps-rmse_ep:+.3f})")

    print("\n== CE3: Aridity Indices & Table 2 Pooled (n=525) ==")
    # AI_TH = 100*(S - 0.6*D)/Ey >= -60 for all P_i >= 0, E_i > 0
    ai_min = F(100) * (F(0) - F(3, 5) * F(1200)) / F(1200)
    verify_exact(ai_min == F(-60), "AI_TH lower bound -60")
    for t, k in ((-60, 1), (30, 2), (930, 3)):
        verify_exact(abs(math.log10(t + 70) - k) < 1e-12, f"Fig 6 shift {t}")
    print(f"  AI_TH min (P=0) = {ai_min}; Fig. 6 ticks -60, 30, 930 satisfy log10(x+70) = 1, 2, 3")

    # Table 2 pooled from VoR p. 170
    u_mae_0 = (197 * F("0.169") + 328 * F("0.151")) / 525
    u_mae_1 = (197 * F("0.036") + 328 * F("0.264")) / 525
    u_me_0 = (197 * F("0.169") + 328 * F("0.035")) / 525
    u_me_1 = (197 * F("0.003") + 328 * F("0.233")) / 525
    u_rmse_0 = math.sqrt((197 * 0.194**2 + 328 * 0.264**2) / 525)
    u_rmse_1 = math.sqrt((197 * 0.056**2 + 328 * 0.376**2) / 525)
    t_mae_0 = (257 * F("12.8") + 268 * F("14.9")) / 525
    t_mae_1 = (257 * F("6.3") + 268 * F("26.7")) / 525
    t_me_0 = (257 * F("12.7") + 268 * F("3.0")) / 525
    t_me_1 = (257 * F("3.6") + 268 * F("24.2")) / 525
    t_rmse_0 = math.sqrt((257 * 15.1**2 + 268 * 26.6**2) / 525)
    t_rmse_1 = math.sqrt((257 * 10.0**2 + 268 * 39.4**2) / 525)
    print(f"  AI_UNEP pooled: MAE {float(u_mae_0):.4f}->{float(u_mae_1):.4f} ({(float(u_mae_1/u_mae_0)-1)*100:+.1f}%), ME {float(u_me_0):.4f}->{float(u_me_1):.4f} ({(float(u_me_1/u_me_0)-1)*100:+.1f}%), RMSE {u_rmse_0:.4f}->{u_rmse_1:.4f} ({(u_rmse_1/u_rmse_0-1)*100:+.1f}%)")
    print(f"  AI_TH   pooled: MAE {float(t_mae_0):.3f}->{float(t_mae_1):.3f} ({(float(t_mae_1/t_mae_0)-1)*100:+.1f}%), ME {float(t_me_0):.3f}->{float(t_me_1):.3f} ({(float(t_me_1/t_me_0)-1)*100:+.1f}%), RMSE {t_rmse_0:.3f}->{t_rmse_1:.3f} ({(t_rmse_1/t_rmse_0-1)*100:+.1f}%)")
    print(f"  Humid AI_UNEP MAE {(0.264/0.151-1)*100:+.1f}%, ME {(0.233/0.035-1)*100:+.1f}%, RMSE {(0.376/0.264-1)*100:+.1f}%")
    print(f"  Humid AI_TH   MAE {(26.7/14.9-1)*100:+.1f}%, ME {(24.2/3.0-1)*100:+.1f}%, RMSE {(39.4/26.6-1)*100:+.1f}%")

    print("\n== CE5: Fig. S4a vs S4b Sign Flip ==")
    me_m = F("-5.7")
    me_a = F("68.1")
    print(f"  12 * ({float(me_m):+.1f}) = {float(12*me_m):+.1f} vs printed {float(me_a):+.1f} (discrepancy = {float(me_a - 12*me_m):+.1f} mm/yr)")
    verify_exact(me_a - 12 * me_m == F("136.5"), "Fig S4 sign flip")

    print("\n== PC1, PC2, PC5: Table 1 Controls & Polar Guard ==")
    m_n, a_n = [720, 960, 4620], [60, 80, 385]
    pm_rmse0 = math.sqrt(sum(n * r**2 for n, r in zip(m_n, [46.4, 74.2, 20.1])) / 6300)
    pm_rmse1 = math.sqrt(sum(n * r**2 for n, r in zip(m_n, [31.0, 63.7, 15.3])) / 6300)
    pa_rmse0 = math.sqrt(sum(n * r**2 for n, r in zip(a_n, [500.1, 800.2, 184.7])) / 525)
    pa_rmse1 = math.sqrt(sum(n * r**2 for n, r in zip(a_n, [177.9, 317.0, 126.0])) / 525)
    pm_me0 = sum(n * x for n, x in zip(m_n, [-39.7, -60.5, -7.4])) / 6300
    pm_me1 = sum(n * x for n, x in zip(m_n, [4.1, 17.3, -6.9])) / 6300
    pa_me0 = sum(n * x for n, x in zip(a_n, [-476.2, -726.5, -89.3])) / 525
    pa_me1 = sum(n * x for n, x in zip(a_n, [49.8, 208.0, -83.1])) / 525
    pm_mae0 = sum(n * x for n, x in zip(m_n, [40.3, 64.6, 14.5])) / 6300
    pm_mae1 = sum(n * x for n, x in zip(m_n, [22.6, 45.2, 11.9])) / 6300
    pa_mae0 = sum(n * x for n, x in zip(a_n, [476.2, 730.5, 116.6])) / 525
    pa_mae1 = sum(n * x for n, x in zip(a_n, [142.1, 256.8, 101.6])) / 525
    print(f"  PC1 monthly: ME {pm_me0:.2f}/{pm_me1:.2f}, MAE {pm_mae0:.2f}/{pm_mae1:.2f}, RMSE {pm_rmse0:.2f}/{pm_rmse1:.2f}")
    print(f"  PC1 annual:  ME {pa_me0:.2f}/{pa_me1:.2f}, MAE {pa_mae0:.2f}/{pa_mae1:.2f}, RMSE {pa_rmse0:.2f}/{pa_rmse1:.2f}")
    for lbl, mm, ma in (
        ("CA Ep", F("-39.7"), F("-476.2")),
        ("CA Eps", F("4.1"), F("49.8")),
        ("AU Ep", F("-60.5"), F("-726.5")),
        ("AU Eps", F("17.3"), F("208.0")),
        ("EU Ep", F("-7.4"), F("-89.3")),
        ("EU Eps", F("-6.9"), F("-83.1")),
    ):
        diff = abs(12 * mm - ma)
        verify_exact(diff <= F("0.65"), f"PC2 {lbl}: {diff}")
    print("  PC2 all 6 regional Table 1 ME pairs satisfy |12*ME_m - ME_a| <= 0.65 mm/yr")

    phi75 = math.radians(75.0)
    for d, target in ((0.409, 24.0), (-0.409, 0.0)):
        ws = math.pi / 2.0 - math.atan(-math.tan(phi75) * math.tan(d) / math.sqrt(0.00001))
        nh = (24.0 / math.pi) * ws
        print(f"  PC5 75N delta={d:+.3f}: N={nh:.3f} h (target {target:.1f} h)")
        verify_exact(abs(nh - target) < 0.02, "PC5 polar guard")


def check_pangaea_archive(data_dir: str) -> None:
    import tifffile
    print("\n== CE4 & PC4: PANGAEA VAT DBFs, aux.xml, TFW & GeoTIFF Subsampling ==")
    res_names = ["Cth_30arc-sec", "Cth_2_5arc-min", "Cth_5arc-min", "Cth_10arc-min", "Cth_0_5deg"]
    for rn in res_names:
        dbf = parse_dbf(os.path.join(data_dir, f"{rn}.tif.vat.dbf"))
        aux = parse_aux_stats(os.path.join(data_dir, f"{rn}.tif.aux.xml"))
        tfw = [float(x) for x in open(os.path.join(data_dir, f"{rn}.tfw")).read().split()]
        tot = sum(int(r["COUNT"]) for r in dbf)
        zero = sum(int(r["COUNT"]) for r in dbf if int(r["VALUE"]) == 0)
        gap_1_8 = sum(int(r["COUNT"]) for r in dbf if 1 <= int(r["VALUE"]) <= 8)
        min_pos = min(int(r["VALUE"]) for r in dbf if int(r["VALUE"]) > 0)
        max_val = max(int(r["VALUE"]) for r in dbf)
        mean_all = sum(int(r["VALUE"]) * int(r["COUNT"]) for r in dbf) / tot
        var_all = sum(((int(r["VALUE"]) - mean_all) ** 2) * int(r["COUNT"]) for r in dbf) / tot
        sd_pop = math.sqrt(var_all)
        sd_samp = math.sqrt(var_all * tot / (tot - 1))
        mean_nz = sum(int(r["VALUE"]) * int(r["COUNT"]) for r in dbf if int(r["VALUE"]) > 0) / (tot - zero)
        print(f"  {rn}: tot={tot:,}, zero={zero:,} ({100*zero/tot:.2f}%), gap[1..8]={gap_1_8}, min+={min_pos}, max={max_val}")
        print(f"    VAT mean={mean_all:.6f} (aux={aux.get('STATISTICS_MEAN'):.6f}), SD_pop={sd_pop:.6f}, SD_samp={sd_samp:.6f} (aux={aux.get('STATISTICS_STDDEV'):.6f}), mean_nz={mean_nz/100:.4f}, tfw_UL=({tfw[4]:.7f},{tfw[5]:.7f})")
        verify_exact(gap_1_8 == 0, f"{rn} gap 1..8 non-empty")
        verify_exact(abs(mean_all - aux["STATISTICS_MEAN"]) < 1e-4, f"{rn} mean vs aux.xml")
        verify_exact(abs(sd_samp - aux["STATISTICS_STDDEV"]) < 1e-4, f"{rn} SD_samp vs aux.xml")

    # Bit-for-bit check: Cth_0_5deg.tif vs Cth_10arc-min.tif[3r+1, 3c+1]
    a05 = tifffile.imread(os.path.join(data_dir, "Cth_0_5deg.tif"))
    a10 = tifffile.imread(os.path.join(data_dir, "Cth_10arc-min.tif"))
    print(f"  Shapes: 0.5deg={a05.shape} {a05.dtype}, 10arc-min={a10.shape} {a10.dtype}")
    sub = a10[1::3, 1::3]
    verify_exact(sub.shape == a05.shape, "subsampled shape mismatch")
    matches = int((a05 == sub).sum())
    total_px = int(a05.size)
    valid_px = int((a05 != -32768).sum())
    nodata_px = int((a05 == -32768).sum())
    print(f"  Exact match Cth_0_5deg[r,c] == Cth_10arc-min[3r+1,3c+1]: {matches:,}/{total_px:,} ({100*matches/total_px:.6f}%) valid={valid_px:,} nodata={nodata_px:,}")
    verify_exact(matches == total_px, "not 100% bit-for-bit identical")

    # Spot-check Izana (Eu-126) and Fiskabygd (Eu-370)
    def sample_ll(arr, tfw_path, lat, lon):
        tfw = [float(x) for x in open(tfw_path).read().split()]
        dx, _, _, dy, ulx, uly = tfw
        # TFW gives center of upper-left pixel
        col = int(math.floor((lon - (ulx - dx / 2.0)) / dx))
        row = int(math.floor((lat - (uly - dy / 2.0)) / dy))
        return int(arr[row, col]), row, col

    for name, lat, lon in (("Izana Eu-126", 28.309, -16.499), ("Fiskabygd Eu-370", 62.103, 5.582)):
        v10 = sample_ll(a10, os.path.join(data_dir, "Cth_10arc-min.tfw"), lat, lon)
        v05 = sample_ll(a05, os.path.join(data_dir, "Cth_0_5deg.tfw"), lat, lon)
        print(f"  Station {name}: 10arc-min={v10[0]}, 0.5deg={v05[0]}")

    # Check 0.5 deg cells that are NoData (-32768) or 0 despite valid 10arc-min 3x3 neighbors
    nd_with_land = 0
    z_with_pos = 0
    for r in range(a05.shape[0]):
        for c in range(a05.shape[1]):
            blk = a10[3 * r : 3 * r + 3, 3 * c : 3 * c + 3]
            if a05[r, c] == -32768 and (blk != -32768).any():
                nd_with_land += 1
            elif a05[r, c] == 0 and (blk > 0).any():
                z_with_pos += 1
    print(f"  0.5deg NoData cells with valid 10arc-min land: {nd_with_land:,}; 0.5deg VALUE=0 cells with positive 10arc-min land: {z_with_pos:,}")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default="", help="Directory containing extracted PANGAEA files")
    args = ap.parse_args()
    check_equations_and_tables()
    if args.data_dir and os.path.isdir(args.data_dir):
        check_pangaea_archive(args.data_dir)
    print("\nALL INDEPENDENT CHECKS PASSED.")


if __name__ == "__main__":
    main()
