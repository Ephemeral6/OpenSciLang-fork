"""对照与比较（本复核自写）。

用法：python -I controls.py result.json 数据目录
数据目录需有：hadcrut_global_annual.csv（Met Office 全球年均）、kadow_gm.nc（Kadow 等全球年均，Zenodo 15622091）、
ci_annual_averages.csv 与 ci_decadal_averages.csv（ClimateIndicator/data 标签 v2025.06.11）。
另外核对原记录表格中的数值（手工照录，见 ORIGINAL）。
"""
import csv
import json
import sys

import numpy as np
import netCDF4

YEARS = np.arange(1850, 2025)
DS = ["HadCRUT5", "Berkeley", "NOAAv6", "Kadow2025"]

# 原记录（20261226-140047-gavinnull-5ff9）“重算结果”表，照录，°C，4 位小数
ORIGINAL = {
    "HadCRUT5": [1.2589, 0.9491, 1.1040, 1.1157, 1.2894, 1.4568, 1.5373],
    "Berkeley": [1.2618, 0.9441, 1.1030, 1.1129, 1.2922, 1.4569, 1.5407],
    "NOAAv6": [1.1689, 0.8306, 0.9997, 1.0137, 1.1970, 1.3585, 1.4560],
    "Kadow2025": [1.2886, 0.9901, 1.1393, 1.1475, 1.3228, 1.4831, 1.5627],
    "mean4": [1.2445, 0.9285, 1.0865, 1.0974, 1.2754, 1.4388, 1.5242],
}
KEYS = ["2015-2024", "2005-2014", "2005-2024", "2011-2020", "2016", "2023", "2024"]
# 论文数字（ESSD 17, 2641, 2025：摘要、7.1、7.2 节、表 5）
PAPER = {"2015-2024": 1.24, "2005-2024": 1.09, "2023": 1.44, "2024": 1.52}


def r2(x):
    # 四舍五入到 0.01（加极小量避免二进制表示造成的 .xx5 误差；本例无恰在边界的值）
    return round(x + 1e-12, 2)


def main():
    res = json.load(open(sys.argv[1], encoding="utf-8"))
    ddir = sys.argv[2]
    st = res["stats"]["main"]

    print("## 1. 对原记录表格（判据 2：每项 |差| ≤ 0.0006）")
    worst = 0.0
    for ds in DS + ["mean4"]:
        diffs = [st[ds][k] - o for k, o in zip(KEYS, ORIGINAL[ds])]
        worst = max(worst, max(abs(d) for d in diffs))
        print(f"  {ds:10s} max|差|={max(abs(d) for d in diffs):.5f}")
    print(f"  全部 35 项最大 |差| = {worst:.5f} -> {'一致' if worst <= 0.0006 else '不一致'}")
    for neg in ["neg_noaa_2015_2024_plus0.02", "neg_noaa_const_plus0.02", "neg_base1961_1990", "unweighted", "global_nohemi"]:
        s = res["stats"][neg]
        w = max(abs(s[ds][k] - o) for ds in DS + ["mean4"] for k, o in zip(KEYS, ORIGINAL[ds]))
        print(f"  [变体 {neg}] 对原记录最大 |差| = {w:.5f} -> {'检出' if w > 0.0006 else '未检出'}")

    print("## 2. 对论文（判据 1）")
    for name in ["main", "main_daysw", "area", "global_nohemi", "unweighted", "neg_base1961_1990",
                 "neg_noaa_const_plus0.02", "neg_noaa_2015_2024_plus0.02"]:
        m = res["stats"][name]["mean4"]
        ok = {k: r2(m[k]) == v for k, v in PAPER.items()}
        rng = sorted(res["stats"][name][ds]["2024"] for ds in DS)
        ok["range2024"] = (r2(rng[0]), r2(rng[-1])) == (1.46, 1.56)
        d_dec = m["2015-2024"] - m["2005-2014"]
        d_dec_r = r2(m["2015-2024"]) - r2(m["2005-2014"])
        d_14 = m["2015-2024"] - m["2011-2020"]
        d_14_r = r2(m["2015-2024"]) - r2(m["2011-2020"])
        d_16 = m["2023"] - m["2016"]
        d_16_r = r2(m["2023"]) - r2(m["2016"])
        print(f"  [{name}] " + " ".join(f"{k}={'相符' if v else '不符'}" for k, v in ok.items()))
        print(f"     2015-2024={m['2015-2024']:.5f} 2005-2024={m['2005-2024']:.5f} 2011-2020={m['2011-2020']:.5f} "
              f"2023={m['2023']:.5f} 2024={m['2024']:.5f} 2024范围={rng[0]:.4f}..{rng[-1]:.4f}")
        print(f"     十年差 全精度={d_dec:.5f}->{r2(d_dec):.2f} 先舍入={d_dec_r:.2f} (论文 0.31)")
        print(f"     减2011-2020 全精度={d_14:.5f}->{r2(d_14):.2f} 先舍入={d_14_r:.2f} (论文 0.14)")
        print(f"     2023-2016 全精度={d_16:.5f}->{r2(d_16):.2f} 先舍入={d_16_r:.2f} (论文 0.16)")

    print("## 3. 正对照：HadCRUT5 与 Met Office 全球年均（未换基准，1961-1990 距平）")
    mo = {}
    with open(f"{ddir}/hadcrut_global_annual.csv", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            mo[int(row["Time"])] = float(row["Anomaly (deg C)"])
    had = np.array(res["annual"]["main/HadCRUT5"], dtype=float)
    d = np.array([had[i] - mo[y] for i, y in enumerate(YEARS)])
    print(f"  {len(d)} 年，最大 |差| = {np.abs(d).max():.2e}（res 中年值保留 6 位小数）-> {'通过' if np.abs(d).max() <= 0.001 else '未通过'}")

    print("## 3b. 参考：Kadow 等发布的全球年均（方法未必相同，只报告）")
    k = netCDF4.Dataset(f"{ddir}/kadow_gm.nc")
    kg = np.asarray(k.variables["tas_mean"][:], dtype=float).ravel()
    kad = np.array(res["annual"]["main/Kadow2025"], dtype=float)
    dk = kad - kg
    print(f"  {len(dk)} 年，差的范围 {dk.min():.4f} .. {dk.max():.4f}，均值 {dk.mean():.4f}")
    kb = kg - kg[:51].mean()
    print(f"  按发布值换基准 1850-1900：2015-2024={kb[165:175].mean():.4f} 2024={kb[174]:.4f}"
          f"（本程序 {st['Kadow2025']['2015-2024']:.4f}, {st['Kadow2025']['2024']:.4f}）")

    print("## 4. 与作者公开序列比较（ClimateIndicator/data v2025.06.11）")
    ci = {}
    with open(f"{ddir}/ci_annual_averages.csv", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            ci[int(float(row["timebound_lower"]))] = float(row["GMST"])
    m4 = np.mean([np.array(res["annual"][f"main/{ds}"], float) - np.mean(np.array(res["annual"][f"main/{ds}"], float)[:51]) for ds in DS], axis=0)
    dc = np.array([m4[i] - ci[y] for i, y in enumerate(YEARS)])
    print(f"  175 年：最大 |差| {np.abs(dc).max():.4f}（{YEARS[np.abs(dc).argmax()]} 年），均值 {dc.mean():.5f}，均方根 {np.sqrt((dc**2).mean()):.4f}")
    for a, b in [(2015, 2024), (2005, 2014), (2011, 2020), (2005, 2024)]:
        sel = (YEARS >= a) & (YEARS <= b)
        civ = np.mean([ci[y] for y in range(a, b + 1)])
        print(f"  {a}-{b}: 本程序 {m4[sel].mean():.4f}  作者年值平均 {civ:.4f}  差 {m4[sel].mean() - civ:+.4f}")
    for y in [2016, 2023, 2024]:
        print(f"  {y}: 本程序 {m4[y - 1850]:.4f} 作者 {ci[y]:.3f}")
    # 近期各年的差，查看 2005-2014 的差来自哪些年
    print("  2005-2024 逐年差（本程序 − 作者）：" + " ".join(f"{y}:{m4[y-1850]-ci[y]:+.4f}" for y in range(2005, 2025)))
    print("  1850-1900 基准期内逐年差的均值：%.5f（作者序列的基准期平均 %.5f）" % (dc[:51].mean(), np.mean([ci[y] for y in range(1850, 1901)])))
    dec = {}
    with open(f"{ddir}/ci_decadal_averages.csv", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            dec[(int(float(row["timebound_lower"])), int(float(row["timebound_upper"])))] = float(row["GMST"])
    for key in [(2015, 2025), (2005, 2015), (2011, 2021), (2014, 2024)]:
        if key in dec:
            print(f"  作者十年平均 {key[0]}-{key[1]-1}: {dec[key]}")


if __name__ == "__main__":
    main()
