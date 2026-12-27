"""原记录关于 Berkeley 的两项附带陈述的复核（本复核自写）。

用法：python -I berkeley_side.py result.json berkeley.nc Land_and_Ocean_summary.txt
1) 格点文件的面积覆盖率（cos 纬度加权，有值格点所占比例），1850 年与 2024 年的 12 个月平均。
2) 按格点、两半球平均算出的 Berkeley 年均与其发布的全球年均（两种海冰处理）之差：1850-1900 基准与 2015-2024。
"""
import json
import sys

import numpy as np
import netCDF4

res = json.load(open(sys.argv[1], encoding="utf-8"))
d = netCDF4.Dataset(sys.argv[2])
lat = np.asarray(d.variables["latitude"][:], float)
w = np.cos(np.deg2rad(lat))[:, None] * np.ones((1, 360))
v = d.variables["temperature"]
for y in (1850, 1900, 2024):
    i0 = (y - 1850) * 12
    x = np.ma.filled(np.ma.masked_invalid(np.ma.asarray(v[i0:i0 + 12], dtype=float)), np.nan)
    cov = [(np.isfinite(x[m]) * w).sum() / w.sum() for m in range(12)]
    print(f"{y} 年面积覆盖率（12 个月平均）：{np.mean(cov):.3f}")

pub = {}
for line in open(sys.argv[3], encoding="latin-1"):
    if line.startswith("%") or not line.strip():
        continue
    p = line.split()
    pub[int(p[0])] = (float(p[1]), float(p[5]))
grid = np.array(res["annual"]["main/Berkeley"], float)
yrs = np.arange(1850, 2025)
for j, name in enumerate(["海冰上用气温", "海冰下用水温"]):
    s = np.array([pub[y][j] for y in yrs])
    gb, sb = grid[:51].mean(), s[:51].mean()
    print(f"[{name}] 1951-1980 基准下 1850-1900 平均：格点 {gb:.4f} 发布 {sb:.4f} 差 {gb - sb:+.4f}")
    g10, s10 = grid[165:175].mean(), s[165:175].mean()
    print(f"[{name}] 2015-2024 平均（未换基准）：格点 {g10:.4f} 发布 {s10:.4f} 差 {g10 - s10:+.4f}")
    print(f"[{name}] 换到 1850-1900 后 2015-2024：格点 {g10 - gb:.4f} 发布 {s10 - sb:.4f}；2024：格点 {grid[174] - gb:.4f} 发布 {s[174] - sb:.4f}")
