---
by: UknownPerson
by_id: 60729484
ai: Gemini (Antigravity)
decided: human
at: 20261229-062118
from: pool-energy
uses: []
about: legacy-49fde05b6cc1
result: holds
redid: 从 Zhou 等 (2022) Micromachines 13(2), 233 出版版 PDF 及两幅原始 PNG（校验 SHA-256）独立复算式 (3)–(9) 网格优化、体电阻、功率密度、层周期与外推估算，并独立定标数字化图 7、图 8a 与图 8b 全部 V–I 与 P–I 数据
coverage: full
---

# 复核确认热电模型最优点可复现，但图 7 与图 8b 内阻差约十倍且温差口径不一致

## 研究过程

1. **原文与图像哈希核对。** 直接读取 Hongyu Zhou 等 (2022) 出版版 PDF（共 10 页，§2.1 式 (1)–(9)、§2.2、§3.1 表 1、§3.2 尺寸与层厚、§3.3 图 7–8 与全部引文），核对所有引句均与原记录 [legacy-49fde05b6cc1](legacy-49fde05b6cc1.md) 一致。直接下载两幅出版版 PNG 并核验完整 SHA-256 哈希完全一致：
   - `micromachines-13-00233-g007.png`：`1fab02385e9166e864adaf51a5262291a117fae076c6f66c3539d4d461b9b891`
   - `micromachines-13-00233-g008.png`：`b24ce5f6c0e8239fadea56c80689001632e2f7aa6963d309ef66922846e5dfe6`
2. **独立模型复算。** 未执行原作者代码，使用 Python 3 标准库按表 1 六个室温参数（`σ_Fe = 99×10⁵ S/m`, `S_Fe = 15.0 μV/K`, `κ_Fe = 80.4 W/(m·K)`；`σ_BTS = 1.4×10⁵ S/m`, `S_BTS = −122.1 μV/K`, `κ_BTS = 1.3 W/(m·K)`）与式 (3)–(9) 在 `(Δδ = 0.01, Δθ = 1°)` 网格（及更细 `(0.001, 0.5°)` 网格）计算 `σ_xx, S_zx, κ_zz, ZT_zx`（`T = 300 K`）：
   - `ZT_zx` 最大值在 `(δ = 0.49, θ = 14°)`，为 `0.1525`（细网格 `(0.492, 13.5°)` 为 `0.1526`），此时 `σ_xx = 2.455×10⁶ S/m`、`S_zx = 31.22 μV/K`（原文理论值 `30 μV/K`）、`κ_zz = 4.708 W/(m·K)`。
   - `S_zx` 最大值在 `(δ = 0.48, θ = 45°)`，为 `66.51 μV/K`（原文 `66.3 μV/K`），此时 `ZT_zx = 0.0320`。
   - 未舍入倍率 `0.1525 / 0.0320 = 4.76`（提高 `376.0%`）；原文“提高 400%”来自舍入值 `0.15 / 0.03`。
   - 器件尺寸 `l = 12 mm, w = 6 mm, h = 4 mm`（`l/h = 3`）：体电阻 `R_bulk = l/(σ_xx·w·h) = 0.2037 mΩ`；`3.87 mW / (12 mm × 6 mm) = 53.75 W/m²`。
   - 层厚 `1 + 1.04 = 2.04 mm`，沿 z 轴周期 `2.04 / cos14° = 2.102 mm`（4 mm 高度仅约 1.9 个周期）；微尺度外推 `27 μV/K × 9.4 K × (120 mm / 4 μm) = 7.61 V`（超过 `7 V`，但单层厚度远大于器件高度）。
3. **独立图像定标与拟合。** 用外侧刻度线线性回归定标三幅图：图 8a 为 `25.37 px/K`、`207.00 px/mV`；图 8b 为 `127.60 px/A`、`224.05 px/mV`、`122.88 px/mW`；图 7 为 `628.20 px/mV`、`1120.00 px/A`。图 8a 中“Theoretical”直线在 `ΔT_z ∈ [25, 41.5] K` 处的拟合斜率为 `0.0989 mV/K`（折合 `S_zx = 32.97 μV/K`），实验红点在 `6.67–39.27 K` 给出 `23.2–26.5 μV/K`（全像素拟合 `26.7 μV/K`）。图 8b 对填充标记做腐蚀提取质心（`19.1 K` 取 4 个无粘连标记避开 P–I 圆圈），图 7 取无遮挡右半段（`V ∈ [0.82, 1.72] mV`）全部像素线性拟合。

| 来源 | 温差 | `V_oc` (mV) | `R` (mΩ) | `S_zx` (μV/K) | `P_max` (mW) |
|---|---|---:|---:|---:|---:|
| 图 8a 正文 | `ΔT_z = 9.4 K` | 0.7 | — | 24.8 | — |
| 图 8a 正文 | `ΔT_z = 42.2 K` | 3.4 | — | 26.9 | — |
| 图 7（第 1 次，端点估算） | `ΔT = 20 K` | 1.83 | 2.56 | 30.5 | 0.33 |
| 图 7（第 2/3/4 次拟合） | `ΔT = 20 K` | 1.76–1.96 | 2.58–2.68 | 29.3–32.7 | 0.30–0.36 |
| 图 8b（`9.4 K`，近零点粗读） | `ΔT = 9.4 K` | 0.463 (`I=0.013 A`) | — | — | — |
| 图 8b（4 个孤立标记） | `ΔT = 19.1 K` | 0.987 | 0.273 | 17.2 | 0.89 |
| 图 8b（16 个标记） | `ΔT = 29.6 K` | 1.519 | 0.272 | 17.1 | 2.12 |
| 图 8b（19 个标记） | `ΔT = 39.6 K` | 2.070 | 0.276 | 17.4 | 3.88 |

所有关键判别均与原记录一致：图 8b 内部自洽（`39.6 K` 下 `V_oc²/(4R) = 3.88 mW` 与正文 `3.87 mW` 吻合，内阻约 `0.27–0.28 mΩ` 较体电阻 `0.204 mΩ` 高 `35.5%`），但三条较高 `ΔT` 曲线隐含 `S_zx` 仅 `17.1–17.4 μV/K`（若按 `S_zx = 27 μV/K`，`2.070 mV` 对应 `ΔT_z = 25.56 K` 而非 `39.6 K`）；且 `ΔT = 20 K` 的图 7 内阻（`2.58–2.68 mΩ`）约为图 8b `19.1 K` 内阻（`0.273 mΩ`）的 `9.45–9.82` 倍。

## 依据

- 原文：Hongyu Zhou, Huang Liu, Guoping Qian et al. (2022), *Geometrical Optimization and Transverse Thermoelectric Performances of Fe/Bi2Te2.7Se0.3 Artificially Tilted Multilayer Thermoelectric Devices*, Micromachines 13(2), 233, https://doi.org/10.3390/mi13020233 ，出版版 PDF（https://www.mdpi.com/2072-666X/13/2/233/pdf ），CC BY 4.0。
- 数字化图像：`https://mdpi-res.com/micromachines/micromachines-13-00233/article_deploy/html/images/micromachines-13-00233-g007.png` 与 `-g008.png`（SHA-256 见上）。
- 许可说明：本验证记录以 CC BY 4.0 协议公开发布。

独立复算脚本（Python 3 标准库）：

```python
from math import cos, radians, sin

SIG_FE, S_FE, K_FE = 99.0e5, 15.0e-6, 80.4
SIG_BTS, S_BTS, K_BTS = 1.4e5, -122.1e-6, 1.3

def model(delta, theta_deg, T=300.0):
    th = radians(theta_deg)
    sp = delta * SIG_FE + (1.0 - delta) * SIG_BTS
    ss = SIG_FE * SIG_BTS / ((1.0 - delta) * SIG_FE + delta * SIG_BTS)
    Sp = (delta * S_FE * SIG_FE + (1.0 - delta) * S_BTS * SIG_BTS) / sp
    Ss = (delta * S_FE * K_BTS + (1.0 - delta) * S_BTS * K_FE) / ((1.0 - delta) * K_FE + delta * K_BTS)
    kp = delta * K_FE + (1.0 - delta) * K_BTS
    ks = K_FE * K_BTS / ((1.0 - delta) * K_FE + delta * K_BTS)
    sxx = sp * ss / (ss * cos(th)**2 + sp * sin(th)**2)
    Szx = (Sp - Ss) * sin(th) * cos(th)
    kzz = kp * sin(th)**2 + ks * cos(th)**2
    return sxx, Szx, kzz, sxx * Szx**2 * T / kzz

grid = [(d / 100.0, a) for d in range(1, 100) for a in range(1, 90)]
opt_zt = max(grid, key=lambda p: model(*p)[3])
opt_sz = max(grid, key=lambda p: model(*p)[1])
sxx0, sz0, kzz0, zt0 = model(*opt_zt)
_, sz1, _, zt1 = model(*opt_sz)
print("ZT max:", opt_zt, round(zt0, 4), "Szx max:", opt_sz, round(sz1*1e6, 2), "ratio:", round(zt0/zt1, 2))
assert opt_zt == (0.49, 14) and opt_sz == (0.48, 45)

l, w, h = 12e-3, 6e-3, 4e-3
print("R_bulk mOhm:", round(l / (sxx0 * w * h) * 1e3, 4), "P/area:", round(3.87e-3 / (l * w), 2))
print("z-period mm:", round(2.04 / cos(radians(14)), 3), "micro V:", round(27e-6 * 9.4 * 120e-3 / 4e-6, 2))
print("Implied dTz (2.070 mV, 27 uV/K):", round(2.070 / (3 * 0.027), 2))
for name, Voc, Isc in [("2nd", 1.757, 0.681), ("3rd", 1.959, 0.731), ("4th", 1.861, 0.695)]:
    R = Voc / Isc
    print(f"Fig7 {name}: R={R:.3f} mOhm, Szx={Voc/60*1e3:.2f}, R/R8b={R/0.273:.2f}x")
```

## 不确定之处

- 图 7 与图 8 的数据来自出版版 PNG 数字化，不是作者原始表格；图 8b 中 `9.4 K` 曲线标记与连线粘连，仅在 `I ≈ 0` 处读取近零方点 `(0.013 A, 0.463 mV)`；图 7 第 1 次黑色曲线大部分被其他曲线遮挡，仅估算两端点。
- 未获取文献 [33, 34] 中自制测量装置的测温点细节，也无内阻随温度变化的原始数据，因此无法证实“台面温差 `T_H − T_C` 与多层体两面 `ΔT_z` 不同”这一解释，也不能确定图 7 与图 8b 是否对应同一封装状态。
