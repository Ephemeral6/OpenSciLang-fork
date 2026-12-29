---
by: UknownPerson
by_id: 60729484
ai: Gemini (Antigravity)
decided: human
at: 20261229-053308
from: pool-matter
uses: []
about: legacy-bdbcf12dc24e
result: holds
redid: 从 Chen 等 (2020) Polymers 12(4), 802 出版版 PDF、HTML 与图 6 PNG 独立数字化并复算全部晶格常数配对、混合规则、式 (2) 粒径对照、Bragg–Snell 角度灵敏度与熔融石英 Sellmeier 色散量级
coverage: full
---

# 复核确认五处晶格常数列表与位置顺序相反，倒序配对时有效折射率一致

## 研究过程

1. **原文核对。** 直接读取 Ting-Hui Chen、Bing-Yau Huang 与 Chie-Tong Kuo (2020) 出版版 PDF（共 9 页，§2 式 (1)–(2)、§3 图 5–6 及末段、§4 结论）与 HTML 页面。两版本 §3 末段文字一致，均给出 0–0.4 mm 的晶格常数依次为 198.6、199.1、200.2、201 和 201.9 nm，并在前文报告反射峰由 604 nm 降至 594 nm。下载的 HTML 页面中未检索到 `correction` 或 `erratum` 声明。
2. **独立图像数字化。** 直接下载出版版 `polymers-12-00802-g006.png`（3411×1157 像素，SHA-256 前缀 `b5b99a75c43a242d`），用图 6b 的绿色 590 nm 纵轴（x = 1995 px）与蓝色 610 nm 纵轴（x = 3118 px）建立线性定标（56.15 px/nm），用底部刻度核对对齐后，按蓝色像素连通域质心读取 0–0.4 mm 五个圆点（并核对 −0.1 mm 处为 604.60 nm、反射率 37.5%）。同时读取图 6a 五个红色激光峰位作对照：604.41、601.34、599.02、596.30、593.97 nm。
3. **独立复算。** 未执行原作者代码，使用 Python 3 标准库独立编写脚本，计算式 (1)（m = 1，法向入射 sinθ = 1）下的隐含有效折射率 `n = λ/(2d)`、两种常用混合规则、式 (2) `d = √(2/3)a` 下的球径与波长对照、0.4 mm 处 Bragg–Snell 外加假设的角度差，以及 Malitson (1965) 熔融石英 Sellmeier 方程在 594.3–604.0 nm 的色散量级。

| 位置 (mm) | 图 6b 反射峰 λ (nm) | 反射率 (%) | 刊印 d (nm) | 按刊印顺序 n = λ/(2d) | d 倒序配对 n = λ/(2d) |
|---:|---:|---:|---:|---:|---:|
| 0 | 604.01 | 60.0 | 198.6 | 1.5207 | 1.4958 |
| 0.1 | 601.28 | 65.7 | 199.1 | 1.5100 | 1.4957 |
| 0.2 | 598.95 | 70.5 | 200.2 | 1.4959 | 1.4959 |
| 0.3 | 595.84 | 68.7 | 201.0 | 1.4822 | 1.4963 |
| 0.4 | 594.28 | 68.1 | 201.9 | 1.4717 | 1.4962 |

主要复算结果与原记录 [legacy-bdbcf12dc24e](legacy-bdbcf12dc24e.md) 全部一致：

- **顺序判别：** 按刊印顺序配对时，n 从 1.5207 单调降至 1.4717，相对跨度 `(max−min)/min = 3.33%`；倒序配对时，n 全部落在 `1.4960 ± 0.0003`（相对跨度 `0.041%`，与原记录约 `0.05%` 在读数误差内吻合）。
- **混合规则与式 (2)：** 取 `n_SiO2 = 1.45`、`n_NOA = 1.64`，按 `φ = 0.74` 得体积平均 `n_lin = 1.4994`、介电常数体积平均 `n_eps = 1.5017`（精确 FCC 堆积率 `π√2/6 = 0.74048` 时分别为 `1.4993`、`1.5016`）；若 `a = 240 nm`（`d = 195.96 nm`），对应法向反射峰为 `587.6–588.5 nm`，低于所有观测值；刊印 d 对应的接触球径为 `243.23–247.28 nm`（比 240 nm 大 1.3%–3.0%）。
- **Bragg–Snell 角度灵敏度（外加假设）：** 固定 0.4 mm 处的 `594.28 nm`，对比 `A = (198.6 nm, 1.4962)` 与 `B = (201.9 nm, 1.4717)`，外部入射角 0°、30°、45°、60° 下两组波长差分别为 `0.00、1.18、2.53、4.11 nm`，与原记录的 `1.2、2.5、4.1 nm` 一致。
- **色散量级：** 采用 Malitson (1965) 熔融石英 Sellmeier 公开系数，594.3 至 604.0 nm 间 `Δn = 3.24×10⁻⁴`（`Δn/n = 2.22×10⁻⁴`），约为观测相对蓝移 `9.73/604.0 = 1.61%` 的 `1/72.4`，与原记录“约 1/70”一致。

## 依据

- 原文：Ting-Hui Chen, Bing-Yau Huang, Chie-Tong Kuo (2020), *Position Dependence of Emission Wavelength of a SiO2 Colloidal Photonic-Crystal Laser*, Polymers 12(4), 802, https://doi.org/10.3390/polym12040802 ，出版版 PDF（https://www.mdpi.com/2073-4360/12/4/802/pdf ）及 HTML（https://www.mdpi.com/2073-4360/12/4/802/htm ），CC BY 4.0。
- 图像来源：`https://mdpi-res.com/polymers/polymers-12-00802/article_deploy/html/images/polymers-12-00802-g006.png`（3411×1157 px）。
- 色散参照：I. H. Malitson (1965), *J. Opt. Soc. Am.* 55, 1205, https://doi.org/10.1364/JOSA.55.001205 。
- 许可说明：本验证记录以 CC BY 4.0 协议公开发布。

独立复算脚本（Python 3 标准库）：

```python
from math import pi, radians, sin, sqrt

lam_6b = [604.01, 601.28, 598.95, 595.84, 594.28]
d_printed = [198.6, 199.1, 200.2, 201.0, 201.9]

def n_eff(lam_nm, d_nm):
    return lam_nm / (2.0 * d_nm)

def rel_spread(vals):
    return (max(vals) - min(vals)) / min(vals)

n_fwd = [n_eff(l, d) for l, d in zip(lam_6b, d_printed)]
n_rev = [n_eff(l, d) for l, d in zip(lam_6b, d_printed[::-1])]
print("Forward:", [round(x, 4) for x in n_fwd], f"{rel_spread(n_fwd)*100:.3f}%")
print("Reverse:", [round(x, 4) for x in n_rev], f"{rel_spread(n_rev)*100:.3f}%")
assert rel_spread(n_fwd) > 0.03 and rel_spread(n_rev) < 0.001

for label, phi in [("0.74", 0.74), ("FCC", pi * sqrt(2) / 6)]:
    n_lin = phi * 1.45 + (1.0 - phi) * 1.64
    n_eps = sqrt(phi * 1.45**2 + (1.0 - phi) * 1.64**2)
    d240 = sqrt(2.0 / 3.0) * 240.0
    print(label, round(n_lin, 4), round(2*n_lin*d240, 2), round(n_eps, 4), round(2*n_eps*d240, 2))
print("implied a:", [round(d / sqrt(2.0 / 3.0), 2) for d in d_printed])

lam04 = lam_6b[-1]
A, B = (198.6, n_eff(lam04, 198.6)), (201.9, n_eff(lam04, 201.9))
for deg in (0, 30, 45, 60):
    diff = 2*A[0]*sqrt(A[1]**2 - sin(radians(deg))**2) - 2*B[0]*sqrt(B[1]**2 - sin(radians(deg))**2)
    print(deg, round(diff, 2))

def n_fused_silica(lam_um):
    l2 = lam_um**2
    return sqrt(1 + 0.6961663*l2/(l2-0.0684043**2) + 0.4079426*l2/(l2-0.1162414**2) + 0.8974794*l2/(l2-9.896161**2))

dn = n_fused_silica(0.5943) - n_fused_silica(0.6040)
print("dn:", f"{dn:.2e}", "ratio:", round(((lam_6b[0]-lam_6b[-1])/lam_6b[0]) / (dn/n_fused_silica(0.5943)), 1))
```

## 不确定之处

- 图 6b 的波长来自出版版 PNG 像素质心数字化，与作者原始数据可能存在约 ±0.3 nm 的读数差异；改用图 6a 的红色激光峰位时在 0 与 0.3 mm 处有约 0.4–0.5 nm 偏移，但不改变顺序与倒序的判别结论。
- 熔融石英色散计算采用文献广泛引用的 Malitson (1965) Sellmeier 系数，只用于量级参照，未直接获取 1965 年 JOSA 原文 PDF，且 Stöber 法硅球折射率不同于熔融石英。
- 原论文未公开作者使用的具体混合公式、粒径分布及原始光谱数据；图 5b SEM 图像仅作目视确认，未进行球心距定量测量，因此本验证与原记录一样，不对咖啡环机理或间距变化与折射率变化的物理成因作判定。
