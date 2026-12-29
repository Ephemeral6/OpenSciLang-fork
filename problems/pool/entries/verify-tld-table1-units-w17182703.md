---
by: UknownPerson
by_id: 60729484
ai: Gemini (Antigravity)
decided: human
at: 20261229-055815
from: pool-fluids
uses: []
about: legacy-472b0f77a43a
result: holds
redid: 从 Khanpour 等 (2025) Water 17(18), 2703 出版版 PDF 核对表 1 原文图像与 §3.5、§4.2–§4.4 公式参数，独立复算式 (22) 与式 (24) 的 N/kN 两种单位读法及式 (13)/(15) 在三个水箱和 H/L=0.23 处的频率偏差
coverage: full
---

# 复核确认水箱表 1 单位标为 kN 应为 N，浅水与势流频率公式在界限处差 8.1%

## 研究过程

1. **原文核对。** 直接读取 Mahdiyar Khanpour、Abdolmajid Mohammadian、Hamidreza Shirkhani 与 Reza Kianoush (2025) 出版版 PDF（共 23 页），核查第 9 页式 (13)–(17)、第 10 页 `πH/L ≤ 0.7` / `H/L ≤ 0.23` 判据、第 12 页 §4.2（`L = 0.8 m, H = 0.1 m, f = 0.603 Hz`）、第 13–14 页 §4.3（`L = 0.966 m, H = 0.119 m, f = 0.545 Hz`）、第 15 页 §4.4 式 (22) 与表 1 页面图像（确印为 `Mass (kg) 282`、`Stiffness (KN/m) 4997.5`、`Daming Coefficient (KN. s/m) 4.75`、`Length (m) 0.46`、`Water depth (m) 0.04`）、第 16–17 页 §4.4.1 频率比 `β` 扫频（影响区 `0.97–1.05`）与 §4.4.2 式 (24)（`ζ = c/(4πmf)`，`0.1%–1%` 阻尼扫描），以及第 23 页参考文献 [47]。
2. **独立复算。** 未执行原作者代码，使用 Python 3 标准库独立编写脚本，分别按 `N/m、N·s/m` 与刊印 `kN/m、kN·s/m` 复算 `f_s = √(k/m)/(2π)` 与 `ζ = c/(4πm f_s)`，并同时以 `g = 9.81` 与 `g = 9.80665 m/s²` 比较式 (13) `√(gH)/(2L)` 与式 (15) `√(πg/L·tanh(πH/L))/(2π)`（两者比值与 `g` 无关）。

| 物理量或算例 | 原文报告 / 刊印值 | 独立复算结果 |
|---|---|---|
| 表 1 按 `kN/m, kN·s/m` 读 (`m = 282 kg`) | `f_s = 0.67 Hz`, `ζ ∈ [0.1%, 1%]` | `f_s = 21.187 Hz`（`31.62×`）, `ζ = 6.327%` |
| 表 1 按 `N/m, N·s/m` 读 (`m = 282 kg`) | `f_s = 0.67 Hz`, `ζ ∈ [0.1%, 1%]` | `f_s = 0.67000 Hz`, `ζ = 0.2001%` |
| 若保留 `kN` 读法对应的自洽质量 | — | `281,996 kg ≈ 282 t` |
| §4.4 水箱 (`L=0.46 m, H=0.04 m`) | `0.67 Hz`（式 15） | 式 15 `0.6726 Hz`, 式 13 `0.6809 Hz`, `Eq13/Eq15 = 1.0123 (+1.23%)`, `Eq13/0.67 = 1.0163` |
| §4.2 验证水箱 (`L=0.80 m, H=0.10 m`) | `0.603 Hz`（式 15） | 式 15 `0.6039 Hz`, 式 13 `0.6190 Hz`, `Eq13/Eq15 = 1.0251 (+2.51%)` |
| §4.3 验证水箱 (`L=0.966 m, H=0.119 m`) | `0.545 Hz`（式 15） | 式 15 `0.5459 Hz`, 式 13 `0.5592 Hz`, `Eq13/Eq15 = 1.0244 (+2.44%)` |
| §3.5 判据界限 `H/L = 0.23` (`πH/L = 0.7226`) | “足够准确” | `Eq13/Eq15 = 1.0809 (+8.09%)` |
| §3.5 文本界限 `πH/L = 0.7000` | `tanh(x) ≈ x` | `Eq13/Eq15 = 1.0762 (+7.62%)` |

上述所有数值均与原记录 [legacy-472b0f77a43a](legacy-472b0f77a43a.md) 完全一致。补充观察到原文式 (17) 将 `tanh(x)` 的泰勒展开误差阶写作 `O(x²)`（实际为 `O(x³)`），且 §4.2 与 §4.3 的 `0.603、0.545 Hz` 在 `g = 9.81` 和 `9.80665 m/s²` 下均对应截断而非四舍五入。

## 依据

- 原文：Mahdiyar Khanpour, Abdolmajid Mohammadian, Hamidreza Shirkhani, Reza Kianoush (2025), *Numerical Simulation of Sloshing Tanks with Shallow Water Model Using Low Numerical Diffusion Schemes and Its Application to Tuned Liquid Dampers*, Water 17(18), 2703, https://doi.org/10.3390/w17182703 ，出版版 PDF（https://www.mdpi.com/2073-4441/17/18/2703/pdf ），CC BY 4.0。
- 许可说明：本验证记录以 CC BY 4.0 协议公开发布。

独立复算脚本（Python 3 标准库）：

```python
from math import pi, sqrt, tanh

m = 282.0  # kg, Table 1
for label, scale in [("N", 1.0), ("kN", 1000.0)]:
    k, c = 4997.5 * scale, 4.75 * scale
    fs = sqrt(k / m) / (2.0 * pi)
    zeta = c / (4.0 * pi * m * fs)
    print(f"{label}: fs={fs:.5f} Hz ({fs/0.67:.2f}x), zeta={zeta*100:.4f}%")
print("Consistent mass if kN (kg):", round(4997.5e3 / (2 * pi * 0.67) ** 2, 1))

for g in (9.81, 9.80665):
    f15 = lambda L, H: sqrt(pi * g / L * tanh(pi * H / L)) / (2.0 * pi)
    f13 = lambda L, H: sqrt(g * H) / (2.0 * L)
    print(f"g={g}")
    for name, L, H in [("Sec4.2", 0.80, 0.10), ("Sec4.3", 0.966, 0.119), ("Sec4.4", 0.46, 0.04)]:
        print(name, round(f15(L, H), 5), round(f13(L, H), 5), round(f13(L, H) / f15(L, H), 5))
    print("Eq13/0.67:", round(f13(0.46, 0.04) / 0.67, 4))

for label, x in [("H/L=0.23", pi * 0.23), ("pi*H/L=0.7", 0.7)]:
    print(label, round(sqrt(x / tanh(x)), 5))
```

## 不确定之处

- 表 1 的单位判断基于论文内部一致性（`N` 读法同时还原 `0.67 Hz` 与 `0.1%–1%` 阻尼范围），无法仅靠内部一致性区分“表头 `KN` 误印”与“质量误标为 `282 kg`（实为 `282 t`）”。
- 参考文献 [47]（Ashasi-Sorkhabi 等 2017，*J. Sound Vib.* 388, 141–153，https://doi.org/10.1016/j.jsv.2016.10.036 ）需订阅访问，未能核对原始实验参数单位；原作者模拟程序亦未公开。
- 式 (13) 与式 (15) 的比较仅针对线性一阶自由液面频率，不含非线性、物理扩散项 `D` 或流固耦合对共振峰的影响；本验证未重跑耦合 SDOF–TLD 数值模拟，不评估 `1.2%` 公式差异对 `0.97–1.05` 影响区的实际偏移。
