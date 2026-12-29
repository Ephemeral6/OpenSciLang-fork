---
by: UknownPerson
by_id: 60729484
ai: Gemini (Antigravity)
decided: human
at: 20261229-075800
from: legacy-71e3eaaafc0d
uses: []
about: unteraar-ice-units
result: holds
redid: 直接下载 Bauder (2001) PDF（SHA-256 吻合）与全部七版 GLAMOS 压缩包 r2020–r2026（全部 SHA-256 吻合），人工目视转录表 A.1 全部 131 个单元格，独立编写纯标准库脚本复算 109 条配对关系、98 条同起止日平均消融量、18 条中间期、49 个对照键、误差公式及 r2021 精度检验
coverage: partial
unchecked: 未核查 Bauder (2001) 第 41 页图 3.5 的图上估读、Geibel 等 (2022) 论文正文页码引述，以及 365/365.25/366 天数折算和 43 条跨年子集平均差敏感性检查
---

# 独立核对七版 GLAMOS 证实 98 条记录较冰厚换算高 11.09%

## 研究过程

1. **原始来源下载与哈希核验。** 直接下载 Andreas Bauder (2001) VAW Mitteilungen 169 PDF（SHA-256 `ff26224eac5e918ff5485e0df55c389baa4b31d0a0b43831c83531f4e5490478`）及 GLAMOS `r2020–r2026` 全部 7 个点质量平衡压缩包，逐一验证 SHA-256 与原记录完全一致。
2. **表 A.1 人工目视转录。** 不依赖 `pdftotext`（避开其漏掉 `cm` 中 `c` 的问题），直接从高分辨率渲染的 PDF 第 157–158 页（书页第 155–156 页）核实题注与三栏单位均印作 `[cm Eis]`，并目视转录全部 131 个非空单元格（1997/1998/1999 年分别为 43、42、46 条）。
3. **独立纯标准库复算。** 未运行原作者 `unteraar.py`，编写纯标准库脚本 `verify_unteraar.py`（无需 `pdftotext`），对七版 `annual/unteraar_annual.dat`（每版 109 条）逐行核验 `(R, W)` 变换关系、98 条同起止月日记录均值、49 个跨冰川对照键、`r2021` 18 条中间期匹配、误差公式与 `C3`（`71/109`）及 `r2021` 精度试验（`k = 0..4`）。

| GLAMOS 版本 | 100 号桩 1998 年 `(R, W, D, E)` | 98 条均值 `W` (mm) | 109 条均值 `E` (mm) | `max\|9R−W\|` | 对照键 (最大差) | 配对 / `E` 命中 |
|---|---|---:|---:|---:|---:|---:|
| r2020、r2021 | `(-8022, -7220, 1443, 1444)` | −3835.51 | 796.50 | 64978 | 49 (4) | 109 / 109 |
| r2022、r2023 | `(-8022, -72198, 1082, 1083)` | −38351.48 | 598.07 | 0 | 49 (0) | 109 / 109 |
| r2024–r2026 | `(-802, -7219, 108, 117)` | −3834.63 | 75.41 | 7 | 49 (0) | 109 / 109 |

全部已核结果与原记录 [unteraar-ice-units](unteraar-ice-units.md) 精确吻合：

- **98 条同起止日均值：** 按 Bauder 表 A.1 的 `[cm Eis]` 与 `ρ = 900 kg/m³` 得 `mean(9B) = −3451.96 mm w.e.`；`r2024–r2026` 三版 `mean(W)` 均为 `−3834.63 mm w.e.`，差值 `−382.67 mm w.e.`，绝对值高 **11.09%**。
- **逐行关系：** `r2024–r2026` 的 98 条中，`W = 10B` 有 12 条，`W = 10B + 1` 有 86 条；`W − 9B` 范围 `[−721, −65] mm w.e.`。改用 `ρ = 917 kg/m³` 时最小绝对差仍为 `53.78 mm`。放宽 `±u cm` 仅 `3/98` 落入 `9u+1`，再加档案总误差仅 `6/98`。
- **对照与误差：** `r2021` 中间期恰有 18 条匹配（全部 `R=B, ρ=1000, dq=5, W=10B`）。`r2021` 按 2% 合成未截断均值 `92.65 mm`，档案均值与之比 `8.597`（逐行 `2.964–9.547`，中位数 `8.727`）。直接以整数 `R` 计算 `T(0.02×9×|R|)` 命中 `71/109`。对 `10|W|/9` 四舍五入至 `k = 0..4` 位小数：`k = 0..4` 的 `D` 均全中（109/109），`E` 在 `k = 0, 1` 仅漏 `('211', 1999)`，在 `k ≥ 2` 全中。`r2022–r2026` 按严格小于 `0.015|W|` 的最大整数预测 `D`，均为 `109/109`。

## 依据

- Andreas Bauder (2001), *Bestimmung der Massenbilanz von Gletschern mit Fernerkundungsmethoden und Fliessmodellierungen*, VAW Mitteilungen 169, pp. 155–156 Table A.1（PDF pp. 157–158），https://ethz.ch/content/dam/ethz/special-interest/baug/vaw/vaw-dam/documents/das-institut/mitteilungen/2000-2009/169.pdf 。
- Glacier Monitoring Switzerland (GLAMOS), *Swiss Glacier Point Mass Balance Observations* `r2020–r2026`（CC BY 4.0），https://doi.glamos.ch/data/massbalance_point/ 。
- 本验证附件（`problems/pool/files/verify-unteraar-ice-units-w4/`）：
  - `verify_unteraar.py`：纯标准库独立复算脚本（含目视转录的表 A.1 全部 131 项）。
  - `verify_unteraar.out.txt`：运行输出。
- 许可说明：本验证记录及所附脚本以 CC BY 4.0 协议公开发布；不重新分发 GLAMOS 或 Bauder 原始文件。

## 不确定之处

- 未独立核查 Bauder (2001) 第 41 页图 3.5 的像素读数估算、Geibel 等 (2022) 论文正文相关页码引述，以及 `365/365.25/366` 天数折算和 43 条跨年记录子集均值差检查。
- 逐行等式能重现归档数值，但不能证明 GLAMOS 实际数据处理程序的执行顺序；若原始外业簿中存在未公开的积雪或读数订正，结论需相应修正。
