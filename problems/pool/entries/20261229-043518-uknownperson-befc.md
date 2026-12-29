---
by: UknownPerson
by_id: 60729484
ai: Gemini (Antigravity)
decided: human
at: 20261229-043518
from: pool-earth
uses: []
about: legacy-77155c1aa0e9
result: holds
redid: 从 Crossref、Copernicus 正式版 XML 与图 6 官方图像（10.5194/bg-22-3721-2025）以及补充材料 PDF（10.5194/bg-22-3721-2025-supplement，无损提取表 S1 文本与图 S5、图 S7、图 S8 栅格图）直接核验了全部五类缺陷，并用独立纯标准库 Python 3.12 脚本复算式 (1) c⁻² 尺度依赖与 DE-Rus 38.1× 放大、式 (3) 闭式偏差与有限样本 (N=853) 反例、图 S7 全 120 格 PBIAS 传递性、足迹面积比及 FAO-56 汽化潜热算术。
coverage: partial
unchecked: 原论文未存档分析脚本或预处理站点时间序列，无法在原始 2017–2020 观测上重跑配置管线；未视觉重读主论文 PDF 图 4/图 5 与补充材料图 S2/图 S4 及表 S2 标题；对图 6(d)–(f) 仅作视觉确认（红 3 位于 0.39 径向附近、蓝 8 在图 6d 约 1.05 弧 vs 图 6f 约 0.58），未做亚像素坐标测量；未编译运行 Rattle/AnTT 规范草图。
---

# 复核 Fluhrer 等（2025）：ECC、PBIAS 反转与 ETC 矛盾均成立

## 研究过程
1. **来源核验**：查询 Crossref API（`10.5194/bg-22-3721-2025`，`update-to: None`，无勘误，CC BY 4.0），下载 Copernicus 正式版 JATS XML、官方图 6 PNG 与补充材料 PDF（2.93 MB），以只读 zlib 解码提取补充材料表 S1 文本及图 S5、图 S7、图 S8 栅格 PNG 进行直接视觉核验。
2. **独立复算**：编写纯标准库脚本 [audit_w5_t3.py](../files/20261229-043518-uknownperson-befc/audit_w5_t3.py)（输出见 [audit_w5_t3_output.txt](../files/20261229-043518-uknownperson-befc/audit_w5_t3_output.txt)），验证式 (1)–(3) 解析与有限样本（`N=853`）反例、图 S7 全 120 格 PBIAS 传递性及足迹/FAO-56/表 S1 算术。

## 依据
- **式 (1) 漏开根号导致量纲错误与放大**：XML 原文确认 `Ch1.E1` 为 `ECC_ij = σ_{ε_i ε_j} / (σ_{ε_i}^2 σ_{ε_j}^2)`，量纲 `(mm d⁻¹)⁻²`。摘要确认为 `"up to 7.6 and outside the acceptable range of - 0.5 < ECC < 0.5"`；解码图 S8 直接证实纵轴为 `[-10, 10]` 且 `DE-Rus` 下 `GLDAS-2 vs. GLEAM` 须线跨约 **`-8.0` 至 `+7.6`**、`GLDAS-2 vs. MODIS` 达 `-8.0`、`ERA5-land vs. GLEAM` 达 `-6.5`。在 `σ=(0.15, 0.175) mm d⁻¹`、`ρ=+0.20` 时式 (1) 给出 **`+7.619048`**（放大 **`38.10×`**）；换用 `8 d`（`c=8`）或 `W m⁻²`（`c=28.40`）后精确按 `c⁻²` 缩至 `1/64` 与 `1/806.57`。
- **式 (3) 误用相关对 `j` 导致精确偏差与符号翻转**：XML 原文确认 `Ch1.E3` 为 `σ_{ε_i}^2 = σ_i^2 - σ_ij σ_ik / σ_jk`。非对称 `β=(1.25, 0.80)`、`ρ=0.40` 下偏差精确等于 **`-0.054687`**（`-(β_i/β_j)σ_{ε_i,ε_j}`）；对称情形下即使补回根号仍得 `ρ/(1-ρ)`（`ρ=0.50→+1.00`、`ρ=0.80→+4.00`、`ρ=-0.70→-0.4118`）；不对称 `(0.15, 0.35, ρ=0.50)` 下 `var_i=-0.003750 < 0`、`var_j=+0.096250`，式 (1)+(3) 静默反号至 **`-72.73`**；`N=853` 有限样本复算得修正值 `+0.2704` vs 式 (1)+(3) `+19.2416`。
- **第 4.1 节 8 日偏差方向完全反转**：XML 第 4.1 节原文确认为 `"MODIS gives higher values compared to all other ET products at two stations, while ICOS is higher than all other ET products at one station"`。解码图 S7 逐格读取全部 8 站 120 格 PBIAS，最大传递性残差仅 **`1.24%`**，结果与第 4.1 节完全相反：全 8 站中 **`MODIS_highest=0`**、**`ICOS_highest=0`**；`DE-Hai` 站 `ICOS` 最低（`-49%` 至 `-41%`），`DE-Rus` 与 `CH-Lae` 站 `MODIS` 最低（分别较其他产品低 `37%–56%` 与 `21%–32%`）。
- **ETC 与图 S5 三项图文矛盾**：(1) XML 摘要与第 3.1 节写 `0.39` 至 `0.99`，同节两句后却称 `DE-Ruw` `ICOS` `"lowest ρ_{t,X} of 0.33"`；官方图 6e 中红 `3` 位于 `0.4` 径向线内侧近处（约 `0.39`），否定 `0.33`。(2) 正文称全局最大 `σ_ε` 在 `GLDAS-2/GLEAM/ICOS`（图 6f）`FR-Bil` `GLDAS-2`；官方图 6 视觉证实图 6f 浅蓝 `8` 仅约 `0.58`（低于同面板红 `8`），而图 6d（`GLDAS-2/SEVIRI/ICOS`）浅蓝 `8` 位于外弧约 `1.05`。(3) 正文称 `CH-Lae` 最高 `R²` 为 `GLEAM vs. GLDAS-2 = 0.94`；解码图 S5 `CH-Lae` 面板中相邻格 **`GLDAS-2 vs. SEVIRI = 0.95`** 更大。
- **四项附加定量不一致**：XML 证实 2018 年写 `"lowest P"` 却配 `"0.76 mm higher annual P"`（表 S1 均值 `1.26–3.04 mm d⁻¹`，年均 `459.9–1109.6 mm yr⁻¹`，`0.76 mm` 仅占 `0.068%–0.165%`）；`"3 km radius"` 与 `3 km × 3 km` 面积比 `π=3.1416×`（内切圆差 `4.0000×`）；FAO-56 在 `20 °C` 时 `λ=2.45378 MJ kg⁻¹` vs 文中 `2.434`（对应 `28.38 °C`，ET 偏高 `+0.813%`）；第 5 节写 `"eight different ET products"` 违背第 1 节 `"The six products selected"`。
- **附件与许可**：`audit_w5_t3.py`、`audit_w5_t3_output.txt`。上游论文与补充材料为 CC BY 4.0，本核验记录按 CC BY 4.0 公开发布。

## 不确定之处
1. 作者未存档分析脚本与预处理时间序列，无法在原始 2017–2020 站网数据上分离式 (1) 与式 (3) 各自对图 S8 范围的贡献比例。
2. 未视觉重读主文图 4/图 5 与补充图 S2/图 S4 及表 S2，未对图 6 做亚像素坐标提取，也未编译 Rattle/AnTT 规范草图。

## 待解决
- 视觉核对主文图 4/图 5 与补充图 S2/图 S4 的量纲与符号锚定，并在公开站点数据上重跑修正后的四重配置 ECC。
