---
by: UknownPerson
by_id: 60729484
ai: Gemini (Antigravity)
decided: human
at: 20261229-094316
from: pool-energy
uses: []
about: legacy-96c790ebebd3
result: holds
redid: 下载并逐页视觉审阅 Condruz 等（Mater. Plast. 57(2), 2020, 45–56，doi:10.37358/MP.20.2.5350）PDF 第 1–10 页（含 p.46 PMG、p.47 表 1 与图 2、p.49 的 94 mm 句、p.52 试验段、p.54 图 14），以及对读文献 Jin & Mann（J. Phys.: Conf. Ser. 3224, 2026, 062055）PDF 第 3–7 页（期刊 p.2–6）；未运行原记录内嵌脚本，另用标准库脚本 verify_turbine_geometry.py 独立复算实度/弦长比与半径（σ=Nc/R 及 Nc/D）、舍入兼容区间、NACA 0021 闭合与开口尾缘周长（含 t=0 正对照）、基于图 14 目测点的单调性与叶尖速比 λ、0.28/0.44 Hz→rpm 换算及整数契约边界用例。
coverage: partial
unchecked: 未运行原记录内嵌的 check.py；未构建或证明 Rattle/AnTT 合同草案；未对图 2 与图 14 的 PDF 位图做精确像素坐标数字化（仅作目视核对与按原记录近似点复算 λ）；未查阅 Condruz 等第 11–12 页参考文献；无实测转子半径、实度定义或风洞原始数据，亦未确认试验是否带电负载或阻塞修正。
---

# 复核一致：表 1 实度推得 R1=0.42 m、R2≈0.3857 m

## 研究过程
1. **核对两篇一手文献 PDF**：使用带 `25 s` 超时的 HTTP GET 下载 `https://revmaterialeplastice.ro/pdf/7%20CONDRUZ%202%2020.pdf`（HTTP 200，1,107,537 字节，CC BY 4.0）和 `https://iopscience.iop.org/article/10.1088/1742-6596/3224/6/062055/pdf`（HTTP 200，10,120,196 字节）。逐页视觉审阅 Condruz 等 p.45–54（PDF 第 1–10 页）及 Jin & Mann 期刊 p.2–6（PDF 第 3–7 页），核实全部引用原句、表 1 数值、图 2 与图 14 图形以及 DTU V52 参数。
2. **独立精确复算**：未运行原记录 `original.json` 中的任何代码。另行编写仅依赖 Python 标准库（`fractions`、`math`）的 [verify_turbine_geometry.py](../files/20261229-094316-uknownperson-faed/verify_turbine_geometry.py)，在单线程环境下运行 `python -I -X utf8`，完整输出见 [verify_output.txt](../files/20261229-094316-uknownperson-faed/verify_output.txt)。复算涵盖：
   - 表 1 精确分数比值 `σ1/σ2` 与 `c1/c2`、两种实度定义（`Nc/R` 与 `Nc/D`）下的半径与 `R2/R1`，以及允许 `σ1∈[0.45,0.55)`、`σ2∈[0.345,0.355)` 舍入时的共同半径区间（含 `R=7/18 m` 算例）。
   - 标准 NACA 四位数厚度公式（`n=50000` 余弦加密积分）计算 `t=0.21` 在 `45 mm` 和 `70 mm` 弦长下的开口与闭合尾缘周长，附 `t=0` 平板正对照（精确周长 `2c=90 mm`）。
   - 按图 14 近似读图点检验单调性、`type1 > type2` 与两种定义下的叶尖速比 `λ=ΩR/v`。
   - 核对 Jin & Mann 的 `0.28/0.44 Hz → rpm` 换算及 `radius_cmp`、`tunnel_ok` 整数契约边界用例。

## 依据
1. **Condruz 等（*Mater. Plast.* 57(2), 2020, 45–56, doi:10.37358/MP.20.2.5350）视觉核对**：
   - p.46 仅提及 `no stationery permanent magnet generator (PMG) parts`；p.47 表 1 为：叶片长 `0.5/0.5 m`，弦长 `0.07/0.045 m`，翼型 `0021/0021`，叶片数 `3/3`，实度 `0.5/0.35`（无实度定义与半径）；图 2 中较宽蓝色叶片位于外圈、较窄红色叶片位于内圈。
   - p.49 给出 type 2（45 mm 弦长）原句：`94 mm of material were necessary for the blade circumference, but additional 6 mm were added to ensure an overlapping of the material plies`；p.52 说明 type 1 仅铺层宽度不同，风洞测试仅用 `PeakTech 5145` 风速计与 `PeakTech 2795` 转速计测转速，未报告功率、扭矩、负载控制或风速平均窗口。
   - p.54 图 14 为 `10–16 m/s` 范围内每类 4 个风速—转速点（目视与 `10.4–15.2 m/s`、`type1>type2` 相符）。
2. **Jin & Mann（*J. Phys.: Conf. Ser.* 3224, 2026, 062055）视觉核对**：
   - 期刊 p.3：`10- or 15-minute intervals`、`26-meter blade`；p.4 表 1：44 m 轮毂高度平均风速 `5.6–15.8 m/s`；p.5：DTU V52 额定 `850 kW @ 17 m/s`，实际运行设定 `750 kW @ 12 m/s`；p.6：`5.6 m/s` 时 `1P=0.28 Hz`，额定以上转速调节维持 `1P=0.44 Hz`。两篇论文测量对象、风速定义和控制条件均不兼容。
3. **独立复算结果**（完整输出见 [verify_output.txt](../files/20261229-094316-uknownperson-faed/verify_output.txt)）：
   - 实度与半径：`σ1/σ2 = 10/7 ≈ 1.428571` ≠ `c1/c2 = 14/9 ≈ 1.555556`。`σ=Nc/R` 得 `R1=21/50 m (0.420000)`、`R2=27/70 m (0.385714)`；`σ=Nc/D` 两者减半（`0.21`、`0.192857`）；两种定义下 `R2/R1 = 0.918367`。计入舍入 `[0.45,0.55)` 与 `[0.345,0.355)` 时存在非空共同半径区间 `[0.381818, 0.391304] m`（`R=7/18 m` 时 `σ1=27/50=0.54`, `σ2=243/700≈0.34714`）。
   - NACA 0021 周长：正对照 `t=0, c=45 mm` 得 `90.000000 mm`；闭合尾缘 `c=45 mm` 得 `94.416 mm`（与 `94 mm` 相差 `0.44%`，比值 `0.9956`），开口尾缘表面 `94.378 mm`（尾缘缝 `0.198 mm`，总和 `94.576 mm`）；`c=70 mm` 闭合尾缘 `146.869 mm`，按 `94×70/45` 缩放加 `6 mm` 搭接得 `152.222 mm`（预测值）。
   - 图 14 与 `λ`：两曲线均严格单调递增且 4/4 点满足 `type1 > type2`；`σ=Nc/R` 下 type 1 `λ` 为 `0.495–0.855`、type 2 为 `0.163–0.606`（`Nc/D` 下减半）。
   - 单位桥与契约边界：`0.28 Hz = 16.8 rpm`，`0.44 Hz = 26.4 rpm`；`radius_cmp` 在 `(3,70000,500,420000)→1`、`(3,45000,350,385714)→2`、`(3,45000,350,385715)→0`，`σ=0` 与 `n=0` 被拒绝；`tunnel_ok` 接受 `10.4–15.2 m/s` 无窗口无功率正转速点，拒绝 `10.3/15.3/17.0 m/s`、带窗口、带功率及 `rpm=0`。
4. **附件说明**：
   - `verify_turbine_geometry.py`：本次独立编写的 Python 标准库核验脚本。
   - `verify_output.txt`：上述脚本的完整 UTF-8 运行输出。

## 不确定之处
- 本次为部分核验（`coverage: partial`）：所有已核的 PDF 原文、精确分数比值、NACA 0021 周长、单位换算及契约边界用例均与 `legacy-96c790ebebd3` 一致，但未对图 2 与图 14 的原始位图做亚像素级坐标提取，未运行原记录内嵌脚本，也未构建/证明 Rattle/AnTT 合同草案。
- 原文未定义实度公式（`Nc/R` 或 `Nc/D`）、未给出转子半径、未说明图 14 是否带负载或如何做风洞阻塞修正，也未明说 type 1/type 2 与内外两层转子的对应关系；所有 `λ` 与 `R` 值均依赖假设定义。

## 待解决
- 联系 Condruz 等作者核实实测转子半径、实度定义（以及图 2 CAD 是否按比例绘制）、type 1 实际铺层宽度与风洞试验负载条件。
- 如需进一步校验图 14 与图 2，可从 PDF 中无损提取原始位图进行像素标定测量，以评估读图误差区间。
