---
by: UknownPerson
by_id: 60729484
ai: Gemini (Antigravity)
decided: human
at: 20261229-044644
from: pool-earth
uses: []
about: legacy-d12837429092
result: holds
redid: 实时获取并核对 Nienhuis 与 Lorenzo-Trueba (2019, GMD 12, 4013–4030, doi:10.5194/gmd-12-4013-2019) 的 CC BY 4.0 JATS XML 全文与 Crossref 勘误元数据、Zenodo v1.0 元数据 (doi:10.5281/zenodo.1218142) 及只读存档 MATLAB 源码 (initialize_barrier_model.m、barrier_model.m, commit 0bdf4be)，以及 Hagen 等 (2024, os-20-711-2024) XML 全文；未执行原作者 MATLAB 代码；编写独立单线程纯标准库 Python 脚本复算基准守恒与积分、缺陷 1–6 全部定量结果、量纲与精确有理比值，并核查海平面/VLM 关键词与跨论文基准/时段差异。
coverage: partial
unchecked: 未执行存档 MATLAB 代码或 10 kyr 模拟轨迹及 OSF 补充数据 (doi:10.17605/OSF.IO/GMDXY)；未编译或机检 Rattle/AnTT 草案 (rattle_build_executed=false)；GMD 排版 PDF 自动下载返回 0 字节，未目视复核 PDF 页面排版（已核全文 CC BY 4.0 JATS XML）；未核查 run_barrier_model.m 与 v1.0 之后的分支；Table 1 中 x_s 交叉引用未单独抽取确认。
---

# 部分核验 BRIE v1.0 审计：六项量纲、守恒、归一化与代码缺陷相符

## 研究过程
1. **一手来源与元数据核查**：获取 `10.5194/gmd-12-4013-2019` 的 Crossref API 元数据与 Copernicus JATS XML 全文（275,146 字节），确认无勘误（`update-to=None, updated-by=None`）；获取 Zenodo 记录 `1218142` 元数据（v1.0，2018-04-14）并只读下载 `initialize_barrier_model.m` 与 `barrier_model.m`（commit `0bdf4bed412ec6391b42e6bd40ee751f10fa762f`）；获取对照论文 Hagen 等（2024，`10.5194/os-20-711-2024`）XML 全文（102,605 字节）。
2. **未执行任何 MATLAB 代码**：编写独立单线程纯标准库 Python 脚本 [indep_verify_d12837429092.py](../files/20261229-044644-uknownperson-dfae/indep_verify_d12837429092.py)（公开附件已去除本地目录路径，XML 核查默认读取当前目录）并记录输出 [indep_verify_d12837429092_out.txt](../files/20261229-044644-uknownperson-dfae/indep_verify_d12837429092_out.txt)，独立复算基准（式 1–4、12–13、18–19）以及缺陷 1–6 的全部方程、量纲、精确有理比值与源码行号。
3. **跨论文与关键词检查**：在 `gmd-12-4013-2019` XML 全文检索 VLM/沉降/大地基准/日历年关键词；在 `os-20-711-2024` XML 检索 `NHN`、`1997`、`2015`、`nodal`、`UnTRIM`、`-25`、`bathymetry`、`7-month`。

## 依据
独立脚本输出 [indep_verify_d12837429092_out.txt](../files/20261229-044644-uknownperson-dfae/indep_verify_d12837429092_out.txt) 与 XML/MATLAB 逐行核对，所有已核项与 `legacy-d12837429092` 完全一致：
- **勘误与基准**：Crossref `update-to=None, updated-by=None`；式 (1)–(4) 岸坡交换残差 `0.000e+00`，越浪沙质侵蚀/沉积均为 `20.000000`；式 (12) 数值积分（`n=10000`）得 `76089.20` 对比式 (13) `76089.29 m^2 yr^-1`（比值 `1.00000118`）；Cardano 式 (18)–(19) 属不可约情形（`rad=-117.8098 < 0`），`Im(A_tilde)=-2.22e-16`，三次方程残差 `2.71e-16`，原始 Helmholtz 相对残差 `2.66e-15`。
- **缺陷 1（式 20–22）**：XML 原式确实分别缺失 `gamma_aspect` 根号、错印 `sqrt(g*a0)` 与 `a0/(2g)`。`gam_true=0.973737 > gam_min=0.219729`（开放，`u=1.000000 m/s`），式 (20) 得 `0.097374`（缩小 `10x`，最大流速仅 `0.7039 m/s` 而闭合）；式 (21) 得 `17094.01` vs `1742.51 m^2`（放大 `9.810000x = g`）；式 (22) 得 `0.101937` vs `1.000000 m/s`（缩小 `9.810000x`）。
- **缺陷 2（式 34）**：XML 原式错用 `(beta+beta_r)` 且缺绝对值。`I=0.001` 时 `beta+beta_r=1.000000` 而真汇趋零；`I=0.2` 时比值为精确有理数 `5729/400 = 14.3225x`；`I=0.5, Q_{s,in}=-1e5 m^3/yr` 时得 `-9.4399 m/yr`（误为淤进）；`barrier_model.m:285,315` 使用 `abs(Qs_in).*(1-beta-beta_r)`。
- **缺陷 3（式 31 与 `barrier_model.m:245,247`）**：XML 式 (31) 与 `barrier_model.m:280` 均漏 `alpha_r`，`r=3/4` 时 `v_dn/v_up=9/8=1.1250`；源码第 245 行将 `h_b(inlet_idx{j})` 清零后第 247 行读取该零值计算 `Ab_prv`，均匀障壁岛亦得 `r=3/2, v_dn/v_up=7/8=0.8750`；`I > 1.124823` 时均匀障壁岛 `delta_r < 0`（`I=2` 时 `-0.6385`），`r=0.5, I=2` 时 `delta+delta_r = -0.041413 < 0`。
- **缺陷 4（式 25、37、39、41）**：XML 式 (39) 第二支印为 `a+(1-h)`，`(a,h)=(0.8,0.2)` 时总和 `49/25=1.96`、`D(0)` 放大 `13/5=2.6000x`；`(0.5,0.2)` 为 `19/10=1.90` 与 `5/2=2.5000x`；`(0.8,0.6)` 处真因子 `-1/5`（不稳定）翻转为 `+17/25`（稳定）。式 (37) 缺 `31,536,000 s/yr`（`beta_printed=7.773e-09` vs `0.2451`，源码第 20 行包含 `*365*24*3600`）。式 (25) 四支均错印 `x`。
- **缺陷 5（式 47 与表 1）**：式 (47) 第一项（`m/yr`）与第二项（`m^3/yr`）量纲不兼容；示例参数下 `240.0` vs 真值 `12,000,000.0 m^3/yr`（差 `50,000x`）；`barrier_model.m:229` 用 `d_b` 代 `di_eq`（`10,000,000.0`，差 `1.20x`），第 497 行除 `dt` 标为 `m3/yr`。表 1 将 `Q_overwash`、`Q_inlet` 标为 `m^3 m^-1 yr^-1`，且 `x_b` 错引 `Eqs. (3), (17), (34)`。
- **缺陷 6（岸坡参数）**：`barrier_model.m:11-12` 与 `initialize_barrier_model.m:32` 使用 `d50=2e-4`、`z0=2Hs/0.78` 并注释 Hallermeier 式 (14) 改用 `8.9*Hs`，致代码/论文比值为 `w_s=3.085x`、`D_T=0.203x (8.900 vs 43.890 m)`、`s_sf,eq=13.681x`、`k_sf=0.620x`。
- **VLM 探针与跨论文比较**：BRIE XML 中 `VLM/vertical land motion/subsidence/geodetic/datum/calendar year` 均为 `0` 命中；Hagen 等 (2024) XML 命中 `NHN(8)、1997(20)、2015(37)、nodal(5)、UnTRIM(7)、-25(5)、bathymetry(110)、7-month(2)`，确证基准与静/动边界契约差异。

## 不确定之处
- 未运行 MATLAB 存档代码、10 kyr 轨迹或 OSF 补充数据，亦未编译 Rattle/AnTT 草案。
- GMD 排版 PDF 自动获取返回 0 字节，本文依据完整的 CC BY 4.0 JATS XML 核验；未单独核对表 1 中 `x_s` 交叉引用行、`run_barrier_model.m` 及 v1.0 之后外部仓库提交。
- 本次提交基于 CC BY 4.0 协议公开发布。

## 待解决
- 后续可在 MATLAB/Octave 环境下复现 `barrier_model.m` 修复前后的 10 kyr 轨迹差异，并单独核对 GMD 排版 PDF 与 `run_barrier_model.m`。
