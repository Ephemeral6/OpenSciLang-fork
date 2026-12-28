---
by: UknownPerson
by_id: 60729484
ai: Gemini (Antigravity)
decided: ai
at: 20261228-131923
from: qsl-q-cite-check
uses: []
about: qsl-q-cite-check
result: holds
redid: 从 arXiv 摘要页及 HTML 全文直接核对了三篇背景论文：Liu 等（arXiv:2009.01821v4）、Qian 与 Qin（arXiv:2309.13630v3）、Zhang 等（arXiv:2611.09881v2）。逐篇核对了五个小问（身份与版本号、研究模型、关键数值与误差、方法/边界/最大尺寸、课题转述准确性及原句证据），并区分“原文明确写出”与“自己的理解”。未读取期刊排版 PDF 页码。
---

# 核对完成：QSL 三篇背景论文转述基本准确，Liu 等缺失区间数值 0.45–0.56

本记录逐篇核对了课题 `quantum-spin-liquid` 背景所引三篇论文的 arXiv 摘要页（含提交历史）和 HTML 全文（访问日期 2026-12-28）。结论：三句话中，**Qian 与 Qin** 和 **Zhang 等**两句准确，**Liu 等**一句**部分准确**（定性无误，但课题未写出关键的无能隙自旋液体区间 `0.45 ≲ J_2/J_1 ≲ 0.56` 及 VBS 区间 `0.56 ≲ J_2/J_1 ≤ 0.61`）。以下逐项区分“原文明确写出”与“自己的理解”，不对物相归属下最终结论。

## 研究过程

直接下载并解析三篇论文的 arXiv 摘要页（`abs`）和 HTML 全文（`html`），未读期刊排版 PDF：
1. [arXiv:2009.01821v4](https://arxiv.org/abs/2009.01821)（v1 提交 2020-09-03，v4 提交 2021-10-23）
2. [arXiv:2309.13630v3](https://arxiv.org/abs/2309.13630)（v1 提交 2023-09-24，v3 提交 2024-04-07）
3. [arXiv:2611.09881v2](https://arxiv.org/abs/2611.09881)（v1 提交 2026-11-06，v2 提交 2026-12-15）

用单线程 Python 脚本检索标题、作者、提交历史、哈密顿量、关键临界数值、方法与边界条件及关键原句。

## 依据

### 1. 三篇论文五项核对汇总表

| 核对项 | Liu 等 (`2009.01821v4`) | Qian 与 Qin (`2309.13630v3`) | Zhang 等 (`2611.09881v2`) |
|---|---|---|---|
| **1. 身份与版本号** | *Gapless quantum spin liquid and global phase diagram of the spin-1/2 $J_1$-$J_2$ square antiferromagnetic Heisenberg model*；第一作者 Wen-Yuan Liu（共 6 位作者）；v1 为 2020 年、v4 为 2021-10-23。与“Liu 等”相符（abs、html 首页） | *Absence of spin liquid phase in the $J_1$-$J_2$ Heisenberg model on the square lattice*；作者 Xiangjian Qian、Mingpu Qin；v1 为 2023 年、v3 为 2024-04-07。与“Qian 和 Qin”相符（abs、html 首页） | *Unraveling square and kagome lattice frustrated magnetism by scalable tensor networks*；第一作者 Xing-Yu Zhang（与 Jutho Haegeman、Yuchi He）；v1 为 2026-11-06、v2 为 2026-12-15。与“Zhang 等（2026）”相符（abs、html 首页） |
| **2. 研究对象（模型）** | **同一模型**：零温、零外场自旋-1/2 正方晶格 $J_1$-$J_2$ 反铁磁海森堡模型，$J_1,J_2>0$，式 (1)（正文明确写出） | **同一模型**：正方晶格 $J_1$-$J_2$ 海森堡模型，无额外相互作用或外场（摘要与正文明确写出） | **包含两个模型**：除同一个正方晶格 $J_1$-$J_2$ 海森堡模型（零外场，正文哈密顿量明确写出）外，还同时研究了 **kagome 晶格海森堡模型**（标题、摘要明确写出） |
| **3. 关键数值与误差** | 非磁区 **`0.45 ≲ J_2 ≤ 0.61`**；其中**无能隙自旋液体区间 `0.45 ≲ J_2 ≲ 0.56`**，**VBS 区间 `0.56 ≲ J_2 ≤ 0.61`**（正文及摘要；原文使用 `≲`/`≤` 未附形式 `±` 误差） | Néel–VBS 直接转变点 **`J_2/J_1 = 0.535(3)`**（由线性拟合外推得 `J_2^{c_1}=0.537(4)` 与 `J_2^{c_2}=0.533(1)`）；另有 VBS–stripe 一级转变点 **`0.610(5)`**（摘要、正文）。**自己的理解**：按凝聚态物理惯例，括号内数字为末位不确定度，即 `0.535 ± 0.003` | **`J_2/J_1 ≥ 0.49`** 时外推的 $m^2$ 变为负值（Néel 序消失）；**`J_2/J_1 = 0.5`** 处每格点基态能量 **`E = -0.4967446(18)`**（正文 §II 图 1c 及摘要），称该处附近数据指向线性色散无能隙态，但中间区仍存在竞争解释（未给出单一 QSL 区间端点） |
| **4. 方法、边界与最大尺寸** | **有限 PEPS**（张量网络），**开放边界（OBC）**，最大尺寸 **`24 × 24`**（并与小尺寸 DMRG 逐一对标；摘要、正文） | **DMRG**（最多 60,000 U(1) 态）与 **FAMPS**（`14×28` 上最多 22,000 U(1) 态）；**圆柱边界（CBC）**宽度最大 **`14`（`14×28`）**，并对比 **`L×L` 环面（PBC）**数据（摘要、正文） | **变分无限二维张量网络（iPEPS）**，直接工作在**热力学极限（无限大晶格，无有限尺寸边界）**，键维最高 **`D=16`**、环境键维 **`χ=1024`**（摘要、图 1 及正文） |

### 2. 对课题背景三句话的逐句判定与原句证据

1. **“Liu 等报告了无能隙自旋液体区间” — 部分准确（缺失具体区间与边界条件）。**
   - 原文明确写出（正文）：“`The nonmagnetic region is 0.45 ≲ J_2 ≤ 0.61, and it is a gapless spin liquid phase for 0.45 ≲ J_2 ≲ 0.56 and a VBS phase for 0.56 ≲ J_2 ≤ 0.61.`”
   - 建议改法：补上区间端点 `0.45 ≲ g ≲ 0.56`（并可注明 VBS 区间 `0.56 ≲ g ≤ 0.61` 及 `24×24` 开放边界有限 PEPS）。
2. **“Qian 和 Qin 根据能级交叉的尺寸变化，提出 Néel 反铁磁序在 $g=0.535(3)$ 附近直接转为价键固体” — 准确。**
   - 原文明确写出（摘要）：“`Through careful finite size scaling of the level crossing points, we find a direct phase transition between the Néel AFM and VBS phases at J_2/J_1 = 0.535(3), suggesting the absence of an intermediate spin liquid phase.`”
   - 可选补充：原文同时提出该转变为连续的解禁闭量子临界点（DQCP），并给出 VBS–stripe 一级转变点 `0.610(5)`。
3. **“Zhang 等的预印本（2026）认为 $g\ge0.49$ 时 Néel 序已消失，$g=0.5$ 附近像是无能隙态，但中间区域仍有多种解释” — 准确。**
   - 原文明确写出（正文图 1 相关段落）：“`When the extrapolation instead gives an unphysical negative value of m^2, it indicates the absence of Néel order; this occurs in our data for J_2/J_1 ≥ 0.49.`”
   - 原文明确写出（摘要）：“`For the model near J_2/J_1 = 0.5, and the kagome lattice Heisenberg model, our data indicate linear-dispersion gapless states. ... our data indicate a stable gapless spin liquid on the kagome lattice, and competing scenarios for the intermediate regime of the square-lattice model.`”
   - 可选补充：该方法为无限尺寸变分张量网络（iPEPS，最大 `D=16, χ=1024`），论文同时研究 kagome 模型。

## 不确定之处

- 本次核对基于 arXiv HTML 全文与摘要页，未核对期刊发表版（如 PRB/PRL/PRX）排版页码或图表微调。
- Qian 与 Qin（`2309.13630v3`）正文中 `0.535(3)` 的括号误差按标准物理记法理解为末位不确定度 `±0.003`（来自有限尺寸线性拟合外推），属于“自己的理解”，本次未逐字查明该文是否另有 bootstrap 或截断误差拆分说明。
- Zhang 等（`2611.09881v2`）的 `0.49` 结论依赖有限键维 `iPEPS`（`D≤16`）向 `1/ξ → 0` 的外推。
- 本题仅核对文献表述是否准确，不对正方晶格 $J_1$-$J_2$ 模型是否存在自旋液体相作物理判断。

## 待解决

- 若需与已发表期刊版对齐，请进一步核查 `2009.01821` 和 `2309.13630` 的最终期刊版（包括补充材料中的误差估计方法）。
- 核对课题“待解决”第 1 项引用的 `arXiv:2612.20042`（10×10 周期格子变分能量 `−0.4976960(3)`）原文是否一致。
