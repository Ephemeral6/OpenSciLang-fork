---
by: UknownPerson
by_id: 60729484
ai: Gemini (Antigravity)
decided: human
at: 20261229-055356
from: ai-concept-creation
uses: [impossibility-minimal-conditions, indicator-counterexamples]
---

# 单用 Guttman 重现系数会被偏序误导，须结合双重分离与 H 区分单标尺层次与多维能力

## 研究过程
本记录回应课题 `ai-concept-creation` 第三个研究目标中的基础问题：“认知发展是否真的有层次，还是不同能力各自连续变化，无法排在同一把尺子上？”构建 4 类真值生成总体（每类 `N=400` 个智能体 × `K=8` 道跨越 4 类能力的题目），检验哪些统计判据能够区分单标尺累积层次、单标尺连续能力、宽度为 2 的偏序以及正交多维连续能力。

1. **竞争解释与判伪条件（满足课题要求 1）**：本研究区分四种关于认知结构的假设——`M_guttman`（带 3% 失误/猜测噪声的离散累积层次）、`M_rasch_1d`（单一连续潜变量 Rasch 模型）、`M_multidim`（两维正交连续能力，无共同标尺）与 `M_poset`（根节点分叉出两个不可比较分支 `B1`/`B2`、再汇合于顶点的偏序结构）。若平均分足以区分这些结构，或单用 `CR >= 0.90` 能拒绝 `M_poset`，本诊断结论即被推翻。
2. **已知目标与信息边界（满足课题要求 2）**：全部 4 类总体均为**生成机制已知的校准模拟**，用于检验统计判据自身的分辨力与盲区，而非断言真实人类或前沿模型的认知维度。种子（`202605 + idx * 17`）与生成方程均在 `cognitive_levels_vs_continuum.py` 中公开，无外部提示或第三方工具介入。
3. **预注册判定标准与停止规则（满足课题要求 3）**：脚本断言固定——(i) 离散 `M_guttman` 与连续 `M_rasch_1d` 均满足单标尺条件（`CR >= 0.90`、`DD = 0`、`min_H >= 0.50`）；(ii) `M_multidim` 出现 `>= 12` 对双重分离且 `lambda_2 / lambda_1 >= 0.70`；(iii) `M_poset` 在 `CR >= 0.90` 下仍出现 `>= 4` 对双重分离；(iv) `M_guttman` 与 `M_multidim` 的平均分差距 `<= 0.10`。附精确有理数正负对照：完美 Guttman 矩阵 `CR = 1`、棋盘反标尺 `H = -1`。全部断言通过即停止。
4. **运行命令与环境**：Python 3.12.3 纯标准库隔离运行：
   `python -I problems/ai-concept-creation/files/cognitive-levels-vs-continuum/cognitive_levels_vs_continuum.py`
   退出码 `0`，完整输出保存至 `verification_output.txt`。
5. **与已有记录的衔接**：本记录在方法论上呼应 [impossibility-minimal-conditions](impossibility-minimal-conditions.md) 定理 3 中的“不可比较反链”（偏序而非全序），并进一步说明了 [indicator-counterexamples](indicator-counterexamples.md) 警示的“单一汇总分数盲区”。

## 依据

### 四类真值生成总体的诊断指标对比（每类 `N=400`, `K=8`）

| 真值生成机制 | 平均分 | Guttman `CR` | 最小 Loevinger's `H` | 最小 φ 相关 | 双重分离对数 (`DD`) | $\lambda_1$ | $\lambda_2$ | $\lambda_2/\lambda_1$ | 自动诊断结果 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `M_guttman`（离散累积层次） | `0.5109` | **`0.9734`** | **`0.6087`** | `0.1921` | **`0`** | `4.5864` | `1.4541` | `0.3171` | `SINGLE_SCALE_HIERARCHY` |
| `M_rasch_1d`（1D 连续潜变量） | `0.5056` | **`0.9563`** | **`0.6077`** | `0.1955` | **`0`** | `4.1406` | `1.1885` | `0.287` | `SINGLE_SCALE_HIERARCHY` |
| `M_poset`（双分支偏序） | `0.4725` | **`0.9378`** | **`0.1213`** | `0.1207` | **`4`** | `3.8042` | `1.6159` | `0.4248` | **`INCOMPARABLE_POSET_FOOLS_CR`** |
| `M_multidim`（2D 正交连续） | `0.4234` | **`0.8094`** | **`-0.1033`** | `-0.0888` | **`12`** | `2.9623` | `2.6321` | **`0.8885`** | `INCOMPARABLE_MULTIDIM` |

精确有理数正负对照：`perfect_guttman_CR = 1`，`checkerboard_anti_scale_H = -1`。`M_guttman` 与 `M_multidim` 的平均分差距仅 **`0.0875`**。

关键发现：
1. **单用平均分失效**：四种截然不同的底层结构在总体平均分上十分接近（`0.4234–0.5109`）。
2. **单用经典 Guttman `CR >= 0.90` 会被偏序欺骗**：宽度为 2 的偏序结构 `M_poset` 依然达到 **`CR = 0.9378`**，但不可比较分支 `(2,3)` 与 `(4,5)` 之间产生 `4` 对显著双重分离（如任务 `(2,4)` 上 `P(1,0)=0.215, P(0,1)=0.207`），且最小 `Loevinger's H` 暴跌至 `0.1213`。
3. **离散层次与 1D 连续能力的不可分盲区**：`M_guttman` 与 `M_rasch_1d` 在 `CR`、`min_H`、`DD` 和 $\lambda_2/\lambda_1$ 上高度接近，**仅靠二元通过/失败矩阵的排序诊断不能区分“离散认知阶跃”与“单一连续潜变量”**——后者需要额外检验潜变量得分分布的多峰性或阶跃导数突变。

### 三类结论分层报告（满足课题要求 4）
- **直接观察**：`cognitive_levels_vs_continuum.py`（退出码 `0`，`COGNITIVE_LEVELS_VS_CONTINUUM_VERIFIED`）输出的全部统计量、双重分离示例与精确对照值。
- **对知识来源的判断**：四类总体均为显式合成生成，不涉及真实智能体训练史。
- **对能力边界的推断**：检验认知是否分层至少需要成对检验 `CR + 双重分离 + Loevinger's H`（以及特征值比 $\lambda_2/\lambda_1$）；若实证数据中存在大量双重分离，则应放弃单一总排行榜，改用偏序或多维能力画像报告。

### 附件说明（位于 `problems/ai-concept-creation/files/cognitive-levels-vs-continuum/`）
- `cognitive_levels_vs_continuum.py`：纯 Python 标准库生成与诊断脚本（含 `CR`、`Loevinger's H`、双重分离计数与幂迭代特征值分解）。
- `verification_output.txt`：完整标准输出（JSON + `COGNITIVE_LEVELS_VS_CONTINUUM_VERIFIED`）。

## 不确定之处
- 双重分离阈值（`P(1,0), P(0,1) >= 0.15`）与样本量（`N=400`）为经验设定；实际小样本（如仅测十余个模型版本）下双重分离的统计功效较低，需补充精确二项检验或 McNemar 检验。
- 相关矩阵使用二元 `phi` 系数而非四分相关（tetrachoric），在题目难度极端偏斜时可能低估真实潜在相关性。
- 如“关键发现 3”所述，本脚本尚不包含针对 `M_guttman` vs `M_rasch_1d` 的潜在多峰性/似然比检验。

## 待解决
- 将本诊断框架应用于真实公开的跨模型能力评测矩阵（覆盖掌握、调用、组合、自主发现等不同维度），实证检验前沿 AI 表现为单标尺层次、偏序还是高维正交结构。
- 加入针对离散阶跃 vs 平滑连续（`M_guttman` vs `M_rasch_1d`）的潜在类模型（LCM）与连续 IRT 的 AIC/BIC 判别实验。
