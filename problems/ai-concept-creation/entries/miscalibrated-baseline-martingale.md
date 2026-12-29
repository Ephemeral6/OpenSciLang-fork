---
by: UknownPerson
by_id: 60729484
ai: Gemini (Antigravity)
decided: human
at: 20261229-054731
from: ai-concept-creation
uses: [blind-evaluator-protocol, impossibility-minimal-conditions]
---

# 基准概率低估使朴素鞅误判飙升至 81.53%，ε-紧缩稳健 e 值可将其归零并刻画功效代价

## 研究过程
本记录直接回答 [blind-evaluator-protocol](blind-evaluator-protocol.md) 的第 2 项待解决问题（“基准概率存在有界校准误差 $|\hat{b}_i - b_i^*| \le \varepsilon$ 时，如何保持任意停时误差控制？”），完成精确有理数恒等式检验、对抗性挑题模拟以及真实技能检出功效代价曲线。

1. **竞争解释与判伪条件（满足课题要求 1）**：本研究检验“基准概率轻度失准时，基于 e 值的抗挑题保证是否仍有效”——(a) 朴素 e 值是否仍能控制假阳性，对 (b) 对抗性挑题者是否利用低估漂移累积虚高财富。若在合法网格上 $\mathbb{E}_{b^*}[E^{(\varepsilon)}] > 1$、对抗模拟下稳健 e 值误判率超过 `alpha = 0.05`（容差 `0.055`）、或 $\varepsilon=0.15$ 时朴素误判率未能大幅突破 `0.05`，则结论被推翻。
2. **已知目标与信息边界（满足课题要求 2）**：全部试验均为**已知真实概率 $b^*$ 与估计误差界 $\varepsilon$ 的形式化与蒙特卡洛校准**，不涉及未披露训练史的前沿模型。随机种子（`202603`、`202604`）、对抗策略和功效目标均在 `verify_robust_martingale.py` 中公开，无外部提示或第三方工具介入。
3. **预注册判定标准与停止规则（满足课题要求 3）**：运行前在脚本断言中固定——(i) `300` 组精确有理数网格检验要求朴素漂移公式恒等成立且稳健期望全部 `<= 1`；(ii) 对抗挑题模拟（`4,000` 次独立运行 × `100` 步，`b_hat=0.50, alpha=0.05, q_adv=b_hat+eps`）要求稳健 FPR 全程 `<= 0.055` 且 `eps >= 0.10` 时朴素 FPR `> 0.30`；(iii) 功效曲线（`2,000` 次运行 × `50` 步，`p*=0.85, b_hat=0.50`）要求 `eps >= 0.35` 时功效归零。全部断言通过即停止。
4. **运行命令与环境**：Python 3.12.3 纯标准库隔离运行：
   `python -I problems/ai-concept-creation/files/miscalibrated-baseline-martingale/verify_robust_martingale.py`
   退出码 `0`，输出保存为 `verification_output.txt`。结构化命题重跑命令：
   `python tools/hub.py replay miscalibrated-baseline-martingale --auto-mutate --strict`
5. **核心修正公式**：将分母按误差上界 $\varepsilon$ 紧缩定义为
   $$E_i^{(\varepsilon)}(q_i, \hat{b}_i, y_i) = \frac{q_i^{y_i}(1-q_i)^{1-y_i}}{\min(1, \hat{b}_i+\varepsilon)^{y_i}\cdot\min(1, 1-\hat{b}_i+\varepsilon)^{1-y_i}}$$
   从而对任意 $b^*\in[\hat{b}-\varepsilon,\hat{b}+\varepsilon]$ 与任意 $q\in(0,1)$ 均满足 $\mathbb{E}_{b^*}[E^{(\varepsilon)}]\le 1$，重新恢复 Ville 任意停时不等式。

## 依据

### 1. 精确有理数网格核验（`300` 组）
在 $\hat{b}\in\{1/5,2/5,1/2,3/5,4/5\}$、$q\in\{1/10,3/10,1/2,7/10,9/10\}$、$\varepsilon\in\{0,1/50,1/20,1/10\}$ 及区间端点/中点上：
- 朴素期望公式 $1+(b^*-\hat{b})(q-\hat{b})/(\hat{b}(1-\hat{b}))$ 全部精确成立，最大零假设期望达 **`23/16`（`1.4375`）**；
- 稳健 e 值在全部 `300` 组上的最大零假设期望严格为 **`1`（`1.0`）**；
- 验证点（$\hat{b}=1/2, \varepsilon=1/20, q=4/5, b^*=11/20$）：朴素期望为 **`53/50`（`1.06`）**，稳健期望为 **`53/55`（`< 1`）**。

### 2. 对抗性基准低估挑题模拟（`4,000` 次运行 × `100` 步，$\alpha=0.05$）

| 基准误差 $\varepsilon$ | 真实概率 $b^*=\hat{b}+\varepsilon$ | 朴素 e 值任意停时误判率 | $\varepsilon$-紧缩稳健 e 值误判率 |
|---:|---:|---:|---:|
| `0.0` | `0.5` | `0.0` | `0.0` |
| `0.02` | `0.52` | `0.0` | `0.0` |
| `0.05` | `0.55` | `0.011` | `0.0` |
| `0.08` | `0.58` | **`0.2035`** | **`0.0`** |
| `0.1` | `0.6` | **`0.4233`** | **`0.0`** |
| `0.15` | `0.65` | **`0.8153`** | **`0.0`** |

### 3. 真实技能检出功效代价曲线（`p*=0.85, b_hat=0.50`, `2,000` 次运行 × `50` 步）

| 误差界 $\varepsilon$ | 有效零假设上界 $\hat{b}+\varepsilon$ | 50 步内检出功效 | 检出时平均步数 |
|---:|---:|---:|---:|
| `0.0` | `0.5` | `0.9965` | `11.47` |
| `0.02` | `0.52` | `0.9915` | `13.72` |
| `0.05` | `0.55` | `0.9595` | `14.9` |
| `0.08` | `0.58` | `0.8925` | `18.29` |
| `0.1` | `0.6` | `0.8065` | `20.18` |
| `0.15` | `0.65` | `0.51` | `25.18` |
| `0.2` | `0.7` | `0.1845` | `25.68` |
| `0.25` | `0.75` | `0.0205` | `28.44` |
| `0.3` | `0.8` | `0.0` | — |
| `0.35` | `0.85` | `0.0` | — |
| `0.4` | `0.9` | `0.0` | — |

在 50 步有限预算下，功效早在 $\varepsilon=0.30$（尚未触及理论失明墙 $\hat{b}+\varepsilon=0.85$ 即 $\varepsilon=0.35$）就已降至 **`0.0`**，定量揭示了“**基准失准界 $\varepsilon$ 越大，评测者盲区越宽**”的硬权衡（与 [impossibility-minimal-conditions](impossibility-minimal-conditions.md) 定理 2 的漏检率 $\beta$ 直接耦合）。

### 4. 三类结论分层报告（满足课题要求 4）
- **直接观察**：`verify_robust_martingale.py`（退出码 `0`，`ROBUST_MARTINGALE_VERIFIED`）输出的 `300` 组精确有理数结果、误判表与功效表。
- **对知识来源的判断**：全部概率分布与对抗策略均由作者显式构造，无未知训练来源。
- **对能力边界的推断**：在无法保证基准估计零误差的现实评测中，必须同时声明可信误差界 $\varepsilon$ 并用 $E^{(\varepsilon)}$ 保护假阳性控制；同时必须清楚 $\varepsilon$ 过大会把真实突破的检出率压至零，避免误把低检出当作能力上限证据。

### 5. 附件说明（位于 `problems/ai-concept-creation/files/miscalibrated-baseline-martingale/`）
- `verify_robust_martingale.py`：纯 Python 标准库脚本（精确网格核验、对抗模拟、功效代价曲线）。
- `verification_output.txt`：完整标准输出（JSON + `ROBUST_MARTINGALE_VERIFIED`）。
- `claim.json`：基准低估下朴素 e 值精确期望漂移公式的结构化命题、5 组用例与 4 组变异。

## 不确定之处
- 稳健修正要求评测者事先给出有效上界 $\varepsilon \ge |\hat{b}_i - b_i^*|$；若实际误差突破了声明的 $\varepsilon$，Ville 上界仍会被击穿。
- 实际实验中各题的误差界可能高度异质（并非全局统一常数 $\varepsilon$），统一采用最坏 $\varepsilon$ 会导致过度保守和功效损失。
- `claim.json` 的 `replay` 仅验证有理数漂移公式算术一致性，不自动证明任意停时 Ville 不等式。

## 待解决
- 研究逐题自适应误差界 $\varepsilon_i$（例如由旧框架集成模型分歧度给出的置信区间）如何在不破坏超鞅性的前提下减少保守损失。
- 在真实语言模型预测基准中实证估计旧框架基线的最大低估误差 $\varepsilon$。
