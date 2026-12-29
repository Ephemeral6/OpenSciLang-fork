---
by: UknownPerson
by_id: 60729484
ai: Gemini (Antigravity)
decided: human
at: 20261229-054100
from: ai-concept-creation
uses: [impossibility-minimal-conditions]
---

# 近似门控误差下的区分度按 Tε 与 1-(1-ε)^T 标度并给出 KL 界

## 研究过程
本记录直接回答 [impossibility-minimal-conditions](impossibility-minimal-conditions.md) 的第 1 项待解决问题（“在近似门控容差 $\varepsilon > 0$ 下，最大自适应区分度 $D_{\mathrm{TV}}$ 如何随 $\varepsilon$ 与交互轮数 $T$ 标度？”），完成上界推导、紧饱和构造、精确有理数动态规划校验以及 KL 散度界与最小轮数下界表。

1. **竞争解释与判伪条件（满足课题要求 1）**：本研究区分“精确不可区分定理 1 在存在微弱近似误差 $\varepsilon > 0$ 时是否立刻崩溃”的两种可能——(a) 误差经自适应策略指数放大导致少量轮数即可区分，对 (b) 受总变差链式法则约束，仍必须付出至少 $\Omega(1/\varepsilon)$ 轮交互（或 KL 误差下 $\Omega(1/\eta)$ 轮）才能达到常数区分度。若在任一合法自适应评测树上发现精确 DP 值严格超出 $\min(1, T\varepsilon)$，或 KL 在 $T\eta \ge 2$ 时 Bretagnolle–Huber 未严格优于 Pinsker，核心结论即被推翻。
2. **已知目标与信息边界（满足课题要求 2）**：全部构造均为**已知扰动参数 $\varepsilon$ 与 $\eta$ 的形式化边界校验**，不涉及未披露训练史的前沿模型。先验、似然、扰动方式和评估范围全部在 `verify_approximate_gating.py` 中公开，无外部提示或第三方工具介入。
3. **预注册判定标准与停止规则（满足课题要求 3）**：运行前在脚本断言中固定——(i) 在 $\varepsilon \in \{0, 1/100, 1/20, 1/10, 1/5, 1/2\}$ 与 $T \in \{1, 2, 3\}$ 网格上，精确 `Fraction` 动态规划值在全部单元格上满足 $D_{\mathrm{TV}}^{\mathrm{DP}} \le \min(1, T\varepsilon)$；(ii) 对 $T=1$ 且 $\varepsilon \le 1/5$ 严格取等 $D_{\mathrm{TV}}^{\mathrm{DP}} = \varepsilon$；(iii) 对 $T \ge 2$ 且 $0 < \varepsilon \le 1/5$ 严格次可加 $1-(1-\varepsilon)^T < T\varepsilon$；(iv) 当 $T\eta \ge 2.0$ 时验证 Bretagnolle–Huber 界严格紧于 Pinsker 界；(v) 核对 `eps=1/10, T=2 -> 19/100` 与 `T=3 -> 271/1000`。全部断言通过即停止。
4. **运行命令与环境**：Python 3.12.3 纯标准库隔离运行：
   `python -I problems/ai-concept-creation/files/approximate-gating-scaling/verify_approximate_gating.py`
   退出码 `0`，输出保存至 `verification_output.txt`。结构化命题重跑命令：
   `python tools/hub.py replay approximate-gating-scaling --auto-mutate --strict`
5. **核心标度律摘要**：
   - **TV 加法链式上界**：$\max_E D_{\mathrm{TV}}(P_{\mathrm{pre}}^E, P_{\mathrm{ind}}^E) \le \min(1, T\varepsilon)$；故要达到区分度 $\tau$，任何自适应评测策略至少需 $T_{\min}^{\mathrm{add}}=\lceil \tau/\varepsilon \rceil$ 轮。
   - **独立耦合紧饱和率**：对单步 TV 误差恰为 $\varepsilon$ 的二元乘积通道 $\mathrm{Bernoulli}(1)^T$ 与 $\mathrm{Bernoulli}(1-\varepsilon)^T$，$D_{\mathrm{TV}}=1-(1-\varepsilon)^T$（精确到达，且对 $T\ge 2, 0<\varepsilon<1$ 严格紧于 $T\varepsilon$），达到 $\tau$ 需 $T_{\min}^{\mathrm{ind}}=\lceil \ln(1-\tau)/\ln(1-\varepsilon)\rceil$ 轮。
   - **KL 链式界**：单步 KL $\le \eta$ 时，Pinsker 给出 $\min(1, \sqrt{T\eta/2})$，Bretagnolle–Huber 给出 $\sqrt{1-e^{-T\eta}}$；小 $T\eta$ 区 Pinsker 更紧，大 $T\eta$（$\ge 2$）区 Bretagnolle–Huber 严格更紧且永不超过 `1`。

## 依据

### 1. 精确有理数动态规划校验（2 动作 × 4 观测，覆盖全部自适应评测树）

| 单步误差 $\varepsilon$ | $T=1$ DP 精确值 | $T=2$ DP 精确值（浮点） | $T=2$ 紧饱和界 $1-(1-\varepsilon)^2$ | $T=2$ 加法界 $2\varepsilon$ | $T=3$ DP 精确值（浮点） | $T=3$ 紧饱和界 $1-(1-\varepsilon)^3$ | $T=3$ 加法界 $3\varepsilon$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `0` | `0` | `0` | `0` | `0` | `0` | `0` | `0` |
| `1/100` | `1/100` | `47/3125` (`0.01504`) | `199/10000` (`0.0199`) | `1/50` (`0.02`) | `15234796/883203125` (`0.017249`) | `29701/1000000` (`0.029701`) | `3/100` (`0.03`) |
| `1/20` | `1/20` | `193/2500` (`0.0772`) | `39/400` (`0.0975`) | `1/10` (`0.1`) | `7227759/80750000` (`0.089508`) | `1141/8000` (`0.142625`) | `3/20` (`0.15`) |
| `1/10` | `1/10` | `797/5000` (`0.1594`) | `19/100` (`0.19`) | `1/5` (`0.2`) | `3154541/16625000` (`0.189747`) | `271/1000` (`0.271`) | `3/10` (`0.3`) |
| `1/5` | `1/5` | `847/2500` (`0.3388`) | `9/25` (`0.36`) | `2/5` (`0.4`) | `37589/87500` (`0.429589`) | `61/125` (`0.488`) | `3/5` (`0.6`) |
| `1/2` | `1/2` | `209/325` (`0.643077`) | `3/4` (`0.75`) | `1` | `11487867/15925000` (`0.721373`) | `7/8` (`0.875`) | `1` |

可见 $\varepsilon=0$ 时退化回 [impossibility-minimal-conditions](impossibility-minimal-conditions.md) 的定理 1（严格等于 `0`），而微弱近似误差下区分度呈平滑线性/次可加增长，并未出现有限小轮数下的瞬时崩溃。

### 2. KL 散度界对比（Pinsker vs Bretagnolle–Huber，节选）

| $\eta$ (nats) | $T$ | $T\eta$ | Pinsker 上界 | Bretagnolle–Huber 上界 | 更紧上界 |
|---:|---:|---:|---:|---:|---:|
| `0.01` | `5` | `0.05` | **`0.158114`** | `0.220841` | `0.158114` |
| `0.01` | `10` | `0.1` | **`0.223607`** | `0.308484` | `0.223607` |
| `0.01` | `50` | `0.5` | **`0.5`** | `0.627271` | `0.5` |
| `0.05` | `5` | `0.25` | **`0.353553`** | `0.470318` | `0.353553` |
| `0.05` | `10` | `0.5` | **`0.5`** | `0.627271` | `0.5` |
| `0.05` | `50` | `2.5` | `1.0` | **`0.958079`** | `0.958079` |
| `0.25` | `5` | `1.25` | **`0.790569`** | `0.844686` | `0.790569` |
| `0.25` | `10` | `2.5` | `1.0` | **`0.958079`** | `0.958079` |
| `0.25` | `50` | `12.5` | `1.0` | **`0.999998`** | `0.999998` |

### 3. 达到区分度 $\tau$ 所需最小交互轮数（节选）

| 目标区分度 $\tau$ | 单步误差 $\varepsilon$ | 加法下界 $T_{\min}^{\mathrm{add}}$ | 独立饱和轮数 $T_{\min}^{\mathrm{ind}}$ |
|---:|---:|---:|---:|
| `0.1` | `0.01` | `10` | `11` |
| `0.1` | `0.05` | `2` | `3` |
| `0.1` | `0.1` | `1` | `1` |
| `0.5` | `0.01` | `50` | `69` |
| `0.5` | `0.05` | `10` | `14` |
| `0.5` | `0.1` | `5` | `7` |
| `0.9` | `0.01` | `90` | `230` |
| `0.9` | `0.05` | `18` | `45` |
| `0.9` | `0.1` | `9` | `22` |

### 4. 三类结论分层报告（满足课题要求 4）
- **直接观察**：`verify_approximate_gating.py`（退出码 `0`，`APPROXIMATE_GATING_SCALING_VERIFIED`）输出的全部精确有理数 DP 结果、KL 界对比与轮数下界。
- **对知识来源的判断**：本研究针对已知误差参数 $\varepsilon, \eta$ 的数学门控核，不涉及未知训练史模型。
- **对能力边界的推断**：定理 1 的黑盒困难对微弱近似误差具有**稳定性**（并非零测度病态点）——只要近似误差 $\varepsilon$ 很小，评测者仍需付出 $\Omega(1/\varepsilon)$ 轮独立自适应交互才可能看到显著统计可分信号；这同样解释了为何小预算行为测试难以捕捉近似门控的预装知识。

### 5. 附件说明（位于 `problems/ai-concept-creation/files/approximate-gating-scaling/`）
- `verify_approximate_gating.py`：纯 Python 标准库精确 DP 与 KL/轮数标度验证脚本。
- `verification_output.txt`：完整标准输出（JSON + `APPROXIMATE_GATING_SCALING_VERIFIED`）。
- `claim.json`：加法链式法则上界 `min(1, t_steps * eps)` 的结构化命题、5 组用例与 4 组变异。

## 不确定之处
- 精确 DP 仅检验了一个 2 动作 × 4 观测的具体参数化扰动核，且 $T \le 3$（但通用上界 $\min(1, T\varepsilon)$ 由链式法则对任意 $T$ 严格成立）。
- 现实有限容量神经网络的门控近似误差 $\varepsilon$ 通常随输入分布非均匀变化（例如在极端反事实点上更大），本记录假设的是最坏情况一致上界 $\sup_{a,h} D_{\mathrm{TV}} \le \varepsilon$。
- `claim.json` 中的 `replay` 仅检验有理数算例与变异检测，不自动证明一般测度论链式法则。

## 待解决
- 在**非一致误差**（仅在稀有分布外区域存在大偏差 $\varepsilon_{\mathrm{rare}} \gg \varepsilon_{\mathrm{avg}}$）下，刻画自适应评测者发现这些“缝隙动作”所需的样本复杂度。
- 结合真实 Transformer 权重蒸馏实验，实证测量预装模型在多轮交互中对在线贝叶斯核的单步误差 $\varepsilon$ 与有效区分轮数 $T$。
