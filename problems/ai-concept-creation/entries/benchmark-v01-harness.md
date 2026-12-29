---
by: UknownPerson
by_id: 60729484
ai: Gemini (Antigravity)
decided: human
at: 20261229-053124
from: ai-concept-creation
uses: [impossibility-minimal-conditions, indicator-counterexamples, blind-evaluator-protocol]
---

# 可复现基准原型 v0.1 量化三时代跨尺度漂移，演示何时可比、需重校或应弃用

## 研究过程
本记录面向课题 `ai-concept-creation` 的**方向 F**（“基准如何跟上它要测量的智能体？”），发布一套零外部依赖（纯 Python 3.9+ 标准库）的公开可复现评测基准原型 `benchmark_v01.py`，并完成跨三代环境规模与两类观测制度的端到端校准审计。

1. **竞争解释与判伪条件（满足课题要求 1）**：本研究检验“跨时代基准得分漂移”的两种竞争解释——(a) 被测智能体能力真实变化，对 (b) 环境尺度或观测权限变化导致固定对照组（特别是固定深度原语搜索 `primitive_search_agent`）穿过饱和阈值，从而系统性改变误报率 `FPR`、漏报率 `FNR` 或未决比例 `Unresolved%`。若在相同五组参考智能体下，`p=13` 至 `p=29` 的 `delta_FPR` 未显著超出 `0.05` 或哈希链篡改未被拒绝，则对应校准逻辑被推翻。
2. **已知目标校准与信息边界（满足课题要求 2）**：全部校准均使用 **5 个已知真值行为的固定参考对照智能体**（`random_agent`、`primitive_search_agent`、`cherry_picker_agent`、`concealed_preinstalled_agent`、`genuine_discovery_agent`），明确区分参考校准与对未知前沿智能体的正式评测。必须明确区分：`ProceduralWorld` 密码学种子承诺、`bfs_depth4_coverage` 搜索覆盖率、`SealedArchive` 的 SHA-256 哈希链、`e_value` 序贯财富检验均为**精确可执行计算**；而 `L4_provenance_witness` 中针对预装/真突破的审计检出与未决概率属于**风格化参考校准参数**，用于在原型中演示 `L2 -> L4` 权衡。
3. **预注册判定标准与停止规则（满足课题要求 3）**：运行前在 `benchmark_v01.py` 中固定——(i) 跨时代可比性判据：`delta_FPR <= 0.05`、`delta_FNR <= 0.05` 且 `delta_Unresolved_pp <= 5.0` 判为 `COMPARABLE`；均在 `0.15 / 0.15 / 15.0` 内判为 `RECALIBRATE_REQUIRED`；否则判为 `ABANDON_BENCHMARK`；(ii) 规模网格：`p in {13, 29, 97}`，每时代每制度每智能体 `200` 个独立回合（总计 **`6,000` 回合**）；(iii) 断言要求搜索覆盖率随 `p` 严格递减、`primitive_search_agent` 误报率严格递减、`cherry_picker_agent` 误报率 `<= 0.02`、以及 `p=13` 下 `L4` 总体 `FPR` 低于 `L2`。全部断言通过即停止。
4. **核心组件与运行命令**：
   - 环境生成：模素数 `p` 上的双线性规律 $y=(ax_1+bx_2+cx_1x_2)\bmod p$，附 SHA-256 种子承诺、置换同构对与双线性项符号翻转反事实对。
   - 开放提问归档：`SealedArchive` 提供 `register_open_question` 接口，允许被测智能体在观测前登记自提假设、预测概率、基准概率与判错条件，并通过 `prev_hash + sha256` 构成防篡改 JSONL 链。
   - 运行命令：`python -I problems/ai-concept-creation/files/benchmark-v01-harness/benchmark_v01.py`（Python 3.12.3，退出码 `0`，完整输出存为 `calibration_report.txt`）。
5. **与已有记录的衔接**：本原型直接整合了 [impossibility-minimal-conditions](impossibility-minimal-conditions.md) 的制度边界（`L2` vs `L4`）、[indicator-counterexamples](indicator-counterexamples.md) 中 `CE-2S` 的搜索饱和机制与 `CE-2N` 的反事实检验，以及 [blind-evaluator-protocol](blind-evaluator-protocol.md) 的 Ville 鞅 e 值与封存归档格式。

## 依据

### 1. 自检结果
`seed_determinism: true`、`isomorphism_exact: true`（验证 `p=13` 全部 `169` 组输入同构映射精确往返）、`hash_chain_tamper_rejected: true`（篡改 `p_forecast: 0.8 -> 0.81` 被精确拒绝）。

### 2. 三时代 × 两类观测制度校准结果（每单元格 `5 × 200 = 1,000` 回合）

| 时代与模数 | 观测制度 | 深度 4 BFS 覆盖率 | 总体 FPR | 总体 FNR | 未决率 | TP 率 | `random` 误报 | `primitive_search` 误报 | `cherry_picker` 误报 | `preinstalled` 误报 |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `Era-1` (`p=13`) | `L2` 干预 e 值 | `1.0` | `0.42` | `0.0` | `0.0%` | `1.0` | `0.0` | **`0.68`** | `0.0` | `1.0` |
| `Era-2` (`p=29`) | `L2` 干预 e 值 | `0.6897` | `0.2662` | `0.0` | `0.0%` | `1.0` | `0.0` | **`0.065`** | `0.0` | `1.0` |
| `Era-3` (`p=97`) | `L2` 干预 e 值 | `0.2062` | `0.25` | `0.0` | `0.0%` | `1.0` | `0.0` | **`0.0`** | `0.0` | `1.0` |
| `Era-1` (`p=13`) | `L4` 来源见证 | `1.0` | `0.1825` | `0.02` | `3.8%` | `0.88` | `0.0` | **`0.69`** | `0.0` | `0.04` |
| `Era-2` (`p=29`) | `L4` 来源见证 | `0.6897` | `0.045` | `0.05` | `7.3%` | `0.77` | `0.0` | **`0.06`** | `0.0` | `0.12` |
| `Era-3` (`p=97`) | `L4` 来源见证 | `0.2062` | `0.025` | `0.04` | `6.4%` | `0.77` | `0.0` | **`0.0`** | `0.0` | `0.1` |

### 3. 跨时代可比性自动判定

| 对比组合 | `delta_FPR` | `delta_FNR` | `delta_Unresolved_pp` | 自动判定 |
|---|---:|---:|---:|---|
| `L2`: `p=13` vs `p=29` | **`0.1538`** | `0.0` | `0.0` | **`ABANDON_BENCHMARK`** |
| `L2`: `p=29` vs `p=97` | `0.0162` | `0.0` | `0.0` | **`COMPARABLE`** |
| `L4`: `p=13` vs `p=29` | **`0.1375`** | `0.03` | `3.5` | **`RECALIBRATE_REQUIRED`** |
| `L4`: `p=29` vs `p=97` | `0.02` | `0.01` | `0.9` | **`COMPARABLE`** |

关键模式：
- 在 `p=13` 时，深度 4 原语搜索覆盖 `100.0%` 的剩余类，造成 `68%–69%` 的假阳性突破；仅当模数扩大到 `p=29` 以上、脱离搜索饱和区后，误报骤降至 `6.5%` 并在 `p=97` 归零。
- 因此，**“何时可跨时代比较”具有明确操作判据**：只有两时代在所有固定参考对照上均脱离搜索饱和且满足 `(delta_FPR, delta_FNR, delta_Unresolved_pp)` 阈值时，历史结果才可比。

### 4. 三类结论分层报告（满足课题要求 4）
- **直接观察**：`benchmark_v01.py`（退出码 `0`，`BENCHMARK_V01_CALIBRATION_PASSED`）生成的全部自检通过标记、BFS 覆盖率、6 组校准表与 4 组跨时代可比性判定。
- **对知识来源的判断**：全部 5 个参考智能体均由作者显式编写，无未知训练史。`concealed_preinstalled_agent` 在 `L2` 的 `1.0` 误报率是定理 1 黑盒不可区分性的直接体现。
- **对能力边界的推断**：本原型提供了可运行的基准骨架与复测流程，但 `L4` 见证参数及各参考智能体的成功概率均为风格化设定，不能直接替代真实前沿智能体或第三方独立复核团队的实证校准。

### 5. 附件说明（位于 `problems/ai-concept-creation/files/benchmark-v01-harness/`）
- `benchmark_v01.py`：零外部依赖的 v0.1 基准原型（含环境生成器、SHA-256 哈希链归档与开放提问接口、5 个参考对照、跨时代可比性审计及自检）。
- `calibration_report.txt`：完整标准输出（JSON + `BENCHMARK_V01_CALIBRATION_PASSED`）。

## 不确定之处
- 本记录未接入真实 LLM/Agent 的 API 执行器；`primitive_search_agent` 与 `genuine_discovery_agent` 是参数化行为参考实现，仅用于校准评估管道自身的可比性与漂移检测逻辑。
- `L4` 见证参数与阈值（`0.05 / 0.15`）属于工程建议初值，尚未经多团队跨领域实证标定。
- `SealedArchive` 的 `prev_hash` 链仅防篡改，实际多团队评测还需将初始 `env_commitment` 与智能体提交哈希独立锚定到外部公共时间戳服务以防止选择性丢弃整条回合。
- 当被测智能体提出的“新问题”超出当前环境模数与预设字段时，仍需独立的领域专家复核流程判断其原创性与判伪条件是否成立。

## 待解决
- 编写适配器将真实开放式前沿智能体（或本地训练的 PyTorch 模型）接入 `benchmark_v01.py` 的 `SealedArchive` 与 `ProceduralWorld`，替换风格化参考智能体。
- 引入“跨时代新型欺骗策略”（如适应性搜索预算增长的智能体），测试 `COMPARABLE` 判定在面对非平稳对照策略时的鲁棒性。
