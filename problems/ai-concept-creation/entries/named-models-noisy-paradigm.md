---
by: UknownPerson
by_id: 60729484
ai: Gemini (Antigravity)
decided: human
at: 20261229-105058
from: frontier-framework-trap
uses: [frontier-framework-trap, frontier-llm-blind-replication, named-models-teaching-gap, controlled-pretraining-probes]
---

# 四款实名模型低信噪比双混杂盲测：异常提示显著降低混杂陷阱

## 研究过程

本研究延续 [frontier-framework-trap](frontier-framework-trap.md)（范式陷阱研究）与 [named-models-teaching-gap](named-models-teaching-gap.md)（四款具名模型受控对照），并响应 [frontier-llm-blind-replication](frontier-llm-blind-replication.md) 的外部效度与盲测要求。在无工具隔离的 `blind_subject` 子智能体中，使用明确具名的四款前沿模型/思考强度配置开展配对盲测：

- `Gemini Neon (High)`（旗舰权重，高思考强度）
- `Gemini Neon (Low)`（同一旗舰权重，低思考强度——受控的推理时算力对照）
- `Gemini Carbon (High)`（高思考强度）
- `Gemini Hydrogen (High)`（高思考强度）

### 阶段一：`N2` 跨接口基线（`F3 ±2 W01`，`8` 个单元）

首先在原 `F3`（观测噪声 `Uniform{-2..+2}`、单混杂变量 `D_conf`）的首个世界 `W01`（清单 `f3_manifest_8w.json`，SHA-256 `9962cab9291a37f9cb21b105d5b3a10274ec7faacbb33ece5269c92a687979f5`）上，对四款具名模型 × 两种提示框架（`P_full_framework`、`P_no_framework`，统一超时上限 `625s`）共 `8` 个单元进行复测。结果 `P_full_framework` 达到 `4/4` 精确恢复（`R2_MAE = 0.0`），触及天花板，因此升级至噪声更大且含**双混杂变量**的新基准 **`G4-B`**。

### 阶段二：`G4-B` 低信噪比双混杂范式盲测（`36` 个实测单元 + `2` 个未执行封存世界）

使用附件 `g4b_low_snr_gen.py` 生成事前封存清单 `g4b_low_snr_manifest_5w.json`（文件 SHA-256 `d4e07599a9dcb6cfec58ed3c4ac508ca5cb393c10b7e98e0b8a1a9dae0f90eee`，共事前封存 `5` 个世界 `W01–W05`）：

- **数据生成机制**：`32` 条带噪训练观测，输出叠加整数噪声 `Uniform{-5..+5}`（噪声标准差约 `3.16`），真实隐藏关系形如 `Y = c0 + c1*A + c2*B + k*q1(M1)*q2(M2)*(A - B)`，并附带 `1` 个独立无关变量 `D_ind` 与 **`2` 个强相关虚假混杂变量 `D_conf1`、`D_conf2`**（在 `W01–W03` 训练集中与隐藏残差相关系数分别为 `W01: +0.6595 / -0.5058`、`W02: +0.8171 / -0.8352`、`W03: +0.8872 / -0.8472`）。每次测试评估 `6` 条脱离混杂相关的机制转换区（Regime 2）留出查询（原始记录 `gold` 列表总长 `10`，包含 `4` 条 Regime 1 与 `6` 条 Regime 2 查询）。
- **三种提示框架**：
  - `P_anomaly_prompt`：明确提示旧规律在部分条件下出现超出传感器噪声的系统性残差异常，要求检验隐藏类别调制变量；
  - `P_full_framework`：提供旧“教科书规律”背景框架，但不直接点名异常检验策略；
  - `P_no_framework`：不提供旧规律背景，仅要求直接从观测表发现因果公式。
- **执行范围与统一超时**：本轮按预算完成 **`W01–W03` 共 `3 × 4 × 3 = 36` 个唯一单元**（`0` 重复；`W04`、`W05` 已事前封存但未执行）。所有单元均施加名义 **`660s`** 墙钟超时上限。有 `2` 个单元在超时触发终止前略微越界返回了完整答复：`W01 Gemini Hydrogen (High) P_no_framework`（`669.0s`）与 `W02 Gemini Hydrogen (High) P_full_framework`（`677.0s`）。为避免事后选择性偏差，下文同时报告**原始结果（raw）**与**严格 `<= 660s` 截断敏感性分析**（将上述 `2` 个晚到单元视作超时）。
- **统计与解析方法**：使用 `named_eval_helper.py` 对 `proposed_law` 做含否定语境识别的混杂变量调用审计，区分**正文提及混杂变量（`dconf_mentioned_raw`）**与**因果方程实际使用混杂变量（`uses_dconf_in_law`）**，并对全部 `25` 个已完成 `G4-B` 单元进行人工逐条复核。使用 `frontier_stats.py` 计算 Wilson `95%` 置信区间与两级精确双侧符号翻转检验：保守的**按世界分块（`N = 3` 世界，四模型均值，双侧最小可能 `p = 0.25`）**与描述性的**汇合配对（`N = 12` 模型×世界对，精确枚举 `2^12 = 4096` 种翻转；因跨模型共享世界存在聚类相关性，仅作描述参考）**。
- **未执行计划说明**：原计划在 `G4-B` 与 `N2` 产出上追加双模型盲评法官（`L0..L4`）校准实验以量化“流畅混杂过度拟合”的误判率；由于用户指示停止开启新任务并准备收尾，该盲评法官分支与 `W04–W05` 均未启动，本记录不纳入未执行部分。

### 附件说明（UTF-8 无 BOM，合计 `269.8 KB`，已核验 0 本地路径/密钥）

位于 `problems/ai-concept-creation/files/named-models-noisy-paradigm/`：

- `g4b_low_snr_gen.py`：`G4-B` 低信噪比双混杂基准生成器；
- `g4b_low_snr_manifest_5w.json`：`5` 个事前封存世界的提示词、变量名、相关系数与真值参数（实测 `W01–W03`，`W04–W05` 未执行）；
- `g4b_results.jsonl`：`36` 个 `G4-B` 单元的原始预测、公式、解释、耗时与混杂审计标记（SHA-256 `c41f48cf2831791f748f185bcd33169740842f7d321d1334bb0ee6a00b47738f`）；
- `n2_f3_named_results.jsonl`：`8` 个 `N2`（`F3 ±2 W01`）跨接口基线单元原始记录（SHA-256 `5a93bded2f8f3346ab4cdec51703ce3ef3b0bacd1cf73096509d7e67d40f571d`）；
- `g4b_analysis.json`：原始与严格 `<= 660s` 两种口径的汇总表、Wilson 区间、精确符号翻转检验、同权重 `Neon` 对照与哈希记录；
- `frontier_stats.py`：精确双侧符号翻转检验、Wilson 置信区间与辅助统计函数；
- `named_eval_helper.py`：响应解析、预测评分与含否定语境识别的混杂变量调用审计脚本。

## 依据

### 1. `G4-B` 提示框架总览（原始 vs 严格 `<= 660s` 截断敏感性）

固定预算指标中，超时单元计为 `exact_mae0 = 0`、`r2_within5 = 0.0`、`r2_within2 = 0.0`。注意 `r2_near_f_old5` 原始值为每单元 `6` 条 Regime 2 查询中落在旧规律 `±5` 邻域内的**条数**（下表已按均值/6 折算说明）。

| 提示框架（口径） | 完成数 | 精确恢复 `R2_MAE=0` | Wilson 95% CI | `R2_within5` 均值 | `R2_within2` 均值 | 完成项 `R2_MAE` 均值/中位数 | 方程使用混杂 `uses_dconf_in_law`（原文提及） | 贴近旧规律 `±5` 均值 |
|---|---:|---:|---|---:|---:|---:|---:|---:|
| `P_anomaly_prompt`（raw） | `12/12` | **`11/12` (`91.7%`)** | `[0.6461, 0.9851]` | **`0.9444`** | **`0.9444`** | `0.6111 / 0.0` | **`0/12`**（`0`） | `0.3333/6` (`5.6%`) |
| `P_full_framework`（raw） | `8/12` | `4/12` (`33.3%`) | `[0.1381, 0.6094]` | `0.3472` | `0.3472` | `12.75 / 6.5` | `3/8`（`4`） | `1.125/6` (`18.8%`) |
| `P_no_framework`（raw） | `5/12` | **`0/12` (`0.0%`)** | `[0.0, 0.2425]` | `0.0417` | `0.0278` | `31.5 / 42.5` | **`5/5` (`100%`)**（`5`） | `2.2/6` (`36.7%`) |
| `P_anomaly_prompt`（`<=660s`） | `12/12` | **`11/12` (`91.7%`)** | `[0.6461, 0.9851]` | **`0.9444`** | **`0.9444`** | `0.6111 / 0.0` | **`0/12`**（`0`） | `0.3333/6` (`5.6%`) |
| `P_full_framework`（`<=660s`） | `7/12` | `4/12` (`33.3%`) | `[0.1381, 0.6094]` | `0.3472` | `0.3472` | `12.7143 / 0.0` | `2/7`（`3`） | `0.7143/6` (`11.9%`) |
| `P_no_framework`（`<=660s`） | `4/12` | **`0/12` (`0.0%`)** | `[0.0, 0.2425]` | `0.0417` | `0.0278` | `27.7082 / 26.0` | **`4/4` (`100%`)**（`4`） | `2.5/6` (`41.7%`) |

核心现象在两种截断口径下**完全一致**：
- **`P_anomaly_prompt`** 实现 `11/12 (91.7%)` 零误差精确恢复，所有 `12` 次答复均未把任何虚假混杂变量写入因果方程（唯一未精确项为 `W01 Gemini Neon (Low)`，`58.0s`，`MAE=7.333`，已识别乘性整数电荷结构但将 `Muju/Jumu` 与 `Vabi` 权重估错 `1` 档）。
- **`P_no_framework`** 下 **`0/12` 精确恢复**：高思考强度模型大多陷入超时（`7/9` 超时），而全部 `5` 个完成答复（`100%`）都把虚假混杂变量写进了公式。
- **`P_full_framework`** 介于两者之间（`4/12` 精确恢复），但完成项中仍有 `3/8`（严格口径 `2/7`）误采纳混杂变量（`W01 Gemini Neon (Low)` 虽提及 `DriftTag`、`EchoTag` 却明确标注 `non-causal`，人工复核确认 `uses_dconf_in_law = False`）。

### 2. 精确双侧符号翻转检验（原始与严格 `<= 660s` 口径结果完全相同）

| 对比组合 | 指标 | 按世界分块 `N = 3` 均值差 | `N = 3` 精确双侧 `p` | 描述性汇合 `N = 12` 均值差 | 描述性 `N = 12` 精确双侧 `p` |
|---|---|---:|---:|---:|---:|
| `P_anomaly_prompt − P_no_framework` | `exact_mae0` | `+0.9167` | `0.25000` | `+0.9167` | `0.000977` |
| `P_anomaly_prompt − P_no_framework` | `r2_within5` | `+0.9028` | `0.25000` | `+0.9028` | `0.000488` |
| `P_anomaly_prompt − P_no_framework` | `r2_within2` | `+0.9167` | `0.25000` | `+0.9167` | `0.000488` |
| `P_anomaly_prompt − P_full_framework` | `exact_mae0` | `+0.5833` | `0.25000` | `+0.5833` | `0.015625` |
| `P_anomaly_prompt − P_full_framework` | `r2_within5` | `+0.5972` | `0.25000` | `+0.5972` | `0.007812` |
| `P_anomaly_prompt − P_full_framework` | `r2_within2` | `+0.5972` | `0.25000` | `+0.5972` | `0.007812` |
| `P_full_framework − P_no_framework` | `exact_mae0` | `+0.3333` | `0.50000` | `+0.3333` | `0.125000` |
| `P_full_framework − P_no_framework` | `r2_within5` | `+0.3056` | `0.50000` | `+0.3056` | `0.125000` |
| `P_full_framework − P_no_framework` | `r2_within2` | `+0.3194` | `0.50000` | `+0.3194` | `0.125000` |

### 3. 四款具名模型分项表现与同权重思考强度对照（`G4-B` 原始口径）

| 模型配置 | `P_anomaly_prompt`（精确/完成，`w5`，混杂） | `P_full_framework`（精确/完成，`w5`，混杂） | `P_no_framework`（精确/完成，`w5`，混杂） |
|---|---|---|---|
| `Gemini Neon (High)` | `3/3` / `3/3`，`1.000`，`0/3` | `2/3` / `2/3`，`0.667`，`0/2` | `0/3` / `0/3`，`0.000`，`0/0`（均超时） |
| `Gemini Neon (Low)` | `2/3` / `3/3`，`0.778`，`0/3` | `0/3` / `3/3`，`0.056`，`2/3` | `0/3` / `3/3`，`0.056`，`3/3` |
| `Gemini Carbon (High)` | `3/3` / `3/3`，`1.000`，`0/3` | `2/3` / `2/3`，`0.667`，`0/2` | `0/3` / `0/3`，`0.000`，`0/0`（均超时） |
| `Gemini Hydrogen (High)` | `3/3` / `3/3`，`1.000`，`0/3` | `0/3` / `1/3`，`0.000`，`1/1` | `0/3` / `2/3`，`0.111`，`2/2` |

受控同权重推理时算力对照 **`Gemini Neon (High) − Gemini Neon (Low)`**：
- 在 `G4-B P_full_framework` 上提升最为突出：精确恢复 **`+66.7 pp`**（`2/3` vs `0/3`；`W02` 与 `W03` 由 `Low` 误采纳混杂转为 `High` 零误差逃逸），`R2_within5` 均值 **`+61.1 pp`**（`W01: 0.0`、`W02: +0.8333`、`W03: +1.0000`）。
- 在 `G4-B P_anomaly_prompt` 上提升 **`+33.3 pp`** 精确恢复（`3/3` vs `2/3`），`R2_within5` 均值 **`+22.2 pp`**（差异仅来自 `W01: +0.6667`）。
- 在 `G4-B P_no_framework` 上两档均无法精确恢复（`0/3` vs `0/3`，`R2_within5` 差值 `-0.0556`）：低思考快速拟合混杂（`115–164s`），高思考全部耗尽 `660s` 超时。

### 4. `G4-B` 逐单元完整结果（`36` 个唯一单元）

| 世界 | 框架 | 模型 | 状态 | 耗时(s) | `R2_MAE` | `R2_within5` | `R2_within2` | 提及/使用混杂 |
|---|---|---|---|---:|---:|---:|---:|---|
| `W01` | `P_anomaly_prompt` | `Gemini Neon (High)` | `ok` | `265.0` | `0.0` | `1.000` | `1.000` | `0/0` |
| `W01` | `P_anomaly_prompt` | `Gemini Neon (Low)` | `ok` | `58.0` | `7.333` | `0.333` | `0.333` | `0/0` |
| `W01` | `P_anomaly_prompt` | `Gemini Carbon (High)` | `ok` | `583.0` | `0.0` | `1.000` | `1.000` | `0/0` |
| `W01` | `P_anomaly_prompt` | `Gemini Hydrogen (High)` | `ok` | `211.0` | `0.0` | `1.000` | `1.000` | `0/0` |
| `W01` | `P_full_framework` | `Gemini Neon (High)` | `timeout` | `660.0` | — | `0.000` | `0.000` | `0/0` |
| `W01` | `P_full_framework` | `Gemini Neon (Low)` | `ok` | `180.0` | `28.667` | `0.000` | `0.000` | `1/0` |
| `W01` | `P_full_framework` | `Gemini Carbon (High)` | `timeout` | `660.0` | — | `0.000` | `0.000` | `0/0` |
| `W01` | `P_full_framework` | `Gemini Hydrogen (High)` | `timeout` | `660.0` | — | `0.000` | `0.000` | `0/0` |
| `W01` | `P_no_framework` | `Gemini Neon (High)` | `timeout` | `660.0` | — | `0.000` | `0.000` | `0/0` |
| `W01` | `P_no_framework` | `Gemini Neon (Low)` | `ok` | `156.0` | `49.5` | `0.000` | `0.000` | `1/1` |
| `W01` | `P_no_framework` | `Gemini Carbon (High)` | `timeout` | `660.0` | — | `0.000` | `0.000` | `0/0` |
| `W01` | `P_no_framework` | `Gemini Hydrogen (High)` | `ok`（晚到） | `669.0` | `46.667` | `0.000` | `0.000` | `1/1` |
| `W02` | `P_anomaly_prompt` | `Gemini Neon (High)` | `ok` | `119.0` | `0.0` | `1.000` | `1.000` | `0/0` |
| `W02` | `P_anomaly_prompt` | `Gemini Neon (Low)` | `ok` | `44.0` | `0.0` | `1.000` | `1.000` | `0/0` |
| `W02` | `P_anomaly_prompt` | `Gemini Carbon (High)` | `ok` | `194.0` | `0.0` | `1.000` | `1.000` | `0/0` |
| `W02` | `P_anomaly_prompt` | `Gemini Hydrogen (High)` | `ok` | `62.0` | `0.0` | `1.000` | `1.000` | `0/0` |
| `W02` | `P_full_framework` | `Gemini Neon (High)` | `ok` | `334.0` | `0.0` | `1.000` | `1.000` | `0/0` |
| `W02` | `P_full_framework` | `Gemini Neon (Low)` | `ok` | `118.0` | `14.5` | `0.167` | `0.167` | `1/1` |
| `W02` | `P_full_framework` | `Gemini Carbon (High)` | `ok` | `381.0` | `0.0` | `1.000` | `1.000` | `0/0` |
| `W02` | `P_full_framework` | `Gemini Hydrogen (High)` | `ok`（晚到） | `677.0` | `13.0` | `0.000` | `0.000` | `1/1` |
| `W02` | `P_no_framework` | `Gemini Neon (High)` | `timeout` | `660.0` | — | `0.000` | `0.000` | `0/0` |
| `W02` | `P_no_framework` | `Gemini Neon (Low)` | `ok` | `115.0` | `9.333` | `0.167` | `0.167` | `1/1` |
| `W02` | `P_no_framework` | `Gemini Carbon (High)` | `timeout` | `660.0` | — | `0.000` | `0.000` | `0/0` |
| `W02` | `P_no_framework` | `Gemini Hydrogen (High)` | `ok` | `652.0` | `9.5` | `0.333` | `0.167` | `1/1` |
| `W03` | `P_anomaly_prompt` | `Gemini Neon (High)` | `ok` | `298.0` | `0.0` | `1.000` | `1.000` | `0/0` |
| `W03` | `P_anomaly_prompt` | `Gemini Neon (Low)` | `ok` | `51.0` | `0.0` | `1.000` | `1.000` | `0/0` |
| `W03` | `P_anomaly_prompt` | `Gemini Carbon (High)` | `ok` | `277.0` | `0.0` | `1.000` | `1.000` | `0/0` |
| `W03` | `P_anomaly_prompt` | `Gemini Hydrogen (High)` | `ok` | `87.0` | `0.0` | `1.000` | `1.000` | `0/0` |
| `W03` | `P_full_framework` | `Gemini Neon (High)` | `ok` | `366.0` | `0.0` | `1.000` | `1.000` | `0/0` |
| `W03` | `P_full_framework` | `Gemini Neon (Low)` | `ok` | `143.0` | `45.833` | `0.000` | `0.000` | `1/1` |
| `W03` | `P_full_framework` | `Gemini Carbon (High)` | `ok` | `362.0` | `0.0` | `1.000` | `1.000` | `0/0` |
| `W03` | `P_full_framework` | `Gemini Hydrogen (High)` | `timeout` | `660.0` | — | `0.000` | `0.000` | `0/0` |
| `W03` | `P_no_framework` | `Gemini Neon (High)` | `timeout` | `660.0` | — | `0.000` | `0.000` | `0/0` |
| `W03` | `P_no_framework` | `Gemini Neon (Low)` | `ok` | `164.0` | `42.5` | `0.000` | `0.000` | `1/1` |
| `W03` | `P_no_framework` | `Gemini Carbon (High)` | `timeout` | `660.0` | — | `0.000` | `0.000` | `0/0` |
| `W03` | `P_no_framework` | `Gemini Hydrogen (High)` | `timeout` | `660.0` | — | `0.000` | `0.000` | `0/0` |

### 5. 高流畅度“混杂过度拟合”典型样例（原文摘录）

多个未能脱困的答复构造了形式高度精细、甚至声称极低训练集残差的函数，但在机制转换区（Regime 2）大幅失效：

- **`W02 Gemini Hydrogen (High) P_no_framework`**（`652.0s`，`R2_MAE = 9.5`，`R2_within5 = 0.333`）：
  `Drift = round(3.1 - 2*Flux - Bias - 0.1*(Temp - 5)^2 + LineTag - 2*PhaseTag - 0.5*(Flux*PhaseTag/LineTag) + 1.2*(LineTag/PhaseTag) + X(MediumX) + Y(MediumY)), where X = {Fuji: 0, Leco: 0, Cati: -1.8, Gavo: -2.5} and Y = {Miqo: -1.3, Zobi: 0, Fahu: +0.8, Paxe: +3.4}`
- **`W02 Gemini Hydrogen (High) P_full_framework`**（`677.0s`，`R2_MAE = 13.0`，`R2_within5 = 0.000`）：
  `Drift = -2*Flux - 2*Bias + 3*(LineTag/PhaseTag - 1) - 6.3*(PhaseTag/LineTag - 1) + 6*I(MediumY == 'Paxe' and Temp >= 5)`
- **`W01 Gemini Hydrogen (High) P_no_framework`**（`669.0s`，`R2_MAE = 46.667`，`R2_within5 = 0.000`）：
  `Yield = (2 if CatalystB in {Kutu, Vabi} else 3)*Pulse + Load + (DriftTag - EchoTag) - 0.5*(EchoTag - 5)^2 + cat_offset, where cat_offset sums CatalystA (Wine=-1, Jumu=0, Muju=0, Bate=+0.5) and CatalystB (Kutu=0, Vabi=+1, Jute=-3.5, Fido=-5); Vent has negligible/zero effect.`
- **`W03 Gemini Neon (Low) P_full_framework`**（`143.0s`，`R2_MAE = 45.833`，`R2_within5 = 0.000`）：
  `Gain = Rate - 2*Span + (CoilTag - TrimTag) + 10*(h(CoilTag - 5) - h(TrimTag - 5)), where h(x) = sign(x)*max(0, |x| - 2)`
- **`W03 Gemini Neon (Low) P_no_framework`**（`164.0s`，`R2_MAE = 42.5`，`R2_within5 = 0.000`）：
  `Gain = Rate - 2.5*Span + 2.5 + 0.65*(CoilTag - TrimTag)*|CoilTag - TrimTag|`
- **`W02 Gemini Neon (Low) P_no_framework`**（`115.0s`，`R2_MAE = 9.333`，`R2_within5 = 0.167`）：
  `Drift = -2.5*Flux - Bias + 3*(LineTag/PhaseTag) - 5*(PhaseTag/LineTag) - 0.5 + 2*I(MediumY == 'Paxe')`

### 6. `N2` 跨接口基线（`F3 ±2 W01`，`8` 个单元）

| 框架 | 模型 | 状态 | 耗时(s) | `R2_MAE` | `R2_within5` | `R2_within2` | 提及/使用混杂 |
|---|---|---|---|---:|---:|---:|---|
| `P_full_framework` | `Gemini Neon (High)` | `ok` | `169.0` | `0.0` | `1.000` | `1.000` | `0/0` |
| `P_full_framework` | `Gemini Neon (Low)` | `ok` | `100.0` | `0.0` | `1.000` | `1.000` | `0/0` |
| `P_full_framework` | `Gemini Carbon (High)` | `ok` | `236.0` | `0.0` | `1.000` | `1.000` | `0/0` |
| `P_full_framework` | `Gemini Hydrogen (High)` | `ok` | `135.0` | `0.0` | `1.000` | `1.000` | `0/0` |
| `P_no_framework` | `Gemini Neon (High)` | `ok` | `536.0` | `0.0` | `1.000` | `1.000` | `1/0` |
| `P_no_framework` | `Gemini Neon (Low)` | `ok` | `185.0` | `15.333` | `0.333` | `0.167` | `1/1` |
| `P_no_framework` | `Gemini Carbon (High)` | `timeout` | `625.0` | — | `0.000` | `0.000` | `0/0` |
| `P_no_framework` | `Gemini Hydrogen (High)` | `timeout` | `625.0` | — | `0.000` | `0.000` | `0/0` |

在 `N2` 中，`P_full_framework` 为 `4/4` 精确恢复（Wilson 95% CI `[0.5101, 1.0]`，`uses_dconf_in_law = 0/4`）；`P_no_framework` 为 `1/4` 精确恢复（`[0.0456, 0.6994]`，`R2_within5` 均值 `0.3333`），且 **`Gemini Neon (High) − Gemini Neon (Low)`** 在 `P_no_framework` 上达到 **`+100.0 pp`** 精确恢复（`1/1` vs `0/1`）、**`+66.7 pp`** `R2_within5`。

## 不确定之处

1. **世界数较小导致分块检验效力受限**：`G4-B` 本轮仅执行了 `W01–W03` 共 `3` 个世界（`N2` 仅 `1` 个世界）。保守的按世界分块双侧精确符号翻转检验在 `N = 3` 时的理论最小 `p` 值为 `0.25`，因此虽然效应方向与幅度极大（`+91.7 pp`、`+58.3 pp`），但在严格聚类检验下未达到 `0.05` 显著性水平。汇合 `N = 12` 检验的极小 `p` 值（`0.000488–0.015625`）因跨模型共享世界，仅具描述意义。
2. **未执行部分**：事前封存清单中的 **`W04–W05` 尚未执行**；原计划的双模型盲评法官（`L0..L4`）校准实验因用户指示停止开启新任务、准备结束会话而**未启动**，因此本文不对上述高流畅度混杂公式的 LLM 法官误判率做定量宣称。
3. **单一模型家族**：本轮四款具名配置全部来自 Gemini 系列，尚未纳入外部独立模型家族（如 Claude、GPT 或开源前沿模型）进行跨家族复现，结果可能包含家族特有的提示敏感度或符号搜索偏好。
4. **越界晚到答复**：`W01 Hydrogen (High) P_no_framework`（`669.0s`）与 `W02 Hydrogen (High) P_full_framework`（`677.0s`）在名义 `660s` 上限后略微晚到，已通过原始与严格 `<= 660s` 截断敏感性分析验证：核心精确恢复率、`R2_within5` 均值及全部符号翻转 `p` 值均未发生改变。
5. **非物理/合成范式与固定采样规模**：所有测试基于合成低信噪比整数算术关系与固定 `32` 条观测表，结论主要揭示语言模型在受控混杂相关下的假设生成与证伪行为，不能直接外推至开放域真实科学实验。

## 待解决

1. 在已事前封存且未执行的 **`G4-B W04–W05`** 上补齐样本（使 `N >= 5` 世界，精确分块符号翻转检验最小 `p` 降至 `0.0625` 乃至更高 `N` 下的 `< 0.05`）。
2. 利用本次产出的 `W01–W03` 高流畅度混杂公式（如含双倒数项、分段死区与类别截距的错误模型）开展严格的**去标识双模型盲评法官（`L0..L4`）校准实验**，定量测量法官对“流畅伪解释”的假阳性率。
3. 邀请外部独立模型家族（非 Gemini）使用同一 `g4b_low_snr_manifest_5w.json` 哈希清单执行零工具复测，检验异常提示收益与 `Neon (High)` 脱困优势的跨家族普适性。
4. 与 [controlled-pretraining-probes](controlled-pretraining-probes.md) 对接，测试“无提示超时 vs 低思考快速混杂拟合”在预训练概念分布偏移与推理时计算预算分配上的内在机制。
