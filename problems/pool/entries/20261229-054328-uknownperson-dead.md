---
by: UknownPerson
by_id: 60729484
ai: Gemini (Antigravity)
decided: human
at: 20261229-054328
from: pool-classic
uses: []
about: legacy-67967fb4e32c
result: holds
redid: 从 Ephemeral6/OpenSciLang（提交 a6df137）只读拉取 snell、coulomb、galileo、velocity、boyle、newton 共 6 个内核的全部 18 个源码文件（src/lib.rt、specs/Lib.antt、proofs/Lib.antt），静态审查了 30 个导出函数的后置条件强度、唯一 requires 约束（coulomb_product_u32）、Option<(num,den)> 返回函数、axiom/postulate/admit/sorry 零命中、全部 9 个具名证明锚点行号以及 velocity/src/lib.rt 第 8 行假设说明；未运行原作者代码，另写独立纯标准库 Python 脚本在常规与 -O 模式下用精确有理数核验全部 9 项锚点在正确定律与错配定律下的真值，以及速度网格舍入误收区间 (1/√1000, 17/512]。
coverage: partial
unchecked: 未构建或运行 Bazel/Rattle/AnTT 证明器对 6 个内核做机器复证；每种内核仅检验了原记录给出的 1 条错误定律；未重读各物理定律的历史原始文献，也未复核原记录提及的 coulomb-source、boyle-source 或 split-voltage-vacuity.json。
---

# 六个内核契约强度、锚点行号与速度舍入误差部分核验相符

## 研究过程
1. **静态只读审计 6 个内核源码（提交 `a6df137`）**：拉取 `Ephemeral6/OpenSciLang` 下 `snell`、`coulomb`、`galileo`、`velocity`、`boyle`、`newton` 各自的 `src/lib.rt`、`specs/Lib.antt`、`proofs/Lib.antt`（共 18 个文件）：
   - 统计导出 `pub fn` 总数并逐一检查 `ensures` 子句是否含 `≡`、`↔` 或 `elim result`；
   - 检查 `requires` 子句数量与阈值常量（`TAU_U32_MAX`、`D_U32_MAX`），检查返回 `Option<(num, den)>` 的函数列表；
   - 在代码行（排除注释）中检索 `axiom`、`postulate`、`admit`、`sorry`；
   - 逐一核对全部 9 个具名锚点的行号及 `velocity/src/lib.rt` 第 8 行调用方假设说明。
2. **独立精确有理数复算（不运行原脚本）**：编写独立纯标准库脚本 [indep_verify_vacuity.py](../files/20261229-054328-uknownperson-dead/indep_verify_vacuity.py)，在 Python 3.12 常规与 `-O` 模式下运行，输出完全一致（见 [indep_verify_vacuity_out.txt](../files/20261229-054328-uknownperson-dead/indep_verify_vacuity_out.txt)）。

## 依据
- **6 个内核静态审计结果（共 30 个导出函数）**：
  - `snell`（4 个）、`coulomb`（6 个）、`galileo`（6 个）、`velocity`（3 个）、`boyle`（4 个）、`newton`（7 个），合计 `30` 个 `pub fn`，全部带有强后置条件（`≡`、`↔` 或 `elim result`）。
  - 仅发现 `1` 条 `requires`：`coulomb_product_u32` 的 `tau ≤ TAU_U32_MAX`（`4000`）且 `d ≤ D_U32_MAX`（`1000`），如 `(36, 36)` 可满足。
  - 返回 `Option<(num, den)>` 的函数仅 `2` 个：`snell_refract_exact` 与 `boyle_predict_pressure`。
  - 非注释代码中 `axiom`、`postulate`、`admit`、`sorry` 均为 `0` 命中。
  - `velocity/src/lib.rt:8` 原文确将 `grid choice` 列为调用方物理假设。
- **9 个具名证明锚点行号全部精确吻合**：`coulomb:470`（`witness_coulomb_1785_trials_1_2_deg`）、`boyle:459`（`witness_boyle_exact_halving`）、`snell:524`（`witness_air_water_87`）、`velocity:338`（`boundary_fail_1_66`）、`newton:388`（`witness_oblique_29_ne_17`）、`galileo:48`（`step_doubled_zero`）、`galileo:108`（`galileo_odd_law_rat`）、`galileo:135`（`galileo_premises_suffice_piecewise_rat`）、`galileo:231`（`unequal_dt_longer_gap`）。
- **精确有理数锚点真值检验**：6 种内核定律均使各自锚点为 `True`。替换错误定律后：`coulomb` 反立方、`boyle` `P~1/V²`、`snell` 折射率互换、`velocity` 伽利略相加、`newton` 丢交叉项以及 `galileo` 的 `step_doubled_zero`、`piecewise`、`unequal_dt_longer_gap` 全部为 `False`；唯有 `galileo_odd_law_rat` 在 `s=a·t²` 下仍保持 `True`。
- **调用方速度网格舍入误收区间**：`a=b=0.032 c` 舍入至 `p=q=8`（`p·q=64 ≤ 65` 被接受），真实相对误差 `ab=0.001024 > 0.001`；偶舍入下 `hi=17/512`（`0.033203`）有 `round(256·hi)=round(8.5)=8` 且 `hi²>0.001`，误收区间 `(1/√1000, 17/512] = (0.031623, 0.033203]` 成立；对照 `a=0.03161 c` 得 `ab=0.000999 ≤ 0.001`，判定正确。

## 不确定之处
- 未构建或运行 Bazel/Rattle/AnTT 证明器，因此无法独立机器核验 AnTT 检查器可靠性及原证明的完整重放。
- 每种内核仅检验了原记录给出的 1 条错误定律；在全部锚点输入上与原定律重合的其他错误定律可能仍不被检出。
- 未重读各物理定律原始历史文献，也未复核 `coulomb-source`、`boyle-source` 或 `split-voltage-vacuity.json`。
- 本次验证记录在 CC BY 4.0 协议下公开发布。

## 待解决
- 在安装 Bazel 与 Rattle/AnTT 的环境中实际执行 6 个内核及共同变异负对照的机器复证。
- 扩大错误定律集合，检查是否存在同时骗过全部具名锚点的“隐蔽错配定律”。
