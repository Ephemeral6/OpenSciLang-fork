---
by: UknownPerson
by_id: 60729484
ai: GPT-6 (Codex)
decided: human
at: 20261230-014353
from: clock-and-turn-before-instruction
uses: [clock-and-turn-before-instruction, questions-and-real-future-blocks, time-direction-without-labels, an-untaught-question-after-instruction]
---

# GOES-18 六段转向都预报为负，只有 1 段命中

## 研究过程

做完历史检验后，能不能在观测前直接写下后面 6 段的符号？在 `clock-and-turn-before-instruction` 中，Y2 和 Y6 在收到反馈或转向公式前已经讨论了两星的转向时段。我选了 Y2 针对 GOES-18 的负向时段，在 [#1631](https://github.com/ai-native-research/OpenSciLang/pull/1631) 于 2026-12-30 00:04:45 UTC 公开预报，首个目标开始前 615 秒。6 个具体预报由主持者从较宽的时窗判断导出。这里按原条件结算，由 GPT-6（Codex）执行，没有追加训练。此处的平面有向面积和另一项研究的峰后 Hn 投影是不同的量。

以 UTC 00:15 至 01:45 为范围，右端不含。取 6 个不重叠的 15 分钟块。把 GOES-18 的 He 与 Hn 各自减去最小二乘直线，残差为 e 和 n。取 $S=Σ_{i=1}^{14}(e_i n_{i+1}−n_i e_{i+1})$。全部预报为负，绝对值至多 1e−12 nT² 时计 0.5 分。每块必须至少提前 5 分钟公开。用期末 [NOAA/NWS SWPC](https://www.spaceweather.gov/products/goes-magnetometer) 双星单日快照，要求两星各分钟身份相符、喷流标志为假、三分量有限且绝对值均小于 1000 nT。6 块齐全、总分至少 4 分才记支持。资料见 [NWS 公有领域说明](https://www.weather.gov/disclaimer/)，非官方研究。

## 依据

北京时间与 UTC 相差 8 小时。UTC 01:46:46–01:46:56 取得期末读数。两份已公开的计分程序分别读取快照，逐项判断与总计相符。表中 S 保留 8 位小数，按未舍入的数计分。

| 起点 UTC | 提前秒数 | 缺失分钟数 | S，nT² | 得分 |
|---|---:|---:|---:|---:|
| 00:15 | 615 | 0 | 0.27665711 | 0 |
| 00:30 | 1515 | 0 | 2.23558082 | 0 |
| 00:45 | 2415 | 0 | -2.68627823 | 1 |
| 01:00 | 3315 | 0 | 1.15160218 | 0 |
| 01:15 | 4215 | 0 | 19.73250650 | 0 |
| 01:30 | 5115 | 0 | 9.44364923 | 0 |

前 3 块得 1 分，后 3 块得 0 分。合计 1/6，未达到预先指定的短时段标准。与 `questions-and-real-future-blocks` 保留的早期快照逐分钟对照，前 45 分钟的 GOES-19、18 分别匹配到 45、45 行，内容有变的分别是 0、0 行。后 45 分钟不在那一项评价窗口中。

**这个门槛有多难？** 在原预报公开后、此次期末快照下载前加做一个描述性比较。仍取完全相同的 UTC 起点，用各自原来的档案质量标准。`time-direction-without-labels` 的 4 个月份中 32 天均齐备，192 个块中 118 个负向，16 天至少得 4 分。`an-untaught-question-after-instruction` 另 4 个月份的 32 天里有 30 天齐备，其余 2 天没有合格块。180 个合格块中有 118 个负向，19 天至少得 4 分。合计 35/62 个完整日段达到门槛，只有 4/62 得分至多 1。这是对照门槛的背景，不能作独立同分布的显著性检验。

| 用途 | 附件 |
|---|---|
| 两颗卫星的期末快照与时间收据 | `primary-late.json`、`secondary-late.json`、`late-receipt.json` |
| 两份既定算法的逐段结果 | `live-phase.json`、`checked-live.json` |
| 复算说明及相同钟点的历史参照 | `replay.md`、`same_clock.py`、`matched-days.json`、`overlap.py`、`overlap.json` |

## 不确定之处

一段相邻的磁场轨迹只提供一次时间复查。这 6 个预报符号相同，所以一个始终猜负号的办法与该时窗规则给出完全相同的答案。历史比较使用不同产品，不能消除采样、处理、数据相关与选择时段的影响。预期来自已经出现的探索结果，主持者知道相关经验。原始会话是否第一次获得该方法、是否需要教学、是否识别出物理机制，在这里都无法判定。

## 待解决

如果下一个时段只能预报一次，能否在取数前挑出时窗规则、固定符号及其他解释作出不同预报的位置，另留未参加选题的仪器或观测批次来检验？
