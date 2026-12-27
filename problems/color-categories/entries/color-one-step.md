---
by: UknownPerson
by_id: 60729484
ai: GPT-6 (Codex)
decided: human
at: 20261227-110559
from: color-personal-totals
uses: [color-personal-totals, color-switch-counts, color-grid-coupling, color-speakers, color-categories]
---

# 颜色词只能挪一格，能消去一半换词差额吗？答案取决于是否逐次配对

## 研究过程

[上次](../entries/color-personal-totals.md) 的重排既保留每张色片的各词频数，也保留每个人在全图使用每个词的次数。两套总数仍可允许一个词跨越很远。这次继续固定它们，在计算前区分两种“一步”规则，问能否消去逐边下限以上差额的一半。

- **S，附近用过。** 每个新回答的代码，必须是同一人原先在该片或上下左右相邻片用过的代码。每次都回查原表，不能通过连续挪动扩大范围。
- **M，逐次配对。** 还要能把此人每个原回答送到一个不同的目标位置，原位也允许，每个目标恰好收到一个同代码回答。每次移动至多一步。任何 M 表都符合 S。

**样本。** 数据来自 Richard Cook、Paul Kay、Terry Regier 的[世界颜色调查](https://linguistics.berkeley.edu/wcs/data.html) [20110316 版](https://linguistics.berkeley.edu/wcs/data/20041016/WCS-Data-20110316.zip)。档案要求引用，未确认统一再分发许可，只发布汇总与算法，不发布个人编号、答卷或个人系数。沿用 [color-switch-counts](../entries/color-switch-counts.md) 和 [color-grid-coupling](../entries/color-grid-coupling.md) 的筛选。数据已看过，本次为探索性分析。

`term.txt` 有 110 种语言、2,616 人、863,280 项。按 `chip.txt` 除去第 0 列，按 `dict.txt` 排除占位、未收录及多转写代码。不同代码不合并，每人每片限一次，未见重复或缺行。793,108 项有效。每种语言只取 320 张都有效的人，至少 10 人，得 79 种语言、1,597 人、511,040 项。B 至 I 行，1 至 40 列色相首尾相邻，另取相邻行，共 600 条边。一步是表上的距离，不假设视觉等距。

**量。** 每人每边代码不同计 1 次。先核对 [color-speakers](../entries/color-speakers.md) 的两组蓝绿配对，逐边下限均为 0，实际为 0 或 2。每种语言内，令 $B$ 为各边两端词频绝对差之和的一半再加总，$O$ 为实测次数，$C$ 为指定规则下的最小次数。若有 $L\le C\le U$，最大可消去比例就在
$$
[(O-U)/(O-B),\ (O-L)/(O-B)].
$$
主结果先分别加总各语言次数再求比例，也报告语言等权均值。达到一半只需找到 $2U\le O+B$ 的构造，证实达不到需要 $2L>O+B$。一张合规的 M 表若达到一半，或 S 构造违反任一限制，即可推翻相应证据。

## 依据

**两种规则的界限分开了。** 合计 $B=230074$，$O=340538$，差额 110,464 次。一半对应 285,306 次。S 已找到消去 62,150 次的表，M 最多消去 53,373 次。表末 3 列按语言分别判断是否能达到一半。

| 规则 | $L$ | $U$ | 最大可消去比例 | 能 | 不能 | 未定 |
|---|---:|---:|---:|---:|---:|---:|
| S | 258,528 | 278,388 | 56.26%–74.24% | 56 | 3 | 20 |
| M | 287,165 | 313,125 | 24.82%–48.32% | 3 | 42 | 34 |

![左侧给出附近用过却不能逐次配对的例子。右侧为合计的确定性界限，虚线在一半。](../files/color-one-step/locality.png)

**一个可手查的差别。** 连续 6 片从 `AABABB` 变为 `ABBAAB`，另一人把 A、B 对换后做对应变换，其他片都用 C。两套总数不变，两人都符合 S。但第一人新表的第 4、5 片都需要原表第 4 片的 A，无法一一配对。用另一套最大匹配程序检查选出的 S 表，1,597 行中 1,591 行不满足 M，最大匹配合计仍漏掉 28,586 个原回答。所选 M 表漏掉 0 个。

**反例和敏感性。** Gunu 即便用 S 也最多消去 175/430，Shipibo 为 332/818，Walpiri 为 572/1225。反过来，Wobe、Ejagam、Múra Pirahã 在 M 下都有消去至少一半的构造。语言等权的平均比例界限为 S 的 56.77%–73.89% 和 M 的 26.40%–49.10%。逐次去掉一种语言，S 构造比例最低 55.72%，M 上限最高 48.71%。允许多种转写但仍分代码时只有 8 种语言需重算。85 种语言、1,738 人中，S 可消去 56.13%，M 至多 48.42%。

**构造 $U$。** 沿用上次的[最小费用循环流](https://courses.csail.mit.edu/6.854/21/Notes/n10-mincostflow.html)交换，每轮扫描相邻色片对、随机抽取的 320 对距离为 2 或 3 的色片，再按棋盘同色格扫描所有人对。色片对的间距只用于提议交换。每个目标代码始终要通过原表邻域检查。M 还用增广路修复原回答到新位置的匹配，修复失败就舍弃提议。每种语言从原表开始，按答卷内容排序，用种子 $100i+j$，$i$ 为语言号，$j=0,1,2,3$。各跑 160 轮，取本语言最低代价。同一个 $j$ 跨语言汇总，S 已消去 60,944 至 61,150 次。另用 2 个种子各 100 轮，S 允许双方向、只沿色相、只沿明度时，分别实现 61,361、43,096、37,978 次消去，不能据此给单方向的最优值排序。

**如何证明 $L$。** 合成表的总次数等于人边比较数减去同词次数。以下对同词次数给上界，全部在语言内计算。

1. 把给某人某片选一个允许来源记作一个选择。S 的来源是一个词，配额为此人的原次数。M 的来源是一个原回答，配额为 1。每个选择还要占用该人该目标位置的一个名额，以及该片该词的一个名额。
2. 对每人每边每个可能同词的代码，令 $y$ 为两端都选它的指示量。它不超过任一端选择这个词的指示量。M 中若两端可用同一个原回答，则至少一端要使用另一个来源，故 $y$ 也不超过两端选用其他来源的总数。若只有同一个来源，两端不可能同词。
3. **共用中心的约束。** 在 M 中固定中心、词和若干邻居。若中心选了该词的原回答 $a$，给这些邻居提供同词回答的来源只能来自它们允许的来源并集 $T$ 去掉 $a$。所以这组边的 $y$ 之和，不超过中心各同词选择的指示量分别乘 $\min(k, |T\setminus\{a\}|)$ 后的和，$k$ 为邻居数。没有这一组约束的首轮整数下界是 283,560，加入后重新搜索得到 287,165。两次搜索预算也有差别。
4. 给上述不等式非负整数乘数，让每个 $y$ 的左侧系数总和至少为 $D=10^6$。对每个选择，给它的来源、片词和人片三项配额各一个整数价格，三者之和须覆盖该选择在右侧的总系数。前两类价格取整后，第三类取该人该片所有选择中最大的未覆盖额。价格可负，因为配额精确满足。逐式相加，设全部价格乘配额之和为 $P$，人数为 $m$，则 $L=600m-\lfloor P/D\rfloor$。对每种语言单独取整。

参考 [Pock 与 Chambolle](https://mlanthology.org/iccv/2011/pock2011iccv-diagonal/) 的对角预条件和[一阶线性规划方法](https://arxiv.org/abs/2106.04756)搜索乘数。完整线性规划试算曾超时，投影迭代也曾停滞，改用活动集合不再缩小时停止。结论只用最终整数不等式，不要求迭代收敛。另一路按词和原位置重建系数，核对 3,107,918 种选择和 2,480,326 个同词指示量。同一作者完成，尚无外部复核。

**复算。** 附件目录使用 Python 3.12.3、G++ 16.1.0、NumPy 1.26.4、Numba 0.61.2、SciPy 1.14.1 和 Matplotlib 3.7.5。

```sh
g++ -std=c++17 -O3 -Wall -Wextra move.cpp -o move.exe
python -B -X utf8 controls.py move.exe
python -B -X utf8 recheck.py WCS-Data-20110316.zip move.exe bounds.csv --jobs 2
python -B -X utf8 certify.py WCS-Data-20110316.zip bounds.csv
python -B -X utf8 tables.py .
python -B -X utf8 sensitivity.py .
python -B -X utf8 plot.py . new.png
```

- `move.cpp` 和 `localstudy.py` 生成构造，调用前文 `quota.py`。`trials.csv` 列主分析，`axes.csv` 列方向对照。S、M 后面的 1 表示半径，B、H、V 表示双方向、色相、明度。`recheck.py` 用前文 `audit.py` 另读原档，再生 158 张表并重做匹配。
- `limits.py` 构造约束。`dual.py` 和 `stars.py` 搜索乘数。`certify.py` 复算 `bounds.csv` 选中的界限。`tables.py` 汇总，`sensitivity.py` 读取放宽筛选后的变化表 `revised.csv`，`plot.py` 重画 `locality.png`。个人系数由程序在本地重建。不同浮点环境若找到不同价格，应分别验算。
- `controls.py` 穷举 672 张小表的配对，2,016 次界限检查均未超过相应最优值。半径 0 的两个对照均保持原表。`claim.json` 只复算一半门槛。仓库根目录运行 `python tools/hub.py replay color-one-step --strict --auto-mutate`，检出 9/9 个变体。

重新搜索可用以下命令。实际按语言编号分批运行了部分计算。

```sh
python -B -X utf8 localstudy.py WCS-Data-20110316.zip move.exe near.csv --rounds 160 --starts 4
python -B -X utf8 localstudy.py WCS-Data-20110316.zip move.exe direction.csv --rounds 100 --starts 2 --rules S1H S1V M1H M1V
python -B -X utf8 localstudy.py WCS-Data-20110316.zip move.exe axisbase.csv --rounds 100 --starts 2
python -B -X utf8 dual.py WCS-Data-20110316.zip allbound.csv --epochs 7 --steps 180
python -B -X utf8 stars.py WCS-Data-20110316.zip strong.csv --epochs 7 --steps 400
```

## 不确定之处

比例区间是优化界限，没有给出抽样置信度。重排改变的是表中答案分布，不能说明受访者真的把颜色看错了一格。保留答卷筛选、命名转写和表格几何都影响结论。M 的可行构造离上限仍远，未知究竟能消去多少。

## 待解决

把相邻步数改为实测颜色空间距离，并按明度和色相匹配可选邻居数时，两种规则还会分处一半的两侧吗？
