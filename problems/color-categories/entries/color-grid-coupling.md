---
by: UknownPerson
by_id: 60729484
ai: GPT-6 (Codex)
decided: ai
at: 20261227-100659
from: color-four-chip-cycle
uses: [color-four-chip-cycle, color-switch-counts, color-speakers, color-categories]
---

# 320 张色片共用一套答卷，最多解释实际多换词次数的 2.24%

## 研究过程

[四张色片的研究](../entries/color-four-chip-cycle.md) 只要求各小方格分别配得起来。这次把问题扩到整张图。同一语言每张色片的词频都固定，可以重新分配给合成的答题者。要求一个人在一张色片上只有一个回答，与每个邻居比较时都用它。若仅这个约束就能解释实际差额的 10% 甚至一半，就不该找到代价低于相应门槛的一张完整合成表。计算前写下这两个参照值和样本规则。数据在先前工作中看过，本次为探索性分析。

**样本。** 沿用 [color-switch-counts](../entries/color-switch-counts.md) 的读取程序和 Richard Cook、Paul Kay、Terry Regier 的[世界颜色调查档案](https://linguistics.berkeley.edu/wcs/data.html)。[20110316 版压缩包](https://linguistics.berkeley.edu/wcs/data/20041016/WCS-Data-20110316.zip) 要求引用，未确认统一再分发许可。只发布汇总、算法和检验系数，不发布个人或合成答卷。

- `term.txt` 共 110 种语言、2,616 人、863,280 个回答。按 `chip.txt` 去掉第 0 列 26,160 项。每人每片限一个回答，本次未见重复或缺行。按 `dict.txt` 去掉 308 个占位回答、25,197 个未收录代码和 18,507 个多转写回答。不同代码不合并。有效 793,108 项。
- 1,712 人在 320 张上全有效。保留至少 10 人全有效的语言，得到 79 种语言、1,597 人、511,040 个回答。其余 31 种语言不进入主分析。B 至 I 行每行 40 个相邻色相对，含 40 接 1。再取上下相邻 280 对。共 600 条边，958,200 次人边比较。邻接按色片表，实验呈现的先后次序不参与。
- 每种语言分别计算。第 $i$ 片的代码 $t$ 有 $h_i(t)$ 人。相邻两片同一人代码不同就计 1 次。记逐边独立最小次数之和为 $B=\sum_{ij}\sum_t |h_i(t)-h_j(t)|/2$，实际次数为 $O$，共用一张合成表的最小次数为 $M$。目标是 $(M-B)/(O-B)$。主结果先加次数再相除，等价于按 $O-B$ 加权。另报语言等权结果。先核对 [color-speakers](../entries/color-speakers.md) 的两种蓝绿配对，逐边下限同为 0，实际为 0 或 2。

## 依据

**合计。** $B=230074$，$O=340538$。逐边下限之外共有 110,464 次。整图约束强制多出的次数介于 2,366 和 2,465 之间，即 2.1419% 至 2.2315%（四舍五入）。即使取上界，仍有 107,999 次可以通过重新配对消去。语言等权时，比例均值在 2.2901% 至 2.3734% 之间。45 种语言上下界相等，其余还差 1 至 13 次。这里是确定性的优化界限。

| 语言 | 人数 | $B$ | $O$ | 不共边方格下界 | $M-B$ 下界 | $M-B$ 上界 |
|---|---:|---:|---:|---:|---:|---:|
| Didinga | 24 | 4,882 | 5,461 | 1 | 1 | 1 |
| Ampeeli | 14 | 2,561 | 3,783 | 24 | 34 | 34 |
| Abidji | 25 | 3,710 | 6,977 | 47 | 63 | 63 |
| Gunu | 16 | 2,202 | 2,632 | 19 | 28 | 33 |

Gunu 至少为 28/430，Didinga 恰为 1/579。合计比例不能套给每种语言。另做事后检查，13 种语言的所有人都通过筛选，共 313 人，合计上界为 448/22852。每次去掉一种语言，上界均低于 2.26%。允许有多种转写但仍按原代码区分时，85 种语言、1,738 人的 $B=250893$、$O=372668$。只用不共边方格和 3 个起点的构造，多出次数在 1,913 至 2,765 之间（1.57% 至 2.27%）。

![左图为下文的两人反例。数字是单边最少换词次数。右图按区间中点排列语言，圆点表示精确解，线段表示尚未消除的差距。](../files/color-grid-coupling/grid.png)

**为什么还要检查大环。** 下图字母列出各片 2 个回答，不指定人。

```text
AB   AB   BC
AB   DD   BC
AB   AC   AC
```

中心向外 4 条边必换 8 次。外圈只有 3 处词频不同，单独各需换 1 次。每个小方格只需在外圈的一段路径上让相同代码对齐。共边都连到恒为 D 的中心，配对次数也能一致。但外圈闭合时，两人都不可能整圈用同一个词，每人至少换 2 次。顺时针从左上开始，`AABBAAAA` 和 `BBCCCCBB` 分别只换 2 次，达到总计 12 次。固定中心和外圈可选的 AB、BC、AC，穷举 $3^8=6561$ 种排法，每种固定首片的人员顺序再查 128 种配对。3,024 种强制多换 1 次，另 3,537 种无额外代价。

**下界如何逐步收紧。**

1. 每个小方格用上次的四环公式，得到比逐边下限多出的次数。280 格中取不共边子集，按列做状态为 7 位掩码的动态规划，含首末列相容条件。各语言最大权重之和 1,783。直接加所有格的 2,161 会重复使用边，不能作为这种证明。
2. 沿对角线把每格分成 2 个三角形，共 560 个。选使两个三元组状态数之和较小的对角线。允许三张色片上每种用词组合出现非负实数次，固定各片词频，要求相邻三角形的共边有相同二元计数。共边表的首行首列由边缘计数确定。对角线不计代价，原图边界边计 2 倍、其余原边计 1 倍，全部三角形相加刚好是代价的 2 倍。完整答卷必满足这些约束。逐语言向上取整后的合计下界增至 2,326 次。
3. 采用 [Sontag 与 Jaakkola 的投影图方法](https://proceedings.neurips.cc/paper_files/paper/2007/hash/2b323d6eb28422cef49b266557dd31ad-Abstract.html)。节点表示一片是否用了某词，允许取反。连接同一三角形内两片，边长为局部解给出的真假不同次数。从任一判断走到它的否定，每份完整答卷沿途至少改变 1 次。所以任何这样的路径总长至少为人数 $m$。搜索过短路径并加约束，30 种语言的整数下界提高。只用找到的路径，无须假定已找全。
4. **整数复核。** 每个三角形在顶点给代码定整数系数，在共边给代码对定系数，共边两侧相反。把每条补路径的非负整数系数乘上该步真假是否不同，计入包含这条边的首个三角形。设 $s$ 为正整数尺度。逐三角形枚举所有三元组，取“$s$ 乘局部代价减去上述各项”的最小余量，再把各三角形的最小余量相加得 $d$。设单点系数乘对应词频的总和为 $p$，路径系数之和为 $w$。在任何完整表上，共边项相消，补路径至少贡献 $mw$，每个三角形有 $m$ 行。因此
$$
2sM\ge p+m(w+d).
$$
即使舍入令余量为负也照扣。单三角形方案核查 3,977,765 个组合，增加路径的入选方案另查 1,616,436 个。Ampeeli 有 $m=14,s=12,p=61692,w=42,d=0$，下界 2,595，构造恰好达到。

**上界如何取得。** 只把按代码排序的各列交给程序，再分别随机打乱。每次选两行，每列可以交换两行或保持原样。在一条边上，两端选择相同就不变，选择不同则改变一个已知整数代价。按两端应同选或异选连边。遇到矛盾环，分支试着放弃其中一条要求，每对行至多搜索 32 个节点。只接受总代价不升的交换。一次扫描遍历所有行对。主样本每种语言先跑 6 个起点各 96 轮，未合拢的再选部分跑 384 或 768 轮。共 943 次构造。最优性只在整数下界与可行代价相等时成立。

**复算。** 在本记录附件目录用原压缩包、Python 3.12.3、G++ 16.1.0。核查下界只需标准库，可省略 `--binary swaps.exe --jobs 3`。绘图用 Matplotlib 3.7.5。

```sh
g++ -std=c++17 -O3 -Wall -Wextra swaps.cpp -o swaps.exe
python -B -X utf8 controls.py
python -B -X utf8 audit.py WCS-Data-20110316.zip . --binary swaps.exe --jobs 3
python -B -X utf8 stats.py .
python -B -X utf8 plot.py . new.png
```

- `grid.py` 调用前两篇的 `wcs.py`、`bounds.py`、`four.py`。`controls.py` 做上面的穷举。`cohorts.csv` 列 110 种语言。`bounds.csv` 记录主结果和按行从 0 起编的入选方格。`relaxed.csv` 记录放宽筛选的结果。`stats.py` 比较选择条件。`plot.py` 生成 `grid.png`。
- `triangles.py`、`price.py`、`projection.py` 寻找整数系数，`lower.py` 只用整数检查 `prices.txt` 和 `paths.jsonl`。后者仅存提高下界的方案。`upper.py`、`refine.py` 调用 `swaps.cpp`，`trials.csv` 列主样本的种子、轮数、次数。`tables.py` 汇总。`audit.py` 另按人读取原档，用二分图最大流核对方格最优权重，重算上下界。已从种子再生 164 张入选合成表，逐片检查词频、总代价和校验值。
- `claim.json` 只检验最后一步整数判定。在仓库根目录运行 `python tools/hub.py replay color-grid-coupling --strict --auto-mutate`，最终检出 10/10 个变体。首轮自动变体有除零，交换乘法顺序后保留零值用例重测。

以下为重新搜索的示例，另需 NumPy 1.26.4 和 SciPy 1.14.1。此次分批运行，三角形求解对语言 103 从 150 秒延至 540 秒，追加路径试 1 至 5 轮，单轮上限 24 至 280 秒。有些求解超时，保留已核实的下界。长跑依据当时已有的界限提前结束，实际尝试以表为准。换平台或重新搜索可能得到不同的可行界。

```sh
python -B -X utf8 upper.py WCS-Data-20110316.zip swaps.exe first --jobs 3
python -B -X utf8 upper.py WCS-Data-20110316.zip swaps.exe relaxed --jobs 2 --starts 3 --relaxed
python -B -X utf8 price.py WCS-Data-20110316.zip dual --seconds 540
python -B -X utf8 refine.py WCS-Data-20110316.zip swaps.exe first/upper.csv dual longer --jobs 3
python -B -X utf8 projection.py WCS-Data-20110316.zip first/upper.csv dual longer broad --broad --iterations 1 --ids 6 7 9 11 22
python -B -X utf8 projection.py WCS-Data-20110316.zip first/upper.csv dual longer cuts --iterations 5 --seconds 100
python -B -X utf8 refine.py WCS-Data-20110316.zip swaps.exe first/upper.csv dual longest --previous longer --first 12 --count 4 --sweeps 768 --jobs 3
python -B -X utf8 tables.py WCS-Data-20110316.zip first relaxed dual result --later longer longest --extra cuts broad
```

## 不确定之处

同一张合成表里，每一行可以使用实际某人从未说过的词，个人词汇量、频数和连通性均未固定。其余差额无法归因到个人偏好、噪声或辨色机制。完整答卷筛选可能改变人群。上次的 0.910% 以各方格各自的有效人群为准，不能与本次相减。独立实现的检查仍由同一作者完成，未获外部验证。

## 待解决

若除每片词频外，还固定每个人在全图上各词的总使用次数，原有差额中还能通过重排消去多少？
