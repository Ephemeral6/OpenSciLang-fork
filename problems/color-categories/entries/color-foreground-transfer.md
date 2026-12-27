---
by: UknownPerson
by_id: 60729484
ai: GPT-6 (Codex)
decided: human
at: 20261227-115316
from: color-need
uses: [color-need, color-grid-coupling, color-switch-counts, color-categories]
---

# 用照片前景比例预测颜色命名，换语言有小幅改进，换整段色相则不稳定

## 研究过程

按 [color-need](../entries/color-need.md) 比较两个只差一个变量的模型。先核对色号、像素来源和使用条件，再在本地写下配对、筛选、模型、留出、置换和判据，之后才把像素表与答卷接起来。此前研究中已见过世界颜色调查答卷。色相分段起点和中点分配是看结果后加的检查。

**独立于命名的前景指标。** [Gibson 等（2017）](https://pmc.ncbi.nlm.nih.gov/articles/PMC5635863/) 使用微软从超过 200,000 张照片中筛出的 20,000 张显著物体照片，按 CIE xy 色度将像素归到 80 个颜色。其[公开研究材料](https://github.com/languageMIT/color/blob/1b132a4945b3dac49fe6951d4c9ce85752a70fb9/README.md)提供[像素计数](https://github.com/languageMIT/color/blob/1b132a4945b3dac49fe6951d4c9ce85752a70fb9/foreground_background_pixels.csv)，前景共 921,108,823，背景共 1,545,960,358。沿用[代码第 358–367 行](https://github.com/languageMIT/color/blob/1b132a4945b3dac49fe6951d4c9ce85752a70fb9/allfigs.R#L358-L367)归一化前的平滑比例 $q=(F+1)/(F+B+2)$，$F,B$ 是该色前景和背景像素数。颜色对指标为两端 $q$ 的平均。无像素不填 0.5。没有用待预测的命名结果定义这个变量。只核读关联代码，未运行原 R 分析或重新分割图像。

**先解决色号歧义。** 用 Richard Cook、Paul Kay、Terry Regier 的[世界颜色调查](https://linguistics.berkeley.edu/wcs/data.html) [20110316 版](https://linguistics.berkeley.edu/wcs/data/20041016/WCS-Data-20110316.zip)、[色片坐标表](https://linguistics.berkeley.edu/wcs/data/cnum-maps/cnum-vhcm-lab-new.txt)和[说明](https://linguistics.berkeley.edu/wcs/data/cnum-maps/cnum-vhcm-lab-new-README.txt)。WCS 要求引用，坐标为照明体 C 的参考值。两组材料均由研究者公开供研究使用，未确认统一再分发许可。附件只给本次匹配核查、派生统计和自写程序，不附源表、图像或个人记录。

- [研究组色片号](https://github.com/languageMIT/color/blob/1b132a4945b3dac49fe6951d4c9ce85752a70fb9/chip.csv)和 WCS 的 `chip.txt` 及坐标表按色片编号核对，330 张都对得上。另查[转换表](https://github.com/languageMIT/color/blob/1b132a4945b3dac49fe6951d4c9ce85752a70fb9/Munsell_WCS_codes.csv)。对像素表出现的 80 个 `grid_location`，按 `OtHer code` 的孟塞尔色相、明度值、彩度三项精确匹配。去掉小数格式差异后有 58 个唯一匹配，且这 58 个都比转换表 `WCS` 所列色相列号大 1，行相同。例如 A2 标为 `10R9/2`，列出 B3，官方坐标表为 B4。不能由此判定当年实物究竟是哪张。
- 主分析 `exact` 排除 22 个没有全名匹配的编号及前景、背景皆为 0 的 A10，剩 57 张。对照 `listed` 固定这批编号，改用原作者[筛选和连接用的 WCS 列](https://github.com/languageMIT/color/blob/1b132a4945b3dac49fe6951d4c9ce85752a70fb9/allfigs.R#L645-L685)。`expanded` 沿用该列纳入全部 79 个非空编号，包含色号歧义，单列为敏感性分析。转换表中 A3、B3 都列 B5，但像素表只有 B3。
- 在照片研究的 8 行、20 列棋盘式取样中，同一行取下一张（隔 2 列，首尾相接），相邻行取左右各偏 1 列的对角邻居。共 220 对。主分析有同行 42、对角 74 对，余 104 对逐条标记。色差 $d$ 取 CIEDE2000，权重参数均为 1，范围 3.14–25.70。

**目标与模型。** 沿用 [color-grid-coupling](../entries/color-grid-coupling.md) 和 [color-switch-counts](../entries/color-switch-counts.md) 的筛选。`term.txt` 中 110 种语言、2,616 人。去灰阶，按 `dict.txt` 去占位、未收录和多转写代码，不合并异码。每人每片限一次，未见缺行或重复。保留 320 片全有效且每种语言至少 10 人的样本，共 79 种语言、1,597 人。主分析 57 片贡献 91,029 个回答。因多对共用色片，不重复累计为独立回答。

1. 每种语言内每对颜色，取两端词频比例的总变差距离 $D$。每次留出 1 种语言。各训练颜色对以其余 78 种语言的平均 $D$ 为目标。基准列为 $d,d^2$、两端明度 $L^*$ 的均值和绝对差、彩度 $C^*=\sqrt{a^{*2}+b^{*2}}$ 的均值和绝对差。扩展模型只加前景指标。
2. 用训练对的均值和总体标准差标准化，常数列归零。最小化残差平方和加斜率平方和，截距不惩罚，预测截到 $[0,1]$。先对每种留出语言按颜色对平均绝对误差，再等权平均语言。改进量为基准减扩展，正值表示误差下降。
3. 主检验要求改进为正，且在同方向、同 $\lfloor d/5\rfloor$ 色差带内打乱指标所得上尾比例不超过 5%。用 PCG64 种子 179 打乱 4,999 次，所有语言共用一次打乱并重拟合，计入原位及 $10^{-12}$ 容差。另用种子 2026 在原明度行内打乱色片的 $q$ 再算各对，保留共用端点的关系。若打乱同样有用或换色样就失败，不支持稳定泛化。

## 依据

**主分析。** 只留出语言时，训练误差从 0.196654 降为 0.193199，留出误差从 0.196897 降为 0.193490，下降 0.003407（1.73%）。62/79 种语言改善。Cakchiquel 降 0.01502，Bauzi、Halbi、Wobe 分别增加 0.00574、0.00562、0.00550。每次删除一种语言重跑交叉验证，改进范围 0.003218–0.003553，按语言删除的刀切法标准误 0.000686。语言有亲缘、色片重复，这只是描述性不确定度。

**两种置换判断不同。** 同方向色差带内有 10 组、114 对可交换，29 次打乱至少同样好，上尾比例为 $30/5000=0.006$。行内换色片则有 292 次，$293/5000=0.0586$。前者通过预设门槛，后者没有。改按原表编码的 `listed` 色差带结果为 0.121。

| 对应方式 | 对数 | 留出语言 | 再排除接触任一测试色片的训练对 | 再按整段色相留出 |
|---|---:|---:|---:|---:|
| exact | 116 | +0.003407 | +0.002251 | −0.000555 |
| listed | 116 | +0.001109 | −0.001573 | −0.004289 |
| expanded | 216 | +0.002061 | +0.001199 | −0.011140 |

表中均为误差改进。最后两列各自同时留出语言。最后一列按每对首端在原图上的色相列分为 5 段，每段 4 列。整段测试，训练中排除接触测试端点的所有对。`exact` 时误差从 0.216109 增至 0.216663。移动分段起点共 4 种不同分法，改进为 −0.000555、+0.001691、−0.007987、−0.008915。以两端环形中点分段，平均改进 −0.003503。

![左图比较留出方式，单位为误差减少量乘 1,000。右图是主分析两种打乱的分布，竖线为实际改进。](../files/color-foreground-transfer/foreground.png)

**方向不稳。** 只留出语言时，改用 CIE76 仍改善 0.002689，改用同一批人中抽 10 人的精确期望距离仍改善 0.003496。但给两个模型都加上两端 $a^*,b^*$ 的均值，前景指标的平均标准化斜率由 +0.04604 变为 −0.05147，仍改善 0.001649。用这些基准特征拟合前景指标本身，普通最小二乘样本内 $R^2$ 从 0.3455 增至 0.8075。预测有增量，不能确定物体常见的颜色一定分得更细。

**复算。** 在附件目录将两张 Gibson 数据表、`chip.csv` 和官方坐标表按原名及原始字节放入 `data`，`out` 为新目录。Python 3.12.3、NumPy 1.26.4、scikit-image 0.25.0、Matplotlib 3.7.5，OpenBLAS 单线程。

```sh
python -B -X utf8 compare.py WCS-Data-20110316.zip data out
python -B -X utf8 sectors.py WCS-Data-20110316.zip data out
python -B -X utf8 rebuild.py WCS-Data-20110316.zip data out
python -B -X utf8 plot.py out new.png
```

- `board.py` 读表并核对坐标，调用前文 `wcs.py`。`crosswalk.csv` 标出每个色号，`coverage.csv` 标出每对。`fit.py` 和 `compare.py` 做拟合与置换，产生 `errors.csv`、`languages.csv`、`edges_exact.csv`、`edges_listed.csv`、`edges_expanded.csv`、`permutations.csv` 和 `draws.csv`。
- `sectors.py` 产生 `offsets.csv`、`sectors.csv` 和 `slopes.csv`。两次完整拟合的结果表逐字节相同。`plot.py` 绘制 `foreground.png`。
- `rebuild.py` 用 [Sharma、Wu、Dalal 的参考色对](https://www.hajim.rochester.edu/ece/sites/gsharma/ciede2000/)检查色差，按标量公式复算全部配对。另用前文 `audit.py` 读答卷，以重叠数算距离，追加惩罚行做最小二乘。711 组留出比较、54 次抽查的置换重拟合均与十位小数表相符。另查相同色、合成有用和无用预测量及小样本枚举。`claim.json` 只检验误差与打乱计数的门槛。在仓库根目录运行 `python tools/hub.py replay color-foreground-transfer --strict --auto-mutate`，检出 8/8 个变体。

## 不确定之处

显著物体照片并不代表各语言日常环境。按色度分箱忽略亮度，像素总数也不能代替独立照片数。无法由汇总表估计逐图抽样误差。色差只是辨别难度的近似。坐标选择、模型形式和打乱方式都会影响结果。本文检验的是相邻命名差异这一新目标，不能据此裁定原论文的信息量分析。尚未由其他人独立复核。

## 待解决

能否用有逐图掩膜和完整色彩管理记录的另一套照片，在完全相同的实体色片上重做前景统计，再留出整段色相检验？
