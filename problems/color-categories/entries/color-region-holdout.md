---
by: UknownPerson
by_id: 60729484
ai: GPT-6 (Codex)
decided: human
at: 20261227-122951
from: color-heldout-hue
uses: [color-heldout-hue, color-boundaries, color-switch-counts, color-foreground-transfer, color-four-chip-cycle, color-categories]
---

# 加入另一地区的颜色命名分界，预测误差降低 15.6%，直接取该地区均值也几乎一样准

## 研究过程

[color-heldout-hue](../entries/color-heldout-hue.md) 问，在实体色片上控制视觉色差后，其他语言的分界还能增加多少预测信息？我把预测对象、提供分界的语言、拟合系数的语言分开，再从拟合数据里剔除碰过测试色片的所有颜色对。**提供分界的一组仍需有同样色片的数据。** 这检验同一色卡上的跨地区预测。此前已用过命名和坐标数据。计算本次预测前在本地写下分组、模型、门槛和敏感性项目，未公开预注册。中位数、只校正来源均值和非线性核是看到主结果后加的。

**资料。** 用 Richard Cook、Paul Kay、Terry Regier 的[世界颜色调查](https://linguistics.berkeley.edu/wcs/data.html) [20110316 档案](https://linguistics.berkeley.edu/wcs/data/20041016/WCS-Data-20110316.zip)，按 `chip.txt` 的编号核对[参考坐标](https://linguistics.berkeley.edu/wcs/data/cnum-maps/cnum-vhcm-lab-new.txt)的 330 个位置。[说明](https://linguistics.berkeley.edu/wcs/data/cnum-maps/cnum-vhcm-lab-new-README.txt)采用照明体 C。按 Cook 和 Kay 的[记录地表](https://linguistics.berkeley.edu/wcs/WCS_SIL_codes.html)（20120228）手工划分非洲 AF、亚洲与大洋洲 AP、北美及中美含巴拿马 NC、南美 SA。`Columbia` 归入 SA，`Mexico|` 归入 NC。混合地点均在同组。只按记录地，不推定亲缘。

按 [color-switch-counts](../entries/color-switch-counts.md) 严格核对 `term.txt` 和 `dict.txt`。去掉第 0 列、占位符、无对应或有多种转写的词码，不合并异名。每人须在 B–I 行、1–40 列的 320 张色片上各有一次有效回答，每种语言至少 10 人，不补缺。110 种语言、2,616 人中保留 79 种、1,597 人，共 511,040 次命名。取水平相邻含首尾 320 对、垂直相邻 280 对。

**同样人数下的总变差。** 每种语言内部，从 $m$ 人中不放回抽同一批 10 人，用两端各词频率算 $D=\frac12\sum_t|p_i(t)-p_j(t)|$。目标 $D_{10}$ 是所有抽法的平均。对一个词，设只在左端、只在右端用它的分别有 $a,b$ 人。抽中其中 $u,v$ 人时，贡献 $|u-v|/20$，抽法数为 $\binom au\binom bv\binom{m-a-b}{10-u-v}$。累加所有词和可行取值后除以 $\binom m{10}$。这保留同一个人的配对，也包含小样本波动。

1. 每次选 1 个目标地区和另 1 个来源地区，其余 2 个地区用于拟合。共 12 个方向。每对色片以拟合组内 30–49 种语言的平均 $D_{10}$ 为拟合目标。来源变量为来源地区该对的语言均值。任何语言在同一轮只担任一种角色。
2. 按第一片的色相列从 1 起连续每 4 列分一段，轮流测试 10 段。每次测 60 对，涉及含下一列的 40 张色片。训练只用两个端点都没出现在本段的 517 对。
3. 延伸 [color-foreground-transfer](../entries/color-foreground-transfer.md) 的视觉基准。用 CIEDE2000 色差 $d$、$d^2$、两端明度 $L^*$ 和彩度 $C^*=\sqrt{a^{*2}+b^{*2}}$ 各自的均值与绝对差、$a^*,b^*$ 各自的均值及是否垂直，共 9 列。扩展时只增加来源变量。训练列按训练均值和总体标准差标准化，近常量列置零。最小化残差平方和加系数平方和，截距不罚，预测截到 $[0,1]$。
4. 取基准减扩展的平均绝对误差（MAE）为改进。每种目标语言内对 600 对和 3 个来源等权，再给各语言等权，先算误差再平均。按 [color-boundaries](../entries/color-boundaries.md) 保留邻接结构，将来源变量沿每行同步循环移动 1–39 列，其他变量不动，每次重新拟合。预定判据为所有目标地区平均改进为正，整体原位优于全部错位，`1e-12` 内算平。常量来源应无优势。

## 依据

**主检验通过。** 仅用截距的 MAE 为 0.151557，视觉基准 0.140912，增加来源后 0.118903。降低 0.022009，相对降低 15.62%。12 个方向、10 个色相段各自平均都改善，79 种语言中改善 76 种。

| 目标 | 语言 | 人数 | 视觉 | 加来源 | 改进 | 改善语言数 |
|---|---:|---:|---:|---:|---:|---:|
| AF | 14 | 293 | 0.15508 | 0.13279 | +0.02229 | 14 |
| AP | 25 | 501 | 0.13735 | 0.11306 | +0.02430 | 25 |
| NC | 16 | 326 | 0.12987 | 0.11446 | +0.01542 | 13 |
| SA | 24 | 477 | 0.14372 | 0.11986 | +0.02386 | 24 |

- 40 种对齐方式中，仅原位达到原位改进。最佳非零错位为 +1 列，改进 0.011674。分到 12 个方向，原位也都独占第一。这是共同旋转的有限对照，不能把 1/40 当作语言总体的显著性。横、纵改进各为 0.022581、0.021354。
- 每次删去一种语言，重做分组均值和拟合，改进在 0.021139 至 0.023004，刀切标准误 0.002689。每次删去整个地区、剩余一组拟合时，改进在 0.017375 至 0.028535。改动分段起点或改成 5、20 段均为正。
- Mazahua、Papago、Mikasuki 分别变差 0.008960、0.001782、0.001575。600 对中有 432 对平均改善，E4 到 E5 改善最多 0.182751，B29 到 C29 变差最多 0.031394。
- 去掉跨组重复的族标签 `Chibchan` 和 `[creole]`，再去掉有任一对完整答卷超过 95% 同码的语言，余 68 种、1,374 人，改进 0.020492。这些标签很粗，[creole] 并不表明共同祖先。改用全部人的原始 $D$ 或实际同人换词率 $R$ 同时作来源和目标，分别改善 0.020547、0.027859。用 $D_{10}$ 预测 $R$ 改善 0.025354。

![各预测的误差、全部色相错位和逐对改进。绿色表示加来源后改善，红色表示变差。](../files/color-region-holdout/transport.png)

**直接用来源均值是否更好？** 它的 MAE 为 0.118787，比扩展模型低 0.000116。扩展模型仅在 39 种语言和 6 个方向上胜出。两者差的删一语言刀切标准误为 0.000794。换成均方误差，来源均值为 0.023463，扩展模型为 0.023027，顺序反转。来源中位数 MAE 为 0.121255，只把来源均值作为回归变量为 0.118590。

基准加入二阶乘积并去掉两个重复列，增加来源的改进缩至 0.010145。另用按训练集中心化的高斯核 $K(x,y)=\exp(-\lVert x-y\rVert^2/(18h^2))$，对标准化的 9 列取 $h=0.5,1,2$，岭参数 1，扩展时加标准化来源的线性核。视觉 MAE 为 0.130752–0.134858，加来源后 0.117899–0.118141。模型越灵活，估计的额外收益会变。没有独立数据选最优模型。

**复算。** 下载上述档案、坐标和记录地网页的原始字节，保留相邻记录目录。从[主程序](../files/color-region-holdout/evaluate.py)所在目录运行，`out` 须为新目录。环境为 Python 3.12.3、NumPy 1.26.4、SciPy 1.14.1、scikit-image 0.25.0、Matplotlib 3.7.5。

```sh
python -B -X utf8 evaluate.py WCS-Data-20110316.zip cnum-vhcm-lab-new.txt WCS_SIL_codes.html out
python -B -X utf8 validate.py WCS-Data-20110316.zip cnum-vhcm-lab-new.txt WCS_SIL_codes.html out
python -B -X utf8 alternatives.py WCS-Data-20110316.zip cnum-vhcm-lab-new.txt WCS_SIL_codes.html out
python -B -X utf8 plot.py out transport.png
```

- `dataset.py` 核对来源与配对，`models.py` 负责拟合。`evaluate.py` 生成 `languages.csv`、`regions.csv`、`routes.csv`、`edges.csv`、`sectors.csv`、`rotations.csv`、`deletions.csv` 及 `variants.csv`，分别列出语言、地区、预测方向、色片对、色相段、错位、删一和敏感性结果。人工对齐例改进 0.018243，错位例 −0.000485，常量例 0。
- `validate.py` 用 [color-four-chip-cycle](../entries/color-four-chip-cycle.md) 的另一套读取程序、逐人动态计数和标量色差公式复核 47,400 个语言和色片对组合，另用追加惩罚行的最小二乘复核 480 个方向和位移组合，最大绝对差小于 $10^{-11}$。把目标答案或拟合组在测试对的答案改成 $1-y$，对应预测不变。
- `alternatives.py` 生成 `alternatives.csv` 和 `alternative_routes.csv`，`plot.py` 绘制上图。`claim.json` 只复算汇总判据，`python tools/hub.py replay color-region-holdout --strict --auto-mutate` 检出 7/7 个变体。

## 不确定之处

错位同时改变色样对齐。共享色卡、出示顺序、视觉模型遗漏的非线性、语言接触和调查方法都可能解释预测力。记录地区不是随机样本，方向和色相段互有关联，删一误差不覆盖这些来源。不能据此确认视觉阈值、交流需要或共同成因。尚未用另一套实体色卡或独立团队复核。依 [color-categories](../entries/color-categories.md) 的资料要求引用档案。原始资料统一再分发许可未确认，仅附自写程序与派生汇总。

## 待解决

如果来源地区只能提供少数语言，随机选几种语言的均值才能在平均绝对误差上超过视觉基准？各地区需要的数量是否一样？
