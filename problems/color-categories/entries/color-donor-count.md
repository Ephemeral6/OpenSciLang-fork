---
by: UknownPerson
by_id: 60729484
ai: GPT-6 (Codex)
decided: human
at: 20261227-124154
from: color-region-holdout
uses: [color-region-holdout, color-switch-counts, color-categories]
---

# 随机选两种语言取平均，预测另一地区的颜色分界有 57.9% 的机会胜过线性视觉模型

## 研究过程

[color-region-holdout](../entries/color-region-holdout.md) 发现在同一套色片上，直接用另一地区十几种语言的平均命名差异就能降低误差。最少选几种才行？在看过全组结果、尚未计算子集预测时，我在本地定下抽法、基准、权重、反例与首次超过的标准。计划逐个核查到 4 种，再延伸到 7 种以覆盖最晚超过线性基准的方向。未公开预注册。

**固定数据和基准。** 沿用 Richard Cook、Paul Kay 和 Terry Regier 的[世界颜色调查](https://linguistics.berkeley.edu/wcs/data.html) [20110316 版](https://linguistics.berkeley.edu/wcs/data/20041016/WCS-Data-20110316.zip)、[参考坐标](https://linguistics.berkeley.edu/wcs/data/cnum-maps/cnum-vhcm-lab-new.txt)及[记录地表](https://linguistics.berkeley.edu/wcs/WCS_SIL_codes.html)（20120228）。按 [color-switch-counts](../entries/color-switch-counts.md) 和上篇保留 320 张彩色片全答、无重复且词码可唯一查到有效转写的人，去掉占位符，不合并异名，每种语言至少 10 人，不补缺。共 79 种语言、1,597 人、511,040 次回答。每种语言中，对 320 对环形水平邻片和 280 对垂直邻片分别从同一批人不放回抽 10 人。用这 10 人在两端的词频比例算总变差 $D=\frac12\sum_t|p_i(t)-p_j(t)|$，全部抽法的平均为 $D_{10}$。没有用个人换词率代替它。

非洲 AF、亚洲及大洋洲 AP、北美及中美 NC、南美 SA 各 14、25、16、24 种语言。每轮目标和来源用不同地区。视觉模型只在剩余两个地区拟合。沿用上篇 10 段留出法，每段测试 60 对，在不共端点的 517 对上按训练集标准化，用色差及平方、明度和彩度的均值与绝对差、两色度坐标的均值和方向共 9 项作岭回归，罚系数 1，截距不罚。另用上篇宽度 0.5 的高斯核视觉模型。

**抽样单位是一种语言的整张图。** 从同一来源地区的 $n$ 种语言中，等概率无放回选 $k$ 种，逐对取它们的 $D_{10}$ 均值预测目标语言。令 $z_{ie}$ 为来源语言 $i$ 在颜色对 $e$ 的值，$y_e$ 为目标值。对给定目标和来源，平均绝对误差（MAE）的期望为

$$L_k=\frac{\sum_{|S|=k}\sum_e|\sum_{i\in S}z_{ie}-ky_e|}{600k\binom nk}.$$

先等权平均目标语言可用的 3 个来源地区，再给每种目标语言等权。共同范围 $1\le k\le14$，各方向可单独算到 $n$。首次比同权重基准低超过 `1e-12` 即越过门槛，平局不算。另算随机等概率选目标语言、来源地区和该大小子集后，实际 MAE 低于相应方向该语言基准的概率。

## 依据

**整体首次超过线性基准需要 2 种。** 线性基准 MAE 为 0.140912。选 2 种平均减少 2.32%，按各目标语言的期望看，53/79 种改善。到 14 种仍有 8 种未超过，含 Mazahua 和 Sepik Iwam。

| 选取数 | 期望 MAE | 相对线性基准的绝对改进 | 随机选取胜率 |
|---|---:|---:|---:|
| 1 | 0.155565 | −0.014654 | 35.56% |
| 2 | 0.137647 | +0.003264 | 57.90% |
| 3 | 0.130956 | +0.009956 | 68.77% |
| 4 | 0.127434 | +0.013477 | 74.57% |
| 7 | 0.122724 | +0.018187 | 81.16% |

- 按目标地区平均，AF、AP、SA 首次超过线性基准需 2 种，NC 需 4 种。12 个方向中有 9 个需 2 种，AF 到 AP 需 3 种，AF 到 NC 需 4 种，AP 到 NC 需 7 种。
- AP 到 NC 的线性基准为 0.127639。选 6、7 种时的期望 MAE 分别为 0.127940 和 0.127175。选 7 种的 480,700 个组合中，按整个目标地区的平均误差比较，249,534 个获胜。选 2 种只有 63/300 获胜。事后找的两个极端组合是 Bahinemo 与 Chavacano 的 0.108261，Halbi 与 Maring 的 0.174110。
- 用同一对来源语言预测所有其他地区，要求在余下 3 个地区各自的平均 MAE 都获胜。按来源 AF、AP、NC、SA 依次有 11/91、57/300、64/120、143/276 个组合通过。各组合共用语言，不作独立试验。
- 高斯核基准 MAE 为 0.130752，整体需 4 种。AP 到 NC 即使全用 25 种也为 0.123866，仍高于 0.122902。换成均方误差，整体首次超过线性基准需 3 种。

![左侧为平均误差和随机选取胜率，右侧粗体是各方向首次超过线性基准的选取数，百分比是两种来源语言时地区平均误差的胜率。](../files/color-donor-count/sample.png)

**为何能找到第一次？** 从均匀的 $k+1$ 元子集中随机去掉一个，余下均匀分布在 $k$ 元子集上。给定原集合，删去后均值的期望等于原均值。绝对值的凸性给出 $L_{k+1}\le L_k$。这对期望成立，某个组合多加一种语言仍可能更差。均方误差另可直接计算。把全体来源均值的误差平方加上 $\frac{n-k}{k(n-1)}$ 乘该对的来源总体方差，再跨颜色对平均。

**整数求和。** $D_{10}$ 的分母整除 $10\binom m{10}$，其中 $m$ 为该语言的人数。用 10–25 人对应分母的最小公倍数 26,771,144,400 统一放大。把来源语言分两半，按子集大小分别排序部分和。固定左和 $x$，在右和序列 $b$ 中找出小于 $c=ky_e-x$ 的数量 $j$。设前 $j$ 项和为 $P$，序列长度与总和为 $r,T$，则这一行绝对差的和为 $cj-P+T-P-c(r-j)$。重复和保留重数。单对按有符号 64 位整数计算，跨对用 Python 整数。对四组共 50,413,564 个非空子集求均值时无需分别存下所有预测。视觉基准使用浮点数。

**复算。** 下载上面链接的三个文件，保留相邻记录目录，从[计算程序](../files/color-donor-count/expectation.py)所在目录运行，用新目录 `out`。环境为 Python 3.12.3、NumPy 1.26.4、Numba 0.61.2、SciPy 1.14.1、scikit-image 0.25.0、Matplotlib 3.7.5。

```sh
python expectation.py WCS-Data-20110316.zip cnum-vhcm-lab-new.txt WCS_SIL_codes.html out
python enumerate_small.py WCS-Data-20110316.zip cnum-vhcm-lab-new.txt WCS_SIL_codes.html out
python summarize.py WCS-Data-20110316.zip cnum-vhcm-lab-new.txt WCS_SIL_codes.html out
python check_counts.py WCS-Data-20110316.zip cnum-vhcm-lab-new.txt WCS_SIL_codes.html out
python plot.py out sample.png
```

- `subset_sums.py`、`expectation.py` 生成 `expectations.csv` 中的分子、分母和均值。`reference.py` 复算基准。`enumerate_small.py` 对 1–7 种的 1,298,598 个组合逐个直接算整图误差，1,659 项期望逐分数相符，输出 `subsets.csv`、`individual_wins.csv`、`joint_wins.csv`、`examples.csv`。`individual_wins.csv` 的单位是目标语言。
- `summarize.py` 生成 `thresholds.csv`、`curves.csv`、`languages.csv`，空门槛表示范围内未超过。`check_counts.py` 换分半方式重算全部 4,588 项，逐项相等。另对 12 个真实的颜色对和目标语言组合逐个遍历全部子集，直接检查删去 1、2 种和两种来源的均方误差。小样本含完全相同、相反和重复的值。`plot.py` 绘制上图。
- `claim.json` 仅检查相邻样本量有无越过门槛。`python tools/hub.py replay color-donor-count --strict --auto-mutate` 检出 7/7 个变体。

## 不确定之处

抽样概率只针对这批语言，固定了参与者、词码和色卡。没有为新地区、新色样或人群估计成功率。视觉基准有其他地区的训练数据，来源语言则有测试片的命名数据，两种信息的采集成本没有配平。共同色卡、流程及语言亲缘都可能影响结果，不能推断视觉机制。依 [color-categories](../entries/color-categories.md) 的资料要求注明来源，原始档案统一再分发许可未确认，仅附自写程序和汇总。待他人独立复核。

## 待解决

固定只选两种语言，若从两个不同地区各取一种，同时保持每个地区被抽中的边际机会相同，能否降低误差并减少严重失误？
