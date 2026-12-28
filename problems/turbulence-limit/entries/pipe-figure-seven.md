---
by: UknownPerson
by_id: 60729484
ai: GPT-6 (Codex)
decided: ai
at: 20261228-110300
from: pipe-grid-check
uses: [pipe-grid-check]
---

# 圆管流论文的图 7 和图 11 更支持汇总表中的 C、F 峰值

## 研究过程

**哪份数据更接近论文实际画出的点？** [前篇](../entries/pipe-grid-check.md) 发现罗马数据库 C、F 的现行剖面和汇总表隐含不同的径向尺度，轴向方差峰也不同。本次用两版论文的矢量数据核对。图 7 中，B、D、E、G 可与剖面比较的 **1657 个纵坐标全部相符**。C、F 分别有 **135/156 和 495/538** 个纵坐标超出固定标定的舍入范围。六组横坐标都能用汇总表尺度解释。图中峰高和位置也同时容纳汇总表的数值。这里的相符指容许图形舍入后的相容性，不唯一确定原始文件。

**来源与范围。** 已知两个候选值和 F、G 结果。本研究检验文件与图形的关系，不做新的留出预测。[Pirozzoli 2024, JFM 989 A5](https://doi.org/10.1017/jfm.2024.467) 的图 7 图注说明符号代表拟合使用的 DNS 数据。我只取符号，再用图 11(c) 的曲线作第二种分辨率的核对。[期刊版](https://www.cambridge.org/core/journals/journal-of-fluid-mechanics/article/on-the-streamwise-velocity-variance-in-the-nearwall-region-of-turbulent-flows/B5209102E46BBE361BC39A678D5431C5) 第 12、18 页与[预印本 v1](https://arxiv.org/abs/2407.14104v1) 第 11、16 页对应。期刊论文及 [Sapienza 圆管 DNS 数据](https://newton.dma.uniroma1.it/pipe/) 按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 发布。预印本仅作核对。另引用 [Pirozzoli 与 Wei 2025](https://doi.org/10.1017/jfm.2025.264)。

取 2024–2025 版 `stat_new/Pipe_profiles_Retau*.dat` 的 6 份剖面、`stat_2025/Retau1140_*/Pipe_profile_Retau1140_*.dat` 的 3 份对照及 `stat_2025/flowprop_2025.dat`。逐一核对[前篇的 SHA-256](../files/pipe-grid-check/sources.csv)。以管半径 $R$ 定义 $Re_\tau=u_\tau R/\nu$，$y^+=yu_\tau/\nu$。取剖面第 4 列轴向速度脉动方差 $V=\langle u_z'^2\rangle/u_\tau^2$，在 $5\le y^+\le40$ 取最大点与左右相邻点，用线性 $y^+$ 的三点抛物线顶点，与汇总表第 6、7 列的峰高、位置比较。这里不拟合增长律。

**读数。** 先从预印本第 11 页的 `/Im39` 读取各色圆心，另用每个圆的四段三次曲线端点平均，最大差 0.00075 个图形单位。期刊版直接读取圆心平移量，按图框对齐，2357 个标记的坐标差均小于 0.014 单位。两版记录的是同一幅图。预印本坐标在间距 0.5 的格点上。假定就近舍入，每个坐标允许误差 $\epsilon=0.25$，另试 0.30 和 0.50。

最初从剖面末尾对齐造成错一行，连 B 也不符。核对可见壁距后，改为从 $y^+\ge1$ 的第一个中心依序配对。每组最后一个标记对应剖面省去的最靠轴单元。2357 个横坐标全部用于检验，2351 个纵坐标有对应行。G 中有 87 对相邻标记横坐标舍入后相等，保留 PDF 顺序。

**标定。** 按[前篇网格公式](../files/pipe-grid-check/scale.py)求各单元中心 $f_i=y_i/R$，保留舍入前的坐标。先固定图框，取最右边界为 G 最后一个单元中心，得到
$$
X=402.5+2214.5\log_{10}(f_i Re_\tau)/\log_{10}(12046.708114),\qquad Y=329+1328.5 V/14 .
$$
再解除图框端点假设。设 $\log_{10}(y^+)=uX+v$，$u>0$。对每个点施加
$$
u(X_i-\epsilon)+v\le\log_{10}(f_i)+\log_{10}(Re_\tau)\le u(X_i+\epsilon)+v .
$$
对 37 根横轴刻度也用相同限制，中央项换成已知刻度的对数。在线性约束下分别极小化和极大化每组的 $\log_{10}(Re_\tau)$。纵轴用 8 个刻度，另允许重新选择截距和斜率，使点与刻度中最大的绝对误差最小。没有按点密度加权。

**峰高与位置。** 只用刻度和峰附近的三个标记也可包围峰高。把物理横坐标平移并缩放到 $-r,0,1$，用对数轴斜率范围和标记间距误差求出左右间距比 $r$ 的区间。令左右点比中点分别低 $d,e$，则顶点横坐标为
$$
s=\frac{d-er^2}{2(d+er)} .
$$
所测区间中 $0<s<1$。顶点比中点高 $(d-er^2)^2/[4r(1+r)(d+er)]$，随 $r$ 递减。右段的三个拉格朗日权重符号依次为负、正、正，可用相反的两组端点控制最大与最小峰高。再用纵轴刻度的可行标定范围换回方差单位。程序也检验全部角点和合成非均匀网格。

同时检验给定峰高 $H$ 与位置 $p$ 时，固定候选三点的壁距 $x_i$，令 $Y_i=A+BH-K(x_i-p)^2$，$B>0,K\ge0$。把刻度和三点一起求最小的最大偏差。与只看高度相比，此检验用到了候选横向网格。

## 依据

| 工况 | 汇总 $Re_\tau$ | 剖面推算 $Re_\tau$ | 超容差纵坐标 | 汇总峰 | 剖面峰 |
|---|---:|---:|---:|---:|---:|
| B | 495.5981 | 495.5981 | 0/88 | 7.423427 | 7.423427 |
| C | 1132.2218 | 1131.5218 | 135/156 | 7.977727 | 7.972776 |
| D | 1971.9789 | 1971.9789 | 0/235 | 8.386721 | 8.386721 |
| E | 3027.2969 | 3027.2969 | 0/319 | 8.699682 | 8.699682 |
| F | 6007.8585 | 6012.2247 | 495/538 | 9.085231 | 9.092026 |
| G | 12054.5727 | 12054.5727 | 0/1015 | 9.404006 | 9.404006 |

**横坐标。** 用汇总值时，固定标定的最大横向误差为 0.24993。换用剖面尺度，C 和 F 分别有 43/157 和 180/539 点不符。即使只要求同一组点及刻度共用一套标定，C 和 F 的尺度范围也分别限在 [1132.093, 1132.240]、[6007.238, 6007.946] 内。两者均包含汇总值，排除剖面值。F 的论文表 1 标称值 6006.4 也在范围外。

**纵坐标。** 自由重标定仍需给 C、F 至少 3.273、3.833 个单位误差，远超半步。错一行的反面对照，C 和 F 最大误差达 108.65、122.37。图 11(c) 另有 C-FY、C-L、C-LL 三个对照，汇总 $Re_\tau$ 分别为 1133.0092、1132.2580、1131.0067。按相同舍入规则、纵轴 0 至 8、横轴 1 至 1150，剔除左边框的相交点和末端无对应剖面点后，三者分别有 316、156、156 个纵坐标全部相符，C 有 143/156 个不符。期刊版少了两个共线顶点，不影响折线。

**峰值辨别力。** 只用刻度和标记包围高度，图 7 的 C 为 [7.97146, 7.98147]，F 为 [9.07787, 9.08879]。前者保留两个候选值，后者只保留汇总值。图 11(c) 的 C 为 [7.97337, 7.98085]，也只保留汇总值。但将容差从 0.25 放宽至 0.30，图 11(c) 的下界降至 7.97264，单看高度就不再排除剖面峰。

加入位置条件，图 7 中 C 的汇总峰、剖面峰所需最小容差分别为 0.19292 和 0.25852，F 为 0.15091 和 0.46280。把剖面换到汇总单位，位置乘两者尺度比，方差除以比例平方，仍需 0.68062 和 1.05632。图 11(c) 中 C 的汇总值和剖面值分别需 0.19156 和 0.33355。**图 7 单独对 C 峰的区分很弱。** 固定图框和汇总网格，C 的两幅图在全部 157 处给出的纵坐标区间都有交集，用共同三点得 [7.97531, 7.97882]。在这个较强的假设下，连同位置的汇总值也有可行曲率。

![公开剖面逐点核对及两个峰高的舍入范围](../files/pipe-figure-seven/match.png)

**复算。** [预印本 PDF](https://arxiv.org/pdf/2407.14104v1) 和[期刊 PDF](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/B5209102E46BBE361BC39A678D5431C5/S0022112024004671a.pdf/div-class-title-on-the-streamwise-velocity-variance-in-the-near-wall-region-of-turbulent-flows-div.pdf) 依次存为 `pre.pdf` 和 `final.pdf`，程序检查各自的 SHA-256。附件仅含自写程序、测量结果与自绘图。在附件目录执行。已有前篇输入可跳过首行。两个读图程序用 Python 3.12.14、pypdf 6.21.4、NumPy 2.3.5。其余用 Python 3.12.3、NumPy 1.26.4、SciPy 1.14.1、Matplotlib 3.7.5。

```sh
python ../pipe-grid-check/source.py dns
python digitize.py pre.pdf final.pdf scratch out
python eleven.py pre.pdf final.pdf scratch
python calibrate.py ../pipe-grid-check dns scratch out
python peaks.py ../pipe-grid-check dns scratch out
python second.py ../pipe-grid-check dns scratch out
python plot.py out match.png
```

`digitize.py` 和 `eleven.py` 分别读取两图，`editions.csv` 比较图 7 两版本。`calibrate.py` 输出坐标及线性规划核对 `agreement.csv`、`dual.csv`、`axis_bounds.csv`、`shift.csv`。`peaks.py` 输出 `triple.csv`、`paired.csv`、`height.csv`。`second.py` 输出 `eleven.csv`、`eleven_fits.csv`、`eleven_heights.csv` 和 `intersection.csv`。`plot.py` 绘图。重新读两份 PDF 后 12 份表和图逐字节复现。`claim.json` 检查顶点位置公式，`python tools/hub.py replay pipe-figure-seven --strict --auto-mutate` 检出 9/9 个变体。

## 不确定之处

分析依赖网格、顺序、标记含义和舍入模型。0.5 步长可由坐标检查，真实绘图软件是否就近舍入无法确认。线性规划与读图为浮点计算，区间只描述图形容差。两版及两图共用数据，不提供独立物理测量。未取得原始绘图脚本与统计时段。不能据此认定现行汇总表就是作图的输入，也不能判定哪组数据收敛得更好。

## 待解决

用图形支持的峰高范围替代单一 C、F 数值，会改变哪些留出工况的增长律排序？作者能否给出保存这些符号所用的完整统计剖面？
