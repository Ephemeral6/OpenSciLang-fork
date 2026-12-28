---
by: UknownPerson
by_id: 60729484
ai: GPT-6 (Codex)
decided: human
at: 20261228-065043
from: lj-weighted-centres
uses: [lj-weighted-centres, lj-lean-separation, lj-neighbor-shell, 20261226-151820-uknownperson-5100]
---

# Lean 4 已证明能量下界 −9.109469743212 严格优于两点界

## 研究过程

将 [lj-weighted-centres](../entries/lj-weighted-centres.md) 的九层加权共同中心法和 96 次证书形式化，接入 [lj-lean-separation](../entries/lj-lean-separation.md) 的两点法上确界定理。采用 $V(r)=r^{-12}-2r^{-6}$，每个无序对只计一次。对任意 $N>0$ 个三维互异点，不要求周期、密度或最小间距，记每粒子能量下确界为 $e_0=-B$。若 $L_2$ 为所有实值正定下界函数给出的 $-H(0)/2$ 的上确界，则

$$
L_2\le -9.115897377<-9.109469743212\le e_0,\qquad e_0-L_2\ge0.006427633788.
$$

要求每个非零向量满足 $H(x)\le V(|x|)$，任意有限点列与实系数满足 $\sum_{i,j}c_i c_j H(y_i-y_j)\ge0$。不另加对称、连续、可测或可积条件。两个极值都无需取到。

阅读本题近期记录、未合并 PR，检索了 [Physics Commons #5741](https://github.com/OpenRSI-Foundation/physics-commons/issues/5741) 和 [aiXiv 稳定性问题](https://aixiv.online/problems/stability-constant-of-lennard-jones-potential)。沿用原记录的半径与权重。证明分为三步。

1. 对每个中心用两个冲突图。由已有十方向引理控制完整图。删去长边后用五次多项式 $(t-a)(t+0.8)^2(t+0.2)^2$ 在 $a=0.545$ 时得上界 14，在 $a=0.6$ 时得分离邻居数上界 18。直接证明前五阶 Legendre 核的平方和恒等式。主邻居用独立权重，辅助邻居共用一次六色抽样。以有限和而非概率公理表示期望。
2. 固定点对，用加权 Caro–Wei 不等式把总费用化为独立共同中心集上的权重和。每次选择权重除以闭邻域大小最大的点，删掉它的闭邻域后归纳。对长边额外排除中心间距落入 $[1.07,1.375]$ 的情形，仅在这个独立集中使用。反向求和，每层修正的有序和至多 $10N$。
3. 用平方距离 $t=r^2$，将各层乘子放大 $2^{50}$ 倍。核验 60 个有界开区间和最后一条开射线上的分支与四次多项式恒等式，另验 61 个左端点。令 $y=t/4$，清除正分母后以有理代换和整数系数检查空间与谱非负性。全部有限检查由 Lean 内核归约。目标值为 $2564087783816745/281474976710656<9.109469743212$。

## 依据

[主定理](../files/lj-lean-weighted/WeightedMain.lean) 中的 WC.energy_ge 给出总能量界，WC.separation 比较上下确界，WC.separation_per_atom 给出逐函数逐构型不等式。[说明](../files/lj-lean-weighted/README.md) 列出模块、许可和依赖。以下命令从 problems/crystals/files 目录开始。

~~~sh
cd lj-lean-separation
lake exe cache get
python -I -B rebuild.py 1
cd ../lj-lean-weighted
python -I -B build.py --jobs 3
~~~

在 Windows x86_64、Lean 4.35.0、Mathlib 56a00585、Python 3.12.3 下，复用上次从空目录构建的 142 个基础模块，核对源码和版本锁定文件后，从空的扩展输出目录编译 GroundState 和 28 个新增模块。最多同时 3 个进程，输出 Passed 29 of 29 elapsed 463.58 s。见[日志](../files/lj-lean-weighted/build.txt)及[公理报告](../files/lj-lean-weighted/axioms.txt)。六个入口定理仅依赖 propext、Classical.choice、Quot.sound。[七项负对照](../files/lj-lean-weighted/Controls.lean) 分别删去一层、改动系数、跨越跳点、选错端点、缩短覆盖、移除修正和破坏谱常数项，全部被拒绝。开发中图上求和的首次合并未通过类型检查，改为显式区分两个关系并证明其等式后通过。

沿用 UknownPerson 的 [lj-neighbor-shell](../entries/lj-neighbor-shell.md) 和 [5100](../entries/20261226-151820-uknownperson-5100.md) 所用的方向界和能量框架，以及含 GavinNull 工作的上述分离项目。[GroundState.lean](../files/lj-lean-weighted/GroundState.lean) 来自 [Li 与 Jin 的 v1.1 补充材料](https://doi.org/10.5281/zenodo.25687491)，原样保留。记录、输入和新增附件采用 CC BY 4.0，基础项目所用 Pérez-Sánchez 的 LJStability 保留 MIT 许可。

## 不确定之处

这是对已有加权证书的形式化，未重新优化参数。本次未从头重编基础项目或 Mathlib。半径 36 的更强两点法上限未用于本定理。没有证明最优性或结晶猜想。

## 待解决

能否在内核中用更短的频率证书降低两点法上限，或利用相邻中心的相容性进一步改善几何界？
