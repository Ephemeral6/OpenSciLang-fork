# 七　固定子格的最佳渐近系数

[返回主文](../../entries/kelvin-bv-lattice.md) · [三　转移与体积校正](transfer.md) · [四　标记误差与系数的阶](labels.md)

这篇问同一个下界中系数究竟可以多大。以下固定子格，在原环面比较，使用第三篇的加强输入和 [dainuofei，统一邻域 §3.2](../kelvin-moving-lattice/stability.md) 中的二阶余项界。第四篇允许固定小误差、任意子格，本篇把邻域缩到零以刻画精确系数。这里不作数值求解。

## 1. 公式

记 $s\in\{1,2,\infty\}$，取三个非负权 $r_s$，至少一个正。允许变格时另取 $r_H>0$。也可以取 $r_H=0$，此时全篇固定 $H=L=0$。令
$$
 J(H,X)=r_H|H|^2+\sum_s r_s D_s(X,\mathcal C)^2.
$$
$X$ 为任意标记 BV 分隔，各泡体积 1。举例说，取 $r_H=1,r_1=\rho^2/N^2$，其余取零，就是 (15) 的计量。取 $r_H=1,r_2=\rho^2/N,r_\infty=1/(N(1+g)),r_1=0$ 得 (22) 的计量。

在每张参考面上考虑共同边迹的实向量位移。令 $\mathcal X$ 是逐面 Lipschitz、满足[线性规范](../kelvin-moving-lattice/gauge.md)、骨架面积平均为零的位移在逐面 $H^1$ 中的闭包。令 $\mathcal V=\{W\in\mathcal X\colon \mathrm d v(0)W=0\}$，这是逐泡一阶零通量条件。用闭包定义空间可直接作下文的逼近。按变格子研究的[规范内稠密性 §6](../kelvin-moving-lattice/gauge.md)，也可取全部满足相同条件的 $H^1$ 规范位移。以下证明只需这个闭包定义。

把允许的格方向空间记作 $\mathcal T$，为所有对称无迹矩阵或只含零。令 $L\in\mathcal T$，$\nu_i$ 为参考腔外法向。定义
$$
 \begin{aligned}
 \ell_s(W)
   &=\min_{a\in\mathbb R^3}\left\|
     \left(\tfrac12\int_{\partial C_i}|(W-a)\cdot\nu_i|\,d\mathcal H^2\right)_i
                         \right\|_{\ell^s},\\
 J_0(L,W)&=r_H|L|^2+\sum_s r_s\ell_s(W)^2,\\
 \mathscr A(L,W)&=\mathrm d^2\mathcal B_N^p(0,0)[(L,W),(L,W)] .
 \end{aligned}                                                   \tag{34}
$$
最后一行的 $p$ 是参考压强。$\mathscr A$ 由第三篇 (17) 连续延拓到 $\mathcal X$。在 $\mathcal V$ 上平方体积罚项的二阶贡献为零，故它就是含格子和膜的完整约束二阶型。不同的 $\ell_s$ 仍各用一次共同平移。极小平移存在，因为单个有界提升腔的 $\int_{\partial C_i}|a\cdot\nu_i|\ge c|a|$，用沿 $a$ 的线性坐标作散度定理即得。

**结论。**
$$
 \boxed{\quad
 \lim_{\delta\downarrow0}
  \inf_{0<|H|+D_\infty(X,\mathcal C)\le\delta}
     \frac{\mathcal S_H(X)-\mathcal S_*}{J(H,X)}
 =\frac1{8N}
    \min_{\substack{L\in\mathcal T,\ W\in\mathcal V\\ J_0(L,W)=1}}
                 \mathscr A(L,W)  >0.\quad}                      \tag{35}
$$
右端同时对上述允许的 $L$ 和 $W$ 极小化。因子 $1/(8N)$ 同时计入二阶 Taylor 的 $1/2$ 和比面积除数 $4N$。公式没有令膜位移与格应变之间的混合项为零。以此极限为界，每个严格较小的正系数都在某个邻域内成立，每个严格较大的系数都不成立。未断言极限本身能在某个开邻域统一使用。

右端最小值存在。规范空间已去平移，共同边迹、面邻接连通性和固定环面的 Poincaré 不等式给 $\|W\|_{H^1}\le C_{\mathcal L}\|DW\|_2$，证明与第四篇 (25)–(26) 相同。因 (17)，$\mathscr A$ 是等价 Hilbert 范数的平方。$\ell_s$ 对 $L^2$ 收敛连续，由逐腔三角不等式即得，不需选连续的最优平移。有限个 Lipschitz 图域上的 $H^1$ 到 $L^2$ 嵌入紧，故 $J_0=1$ 的约束在有界序列上弱闭。约束非空，例如在一张面内沿固定投影的竖直方向放两个相反通量的非零鼓包，再减共同均值。它属于 $\mathcal V$，且 $\ell_s>0$，因为未动腔上的零法向平移只能为零。缩放后即为试场。直接法得正的最小值。

## 2. 逐标签距离的极限

设 $t_j\downarrow0$，$U_j=(I+Y_j)\mathcal C$ 来自逐面 Lipschitz 规范位移，体积正确，$\|DY_j\|_\infty\to0$，且 $Y_j/t_j\rightharpoonup W$ 于逐面 $H^1$。于是 $Y_j/t_j\to W$ 于逐面 $L^2$，并有 $\|Y_j\|_\infty\to0$，后一项由固定面域路长界和小均值得到。若 $a_j\to a$ 于 $\mathbb R^3$，则
$$
 \frac{|(U_j)_i\triangle(C_i+t_j a_j)|}{t_j}
     \longrightarrow\int_{\partial C_i}|(W-a)\cdot\nu_i|\,d\mathcal H^2 .
                                                                    \tag{36}
$$

在 [第四篇 (24)](labels.md) 的棱柱公式中，扫掠两端取 $x+t_j a_j$ 和 $x+Y_j$。除以 $t_j$ 后速度为 $Y_j/t_j-a_j$，面积向量相对参考面积测度为 $\nu_i+O(\|DY_j\|_\infty)$，沿整条路径成立。故对每个光滑测试函数，两指标之差除以 $t_j$ 后作为有符号测度弱收敛到 $(W-a)\cdot\nu_i\,\mathcal H^2\lfloor\partial C_i$。总变差下半连续性给 (36) 的下极限。上极限取同一扫掠中**速度与面积向量点积的绝对值**积分，速度强 $L^1$ 收敛，正好给相同值。若先把速度换为模长，就只剩有损的上界。

从而
$$
                 D_s(U_j,\mathcal C)/t_j\longrightarrow\ell_s(W). \tag{37}
$$
上界代入任一固定 $a$。下界需检查极小平移的大小。先试零平移，每个腔的对称差为 $O(t_j)$。故极小平移本身对每个参考腔引起的对称差也为 $O(t_j)$。由紧性及参考标记没有非零平移稳定子，它有趋零的提升。由第四篇 (29) 证明中的小平移下界，这个提升是 $O(t_j)$。写成 $t_j a_j$，沿收敛子列用 (36) 即得所需下界。此论证既不要求极小平移唯一，也没有将极小与微分直接交换。

## 3. 任意拓扑的下极限

取 (35) 左边任一趋近序列 $(H_j,X_j)$，只需考虑比值有上界的子列。设
$$
        t_j=\sqrt{J(H_j,X_j)},\qquad
        \varepsilon_j=|H_j|+D_\infty(X_j,\mathcal C).
$$
由固定子格、固定权及 $D_\infty\le D_s\le(8N)^{1/s}D_\infty$，有 $t_j\asymp\varepsilon_j\to0$。取子列令 $t_j$ 下降。按第三篇 §2、§5，取 $m_j=\varepsilon_j^{-1/4}$，先对齐 $X_j$，作一次选择及精确体积校正，得 $U_j$。特别有
$$
 \begin{aligned}
 d(X_j,U_j)
  &\le C_{\mathcal L}\varepsilon_j^{1/4}\big(P_{H_j}(X_j)-NF\big)=o(t_j^2),\\
 P_{H_j}(U_j)&\le P_{H_j}(X_j).
 \end{aligned}                                                    \tag{38}
$$
第二式由选择差额大于校正代价。两边的 $D_s$ 之差至多 $d(X_j,U_j)$，所以 $J(H_j,U_j)/t_j^2\to1$。这一步把原分隔的任意拓扑误差压到 $o(t_j^2)$。

用 (G5) 将 $U_j$ 写成小梯度规范位移像，此后再整体平移以使 $Y_j$ 的骨架平均为零。此平移不影响面积或 $D_s$，不再使用 (38) 的第一式比较已平移的像。由 (17) 沿原点线段积分、体积正确和 (38)，
$$
      N|H_j|^2+\|DY_j\|_2^2\le C_0\big(P_{H_j}(X_j)-NF\big)=O(t_j^2).
$$
于是沿子列 $L_j=H_j/t_j\to L$，$W_j=Y_j/t_j\rightharpoonup W$ 于 $\mathcal X$。由逐腔体积展开 (P4)，$\mathrm d v(0)Y_j$ 逐项为 $O(\|DY_j\|_2^2)$，故 $W\in\mathcal V$。由 (37) 得 $J_0(L,W)=1$。

最后使用 [统一邻域 §§3.1–3.2](../kelvin-moving-lattice/stability.md) 中的连续性界。沿 $(H_j,Y_j)$ 的线段，二阶型相对原点的误差至多
$$
 C_0(|H_j|+\|DY_j\|_\infty)(N|H_j|^2+\|DY_j\|_2^2)=o(t_j^2).
$$
这只对实际小梯度序列作 Taylor 展开，不假定面积在整个 $H^1$ 空间上二次连续可微。故
$$
 \frac{\mathcal S_{H_j}(X_j)-\mathcal S_*}{t_j^2}
 \ \ge\ \frac{\mathscr A(L_j,W_j)}{8N}+o(1).
$$
由弱下半连续性得 (35) 的下界。

## 4. 精确保体积的上极限

取右边极小元 $(L,W)$。先用闭包定义逼近 $W$，再在固定生成树对应的 $8N-1$ 张面内取投影竖直鼓包。它们在规范内，通量矩阵删一行后可逆，见第三篇 §§2–3。每个鼓包都可预先减去骨架均值，通量不变。用这个有限维右逆消去逼近误差的通量，得到仍强收敛到 $W$ 的逐面 Lipschitz 零通量规范位移 $W_k$。

固定 $k$，令 $H=tL$ 并从 $t W_k$ 出发，沿同样鼓包补上系数为 $O_k(t^2)$ 的线性组合，使每个腔体积恰为 1。确切地，以这些系数及 $t$ 为变量写删一行后的体积偏差，在零处系数导数可逆，$t$ 导数为零，体积为多项式，故由隐函数定理得到所需系数，删去的一行由总量保证。小 $t$ 时有周期环境实现。取 $t\downarrow0$，由 (37) 和同一二阶展开，面积比值趋于
$$
                       \frac{\mathscr A(L,W_k)}{8N J_0(L,W_k)} .
$$
对充分大的 $k$ 分母为正，令 $k\to\infty$ 即得反向不等式。两次极限的次序重要，逼近的 Lipschitz 常数无需一致有界。

**接近最佳系数的序列。** 若左边序列的比值达到 (35) 的极限，则 §3 取出的 $(L,W)$ 必为右边极小元，且 $\mathscr A(L_j,W_j)\to\mathscr A(L,W)$。由等价 Hilbert 范数，校正后并去平移的 $W_j$ 沿该子列实际强收敛于逐面 $H^1$。这只断言经选择、校正并去平移的规范比较场沿子列收敛。原始 BV 分隔仍可有无穷多碎片。即使在 §4 的保体积试者内部再交换两个半径为 $t^2$ 的小球，面积也只增 $O(t^4)$，各距离至多改变 $O(t^6)$，故不会改变以 $t^2$ 归一化的首项。右端是一个带绝对值积分、逐泡线性约束和共同平移优化的变分问题，一般不能直接用最小非零 $L^2$ 谱值替代。各子格的极限半径没有一致性保证。长条与误差同时趋向极限的情形另见[第八篇](tube.md)。

---

本篇引用 dainuofei 的[《给定几何和谱界，即使周期盒也能变形，曲面韦尔–费伦泡沫在任意周期的小形变下仍不能省膜》](../../entries/kelvin-moving-lattice.md)的[规范与稠密性](../kelvin-moving-lattice/gauge.md)和[逐腔及二阶余项估计](../kelvin-moving-lattice/stability.md)。

本文为 dainuofei 的[《允许改变邻接关系时，变格有限超胞中韦尔–费伦泡沫的条件性局部面积下界》](../../entries/kelvin-bv-lattice.md)的附件。作者使用 OpenAI Codex (GPT-6) 完成，推导、程序、用例与输出均采用 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。
