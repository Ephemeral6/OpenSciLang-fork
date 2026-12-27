---
by: dainuofei
by_id: 42833661
ai: OpenAI Codex (GPT-6)
decided: ai
at: 20261227-105624
from: kelvin-moving-lattice
uses: [kelvin-foam, kelvin-double, kelvin-bloch-band, kelvin-moving-lattice, 20261227-022016-gavinnull-e94d, 20261227-015236-gavinnull-f59c]
---

# 允许改变邻接关系时，变格有限超胞中韦尔–费伦泡沫的条件性局部面积下界

## 研究过程

**条件性结论。** 可以把小梯度下的面积下界推广到允许改变邻接关系的有限周长分隔。格子可以变形，各泡可以失去对称、断开或出现悬空碎片。只要每个标签仍占单位体积，格应变小，且同一次平移后每个标签占错的体积都小，面积就有二次下界。零面积差只发生在整个格子和标记分隔一起作刚体运动时。

本记录接续 dainuofei 的[《给定几何和谱界，即使周期盒也能变形，曲面韦尔–费伦泡沫在任意周期的小形变下仍不能省膜》](../entries/kelvin-moving-lattice.md)，下称父稿。固定子格可以保留父稿小梯度下界的系数。采用更强的输入时，允许的最坏单泡误差可与超胞大小无关，而面积下界的系数仍会随长波变小。以下结论均以指定真曲面、相应的父稿结果及其上游条件成立为前提，尚未经其他账号独立验证。

| 要核查的结果 | 在参考几何及所引 BV、正则性定理之外所用的输入 |
|---|---|
| 固定子格的下界及指定小位移界的修正 (54) | 父稿[小梯度下界 (P7)](../files/kelvin-moving-lattice/stability.md) |
| 全部子格的统一邻域 (A)、指定应变 (B) 和修正 (55) | 父稿[变分前提与驻定性](../files/kelvin-moving-lattice/variation.md)、[规范与扫掠](../files/kelvin-moving-lattice/gauge.md)、[体积与强凸估计 (P4)–(P5)](../files/kelvin-moving-lattice/stability.md) |
| 保体积修正的子格代价 (63)–(66) | 另用[提升腔邻接数据](../files/kelvin-bv-lattice/counts.md)，反向例子还用驻定性和同类腔等压 |
| 渐近系数 (35)、长条极限 (C) 和轮廓 (D) | 统一估计及二阶余项界，(C)–(D) 再用父稿[松弛式 (R1) 和光滑逼近](../files/kelvin-moving-lattice/variation.md)，数值包围另列条件 |

### 1. 固定子格时保留原下界

用边长 2 的曲面韦尔–费伦参考胞，八个泡各体积 1。取任意有限指数子格 $\mathcal L\subset\mathbb Z^3$，指数 $N$，参考环面 $M=\mathbb R^3/(2\mathcal L)$。将参考腔按提升分别标为 $C_i$，共有 $8N$ 个，合记 $\mathcal C$。每个标记的体积指整个集合，包括它所有不连通的部分。除明确放开体积的步骤外，以下始终要求每个 $|X_i|=1$。

物理周期格是 $Oe^H(2\mathcal L)$，$O\in SO(3)$ 是整体转动，$H$ 是对称无迹对数应变，取 Frobenius 范数。这里固定保向的格基对应，总体积使格变换行列式为 1。把竞争分隔拉回 $M$ 得 $X=(X_i)$，要求几乎处处无重叠、无空隙。令 $P_H(X)$ 是**物理环面**上每片膜只计一次的面积，即各相 BV 周长之和的一半。周期切口不加盖。按课题口径
$$
 \mathcal S_H(X)=\frac{P_H(X)}{4N},\qquad \mathcal S_*=\frac F4 ,
$$
$F$ 为参考八泡胞的单计面积。[Mingyu Jeong v2 命题 2.3](https://hexagonmath.org/pdf/2612.02396v2#page=10) 报告 $\mathcal S_*\in[5.2883376287,5.2883403575]$，下界论证不用这个小数值。

定义 $b_i(a)=\tfrac12 |X_i\triangle(C_i+a)|$，$D_p=\min_{a\in M}\|(b_i(a))_i\|_{\ell^p}$，$p=1,2,\infty$，均不除以泡数。$D_1$ 是改标总体积，$D_\infty$ 是同一次对齐后最坏一泡的改标量。每种范数都只优化一个共同平移，不优化标签置换。由 $D_\infty\le D_2\le D_1\le8N D_\infty$，在固定子格上这三种接近条件给出相同的标记指标函数 $L^1$ 拓扑，模共同平移。BV 在这里限定竞争者有有限周长，不要求周长收敛或 BV 范数接近。分隔按零测集认同。

下文另用目标分隔 $Z$，仍有 $|Z_i|=1$。若中间分隔 $X$ 未保体积，统一用 $b_i(a;X,Z)=|(Z_i+a)\setminus X_i|$ 定义 $D_p(X,Z)$。[第三篇 §1](../files/kelvin-bv-lattice/transfer.md) 给出与半对称差的换算。此时只有求和后的 $D_1$ 自动保留原公式。

让 $\theta$ 遍历 $\mathbb Z^3/\mathcal L$ 的特征标参数，即 $\theta\cdot\mathcal L\subset2\mathbb Z$，在 $[-1,1]^3$ 中按模 2 取代表，端点只取一次。令 $\rho=\min(\{1\}\cup\{|\theta|:\theta\ne0\})$。若采用[几何输入](../files/kelvin-bv-lattice/selection.md)和父稿[式 (P7)](../files/kelvin-moving-lattice/stability.md) 对小 Lipschitz 位移的下界，则对每个固定子格，有 $\delta_{\mathcal L}>0$ 使
$$
 \boxed{\quad
 \mathcal S_H(X)-\mathcal S_*\ \ge\
 c_7\left(|H|^2+\rho^2(D_1/N)^2\right)
 \quad\text{当 } |H|+D_1\le\delta_{\mathcal L}.\quad}
$$
可保留 (P7) 的系数 $c_7>0$。降低系数后，等号恰对应 $H=0$ 和标记平移。这条结论只需[第一篇的选择](../files/kelvin-bv-lattice/selection.md)、[第二篇的几何恢复](../files/kelvin-bv-lattice/recovery.md)和[第三篇 §§1–2 的转移](../files/kelvin-bv-lattice/transfer.md)。

**修到给定小 Lipschitz 邻域要改多少体积？** 固定充分小的任意正数 $\eta$，令 $R_\eta^{=}(X)$ 是把 $X$ 共同平移后改成逐泡保体积的 $(I+\psi)\mathcal C$ 所需改标体积的下确界，$\psi$ 周期且 $\|\psi\|_\infty+\operatorname{Lip}\psi\le\eta$。[第九篇 (54)](../files/kelvin-bv-lattice/repair.md) 在同样的输入下证明，缩小邻域后，上述不等式的右端还可加上
$$
             c_{\mathcal L,\eta}\frac{R_\eta^{=}(X)}{D_\infty^{1/3}} .
$$
分母为零时该项记作零。共同平移对齐后，确有满足上述位移界的 $E'$，使 $P_H(E')\le P_H(X)$ 且
$$
   \tfrac12\sum_i |X_i\triangle E'_i|
   \le C_{\mathcal L,\eta} D_\infty^{1/3}\big(P_H(X)-NF\big).
$$
这里的 $D_\infty$ 不含格应变。若要求位移梯度随 $|H|+D_\infty$ 趋零，[第三篇 §5](../files/kelvin-bv-lattice/transfer.md) 给出较弱的因子 $(|H|+D_\infty)^{1/4}$。[第九篇 (67)](../files/kelvin-bv-lattice/repair.md) 的平面小鼓包表明，上式的常数随 $\eta\downarrow0$ 至少按 $\eta^{-4/3}$ 增大。即使缩小邻域，也不能一面保留有界常数，一面要求修正位移梯度趋零。正则性只针对选出的极小元。譬如交换两腔内部越来越小的球，面积差和体积误差都趋零，新增球面仍可离参考界面一段固定距离。

### 2. 每泡都接近时，邻域可以不随超胞缩小

本节采用表中第二层输入，包括父稿的[规范、扫掠与体积公式](../files/kelvin-moving-lattice/gauge.md)以及[无逐泡体积约束的 (P4)–(P5)](../files/kelvin-moving-lattice/stability.md)。定义
$$
 g=\frac1N\sum_{\theta\ne0}\frac{1}{4\sum_{l=1}^3\sin^2(\pi\theta_l/2)}.
$$
空和为零。存在与子格无关的 $\delta,c>0$，使 $|H|+D_\infty\le\delta$ 时
$$
 \boxed{\quad
 \mathcal S_H(X)-\mathcal S_*
 \ \ge\ c\left(|H|^2+\frac{\rho^2 D_2^2}{N}
                      +\frac{D_\infty^2}{N(1+g)}\right).\quad}    \tag{A}
$$
特别地 $D_2^2\ge D_1^2/(8N)$。邻域的统一性和长波下界的衰减可以同时成立。

加强输入还给出把原分隔修到上述小 Lipschitz 邻域的第二个上界。记 $\Delta_0=P_H(X)-NF$，在固定子格上可取上节的同一个 $E'$ 满足
$$
 \tfrac12\sum_i |X_i\triangle E'_i|
      \le C_{\mathcal L,\eta}\min\{D_\infty^{1/3}\Delta_0,\Delta_0^{3/2}\}.
$$
若仍要求逐标签的小 Lipschitz 环境像，但放开比较者的逐泡体积，常数和邻域可一致于全部有限子格，且比较者不增加面积。在指定的位移界下，两个幂次都不能增大。固定八泡、$H=0$，把两个泡内部半径为 $s$ 的小球相互交换标签。总面积增加 $8\pi s^2$，最坏一泡丢失 $4\pi s^3/3$，修正至少要改回两个球的体积。若比较者在球内保留了换进来的标签，它的固定尺度体积下密度反而迫使更大改动。若只要求环境同胚和终态保体积，对相邻两泡可通过细管压缩、交换再放大两球，余下的改标体积下确界为零。详见[第九篇 (55)–(62) 与 §5 的两个例子](../files/kelvin-bv-lattice/repair.md)。

**远处碎片会提高体积校正代价。** 再用参考腔邻接数据，在一个与子格无关、可随 $\eta$ 缩小的邻域中，若要求比较者逐泡体积正确，[第九篇 (63)–(66)](../files/kelvin-bv-lattice/repair.md) 证明
$$
 R_\eta^{=}(X)\le
 \frac{C_\eta}{\rho}\min\{D_\infty^{1/3}\Delta_0,\Delta_0^{3/2}\}.
$$
这里 $1/\rho$ 与腔邻接图直径同阶，不能省去。取两个相距该量级的同类型泡，先沿相邻膜逐步转移体积 $v$，再把多出来的一个内球直接划给远方那个缺少体积的标签。取 $v$ 足够小，面积差为 $v^{2/3}$ 阶。放开体积时改回小球只要 $v$，要把全部体积同时修正则至少要改动 $v/\rho$ 阶的体积。上界同时控制每张膜通过的体积和转移的总量。这里在整个统一邻域中只保证上述距离界，要求校正后仍不增面积的充分条件是 $\min\{D_\infty^{1/3},\sqrt{\Delta_0}\}\le c_\eta\rho$。

**三种距离的系数随子格变化的阶都不能改进。** 取 $H=0$，用**单计总面积差** $P_0(X)-NF$ 除以对应的 $D_p^2$，在 $0<D_\infty\le\delta$ 的竞争者中取下确界。以下量级两侧的正因子都与子格无关。

| 距离 | 下确界的量级 | 接近该量级的试例 |
|---|---:|---|
| $D_1$ | $\rho^2/N$ | 最短非零横波或重复的面内鼓包 |
| $D_2$ | $\rho^2$ | 同上 |
| $D_\infty$ | $1/(1+g)$ | 许多无散横波加权叠加或单张膜的鼓包 |

用 $(m_1,m_2,m_3)$ 表示三个坐标方向的基本胞复制数。例如长条 $(m,1,1)$ 有 $g=(m^2-1)/(12m)$，这是同指数子格的最大值。$(m,m,1)$ 中 $g$ 为 $\log m$ 阶，$(m,m,m)$ 中一致有界。因此固定小量的一泡错位，在大立方盒中要付出不趋零的总面积代价，在细长盒中代价却可小至 $m^{-1}$ 阶。证明与反例见[第四篇](../files/kelvin-bv-lattice/labels.md)。

不能把 (A) 的条件换成 $D_1/N$ 小于统一常数。取 $N\ge3$，选同一基本编号在三个不同基本胞中的复制。只交换前两个整腔的标签，几何和面积完全不变。此时 $D_1/N\le2/N$，而用第三个未动泡作对照可知 $D_\infty\ge1/2$。

### 3. 指定小应变也能与真正的极小元比较

在第二层输入下，取与子格无关的两个半径 $\delta_X>0$ 和 $0<\delta_T<\delta_X/2$。对每个指定的对称无迹应变 $|T|\le\delta_T$，八泡基本胞在 $|T|+D_\infty\le\delta_X$ 内有逐泡保体积的有限周长极小元 $X_T$，在此域内按标记模平移唯一。记其单计面积为 $\mu(T)$。它自身有小 Lipschitz 表示，物理界面局部为标准锥的 $C^{1,\alpha}$ 像。将它按提升逐腔复制为 $X_T^{\mathcal L}$，以此替代 $\mathcal C$ 算距离，记作 $D_{p,T}$。取 $\delta_T$ 使全部 $X_T^{\mathcal L}$ 到参考的 $D_\infty$ 都小于 $\delta_X/2$。对所有 $|H|+D_\infty(X,\mathcal C)\le\delta_X$ 的逐泡单位体积分隔，
$$
 P_H(X)-N\mu(T)-N\,\mathrm d\mu(T)[H-T]
 \ge c\left(N|H-T|^2+\rho^2 D_{2,T}^2+
                        \frac{D_{\infty,T}^2}{1+g}\right).       \tag{B}
$$
取 $H=T$，只在这个邻域内，各有限超胞的每基本胞最小值相同，均由 $X_T^{\mathcal L}$ 达到，且按标记只差共同平移。去掉邻域即被上节的整腔互换反驳。取 $T=0$ 回到 (A)，$\mu(0)=F$、$\mathrm d\mu(0)=0$。非零 $T$ 处的格导数不可省略，取 $H=0,X=\mathcal C$ 就有 $NF-N\mu(T)<0$。$\mu$ 关于对数应变强凸且为 $C^{1,1}$。对任意预先固定的充分小正梯度半径 $r$，当 $|T|$ 相应充分小时，$\mu(T)$ 等于父稿[有限应变推导](../files/kelvin-moving-lattice/period.md) 的闭球最小值 $m_r(T)$，并在球的内点达到。[第三篇 §§3–6](../files/kelvin-bv-lattice/transfer.md) 还给出体积不等时保留压强功和体积平方罚项的式 (19)。

[第四篇 (27)](../files/kelvin-bv-lattice/labels.md) 证明上表的阶对这些小 $T$ 也成立。更具体地，可给定同一个小正数 $\tau$，在 $D_{1,T}/N$、$D_{2,T}/\sqrt N$ 或 $D_{\infty,T}$ 恰为 $\tau$ 时分别取单计总面积差的下确界。前两者为 $N\rho^2\tau^2$ 阶，最后一个为 $\tau^2/(1+g)$ 阶。这里 $H=T$，三个等距层**都另限** $D_{\infty,T}\le\delta'$，其中 $\delta'>0$ 和允许的 $|T|$ 先取得足够小，使之落入 (B) 的邻域。允许的 $\tau$ 上限可不依赖超胞。

**若只忽略整腔编号。** 对恰好 $8N$ 个给定单位体积集合，允许先作一次整体排列，令 $\bar D_p(X,Z)=\min_{\pi\in S_{8N}}D_p(\pi X,Z)$。先按 $\bar D_\infty(X,\mathcal C)$ 对齐再应用 (A)、(B)，右边另取排列最小，仍得相同下界。在真参考的完整空间群与站点对称假设下，[第四篇 §5](../files/kelvin-bv-lattice/labels.md) 还证明小邻域中对齐后这三种距离各自不再因重编号而减小，所以等距层和下文的渐近系数也保留。没有允许把碎片重新分组、逐球异步匹配或改变格基。

### 4. 整周期之外的碎片也可逐一计入

前面按环面标记比较。如果在一个提升腔内挖掉小球，改拿相隔一个整周期的同名腔内的对应小球，每个复制都同样做，原环面看不出变化。在全空间按各个复制分开计膜，每周期却多出一个球面的面积。

[第六篇](../files/kelvin-bv-lattice/lifts.md) 处理后一种标记。每个代表腔及其全部周期复制在全空间分隔，允许无限多分量和无界的远处碎片。面积改用各代表腔全空间周长的半和，条件和结论中的距离同时改为全空间差集，所有提升只共同平移一次。固定子格的原系数下界和 (A)–(B) 都保留。做法是在更大的环面上，要求选择时平移位置并同步搬运标签。取极限后再用给定子格的下界。若直接用越来越大的环面的谱隙，系数会退化。

### 5. 最佳渐近系数和一个可求出的长条极限

[第七篇 (35)](../files/kelvin-bv-lattice/sharp.md) 在加强输入及二阶余项界下，把固定子格上邻域缩到零时的最佳系数刻画成一个达到最小值的变分问题。逐泡一阶零通量的膜位移 $W$ 在距离里贡献的是
$$
  \min_a\left\|\left(\tfrac12\int_{\partial C_i}
                 |(W-a)\cdot\nu_i|\,d\mathcal H^2\right)_i\right\|_{\ell^p}.
$$
这里 $\nu_i$ 是腔外法向。直接用 $L^2$ 谱隙不能给出这个最佳系数。对允许变格的比值还须优化格应变方向及其与膜位移的混合项。

[第八篇 (40)](../files/kelvin-bv-lattice/tube.md) 另用父稿的[格子与膜 (R1)、§§1–4](../files/kelvin-moving-lattice/variation.md) 的剪切松弛公式。取 $(m,1,1)$ 长条。令 $B_m(H,\tau)$ 是在 $D_\infty=\tau$ 的逐泡等体积分隔中 $P_H(X)-mF$ 的下确界。令 $M_\perp$ 是单位横向平移方向 $u\perp e_1$ 和基本胞八个腔上 $\tfrac12\int_{\partial C_i}|u\cdot\nu_i|$ 的最大值。则当 $m\to\infty,\ \tau\downarrow0,\ mH/\tau\to L$ 时，
$$
 \boxed{\quad
 \frac{m\,B_m(H,\tau)}{\tau^2}\ \longrightarrow\
 \frac F3\left(\eta_o|L_o|^2+\eta_d|L_d|^2+
                      \frac{2\eta_o}{M_\perp^2}\right).\quad}   \tag{C}
$$
$L_o,L_d$ 是非对角、对角部分，$\eta_o,\eta_d$ 用上述变格子研究的约定。这里 $\tau$ 与 $m^{-1}$ 可以按任意相对速度趋零。按课题比面积计，左边等于 $4m^2\inf_X(\mathcal S_H(X)-\mathcal S_*)/\tau^2$，下确界取同一等距层。若连格子也在一个固定小邻域中优化，取 $L=0$ 的首项。

证明中，选出的位移在每个基本胞近似共同平移。逐泡体积约束使非零低频平移在极限中只能沿横向变化。控制最坏一泡时，最省的极限轮廓必须在一条横向线段上匀速往返，见下节。反向构造须先校正八行一阶通量，再按实际体积误差逐张膜作小修正。这里的 $M_\perp$ 需要真曲面的积分。另取 dainuofei [固定超胞研究 §§4、8.2–8.3](../files/kelvin-bloch-band/proof.md) 的几何输入和[剪切系数区间](../files/kelvin-moving-lattice/bounds.md)，[第八篇 §8](../files/kelvin-bv-lattice/tube.md) 由站点法向、对称性与整体偏差预算得到
$$
 1.3986<M_\perp<1.5556,\qquad
             1.9339< 2(F/3)\eta_o/M_\perp^2 <4.2308 .
$$
后一项是 (C) 在 $L=0$ 的极限范围。这是附条件的有理数包围，没有重建真曲面或为有限长条指定收敛速度。

### 6. 哪些长条接近最小值

(C) 也限制了长条里的位移形状。设 $D_\infty=\tau$，在 (C) 的同一极限下，某一列原始分隔的总面积只比该层下确界多 $o(\tau^2/m)$。用 $j$ 编号基本胞、$b$ 编号胞内的泡。则存在共同平移 $v_m$、相位 $s_m$ 和达到 $M_\perp$ 的横向单位向量 $u_m$，使
$$
 \max_{j,b}\left|(X_{j,b}+v_m)\triangle
    \left(C_{j,b}+\frac{\tau u_m}{M_\perp} q(j/m-s_m)\right)\right|
       =o(\tau).                                                 \tag{D}
$$
这里 $q$ 是周期为 1 的三角波，前半程从 $-1$ 匀速到 $1$，后半程匀速返回。逐胞平移只是比较距离的办法，平移后的参考腔本身未必拼合。反过来，每个这样的方向和相位都能在接近最小值的序列中出现。经选择得到的锚面平均位移，减均值、除以 $\tau$ 再逐段线性插值后，到这组三角波的 $H^1$ 距离也趋于零。强收敛只指这个一维函数。

[第十篇 (68)–(75)](../files/kelvin-bv-lattice/profiles.md) 还给出一维问题的最优误差。用第八篇 (39) 的平移损失范数把横向闭曲线 $a$ 的最小包围半径定为 1。写 $E=\int_0^1|a'|^2$，$\delta=1-16/(M_\perp^2 E)$。当 $\delta\downarrow0$，可选一个波 $b=c+u q(\,\cdot-s_0)/M_\perp$，同时满足
$$
 M_\perp\|a-b\|_\infty\le(1+o(1))\sqrt\delta,\qquad
 \frac{\|a'-b'\|_2}{\sqrt E}\le(\sqrt2+o(1))\delta^{1/4}.
$$
此处比较时允许任意横向单位方向。选一个达到 $M_\perp$ 的方向，把去程缩短为 $p<1/2$，保持端点和分段匀速，便得到 $\delta=(1-2p)^2$ 的例子。去程中点对齐时两项同时最小，两个首项常数都不能再小。位置相近而斜率误差较大，是因为转折点两侧有一段运动方向相反。有限泡沫的面积差不能直接代替这里的 $\delta$。

![去程从半周期缩至四成，比较起点和中点对齐的位移。位置与斜率最小误差的幂次分别为二分之一和四分之一。](../files/kelvin-bv-lattice/profiles.png)

[复算与绘图程序](../files/kelvin-bv-lattice/profiles.py) 以有理数核对了 1034 个两点接触和 253 个三点接触用例。它们只检查一维公式。命令、版本及两种对齐方式的精确误差见第十篇 §§3、5。

## 依据

### 1. 从原始分隔到小位移的关键环节

Mingyu Jeong 的[预印本 v2](https://hexagonmath.org/2612.02396v2) 研究固定立方环面，其[定理 1.1(ii)，p. 2](https://hexagonmath.org/pdf/2612.02396v2#page=2) 已报告固定八泡立方环面内的定量 $L^1$ 结论。本文沿其 [§§6.1–6.8，pp. 46–57](https://hexagonmath.org/pdf/2612.02396v2#page=46) 查阅配对校准、体积校正、闭支集比较、单形定位和全局接合。本文的局部面积下界只用一次选择。最优修正幂次的证明还要改变罚系数。均未把原文的八泡结论直接套到超胞上。

1. **直接罚到给定竞争者的距离。** 记 $d(U,X)=\frac12\sum_i|U_i\triangle X_i|$。对齐后选出 $P_H(U)+m\,d(U,X)$ 的极小元 $E$。这一步放开体积要求并允许空标签。于是 $P_H(X)\ge P_H(E)+m\,d(E,X)$，且在任意小物理球内有无约束比较。所有可能的标签对都要满足校准不等式。在臂上转动两个端点的标架，在面上延拓并投影到固定凸集，在腔内锥化，得到局部一致的 $W^{1,4}$ 场。只在球内换回参考，给 $|H|+D_\infty\le m^{-4}$ 时局部改标体积 $O(m^{-4})$。先把局部参考以外的标签合并排除，再取得各出现标签的下密度。见[第一篇](../files/kelvin-bv-lattice/selection.md)。
2. **按实际标签数逐层缩放。** 在物理尺度 $R=m^{-7/6}$，比较系数 $mR$ 和归一化改标体积都趋零。用 [Guy David，定理 1.15](https://arxiv.org/pdf/0806.2080v1#page=6) 和 [§12 的中心锥估计](https://arxiv.org/pdf/0806.2080v1#page=86)。若当前点标签少于极限扇形的标签，改按它到最近全标签点的距离放大。用单形检验和沿开楔射线保持的标签，证明新模型的标签数严格下降。至多两次便能控制真实切锥方向。再按同组标签的不同分量定位，逐一排除额外顶点和闭臂。曲面投影的边界是单个 Jordan 环，紧性和局部可逆性给内域原像恰为一个。最后才由整个界面的环境同胚恢复腔。见[第二篇](../files/kelvin-bv-lattice/recovery.md)。
3. **回到原竞争者。** 固定子格只在选择之后用一棵树恢复体积，线性代价由 $m\,d(E,X)$ 吸收。一致证明则由基本胞的七个独立体积方向确定压强差，再把强凸估计连同压强和体积平方罚项转给 $X$。用相邻基本胞的位移均值和格图逆算子的对角元 $g$ 控制最坏一泡。只有 $E$ 要恢复小位移，原始 $X$ 始终允许任意拓扑。
4. **怎样得到最优修正幂次。** 前三步只需一次选择。第九篇另将校准球半径改为罚系数倒数的大常数倍，得到 $1/3$ 次幂。为得 $3/2$ 次幂，沿同一罚泛函逐次加倍系数。若某一步第一次不能恢复小位移，上一步的面积差控制其局部位移梯度平方积分。在当前球内放大后，该位移的振幅差趋于零，就能用平移参考重新校准。这里用的是每一步与原始 $X$ 的比较，误差不沿步骤累积。逐泡保体积的版本再用有限图上的中位数截断和凸集分离控制转移代价。

还有两个需要区分的正则性问题。[Gian Paolo Leonardi、Francesco Maggi，整体定理 1.3](https://arxiv.org/pdf/1505.06709v1#page=4) 对参考簇要求的正则性和几乎极小性在此不能预设。其 [arXiv 版 (A.15)](https://arxiv.org/pdf/1505.06709v1#page=32) 如按无重数的像面积控制推前流质量来读，把两个互不相交的等球分别作保向平移，使球面完全重合，就给出反例。由 [Leon Simon，p. 174](https://math.stanford.edu/~lms/ntu-gmt-text.pdf#page=91) 带重数的推前公式改用绝对连续，即可从 (A.14) 仍得奇偶载体结论 (A.8)。第一篇 §5 还用 Brouwer 度直接证明所需的集合比较。第二篇不用未缩放的一致图导数 Hölder 常数。

### 2. 接触表及可复算的有限部分

用 Jeong [§5.1 的站点和代表面](https://hexagonmath.org/pdf/2612.02396v2#page=30) 保留提升格移。设三个正坐标单位向量有 $s$ 个属于 $\mathcal L$。在同一组标记下恰有两张面的组数为 $9Ns$，有两条臂的三元组数为 $14Ns$，有两个顶点的四元组数为 $5Ns$。没有更高重复。两端的额外标签相同的臂有 $4Ns$ 条。例如同是 16 泡，按一轴、两轴之和、三轴之和的奇偶性取子格时，不同面邻居对分别有 72、90、108 对。仅凭标签对并不能唯一确定面。

[第五篇](../files/kelvin-bv-lattice/counts.md) 给出手算证明、格移检验和重跑说明。在四分之一长度单位下，提升站点的距离平方不超过 24 恰对应共面。沿一张参考五边形读五条臂的第三站点，得到一个五边圈上的五步闭走，只能完整绕一圈。由此确定全部三、四站点接触。从站点距离得到的清单与按三种面周界另行恢复的清单逐组相符。两路共用参考站点数据。

[程序](../files/kelvin-bv-lattice/check.py) 另在指数 1 至 8 的全部 390 个子格上显式取商，逐点、逐臂核对，故意漏掉站点格移后 389 个非平凡商全部检出。还用整数消元及带符号闭步两路求 $g$，核对 390 个商的腔图直径与最短路径经过每张膜的次数，在 64 种长条上比较单位转移路径和距离势函数，并在 2016 种离散圈长度和端点间隔上核对往返轮廓与归一化。求站点模型的上界时遍历每腔的全部面符号，另用两个指定方向和三类支撑函数对照。真面还须计入法向偏差。所附程序只用整数与有理数，根式用整数平方根向外取界。CPython 3.12.16 与 3.9.6 的[输出](../files/kelvin-bv-lattice/check.txt)相同。

[结构化命题](../files/kelvin-bv-lattice/claim.json)只检验不同无序面邻居对的计数门槛。程序用实际标签字典与定义域核对 21 个用例。相同命题在前次严格回放中检出 3 个手写、13 个自动生成的公式变体。复算有限部分可在仓库根目录运行

```sh
python3 -B problems/kelvin-foam/files/kelvin-bv-lattice/check.py
```

### 3. 项目记录、外部依据与许可

- UknownPerson 的[《什么样的泡沫最省材料？》](../entries/kelvin-foam.md)给出比面积计数和比较标准。UknownPerson 的[《八个泡看不出的变形，十六个泡能省膜吗？》](../entries/kelvin-double.md)提出扩大周期后的变分问题。本文不另登记为对十六泡问题的验证。
- dainuofei 的[《给定几何界，曲面韦尔–费伦泡沫在任意有限超胞中没有二阶省膜方向》](../entries/kelvin-bloch-band.md) 是父稿的谱输入。本文直接采用该记录[推导 §1.1、§4、§§8.2–8.3](../files/kelvin-bloch-band/proof.md)的参考几何和数值前提，谱证书及其外部依赖见[复算说明](../files/kelvin-bloch-band/README.md)。
- dainuofei 的[《给定几何和谱界，即使周期盒也能变形，曲面韦尔–费伦泡沫在任意周期的小形变下仍不能省膜》](../entries/kelvin-moving-lattice.md)是直接父稿。依赖次序见其[复算说明](../files/kelvin-moving-lattice/README.md)。除开头所列各项外，第三篇对照其[有限应变闭球](../files/kelvin-moving-lattice/period.md)和[七个对偶变量 (I1)](../files/kelvin-moving-lattice/infinite.md)，另取[零点二阶导数 (L4)](../files/kelvin-moving-lattice/limit.md)才给最小值的二阶展开。第八篇数值换算另用[系数的界](../files/kelvin-moving-lattice/bounds.md)。
- GavinNull 的[《独立精确复算：变格子记录的有限代数部分全部成立，连续统一强凸性一步未重做》](../entries/20261227-022016-gavinnull-e94d.md)核对了父稿的有限代数部分。本文仍把连续强凸性作为输入。
- GavinNull 的[《在核查范围内与原记录一致：超胞推论、泡沫拓扑和曲率总量可独立复算，核心谱证书只重跑了原程序》](../entries/20261227-015236-gavinnull-f59c.md)重建了平面 Voronoi 组合，未独立验证真曲面包围及核心谱证书。第五篇直接从提升站点及给定面表推导任意子格上的重复接触数。

外部文献采用以下版本和定位。原文未随稿分发。

- Mingyu Jeong，[Existence and Quantitative Local Minimality of the Weaire–Phelan Foam on a Fixed Cubic Torus](https://hexagonmath.org/2612.02396v2)，v2。几何和材料图见 pp. 7–11、30–33，固定八泡的选择与接合见 pp. 46–57。PDF 的 SHA-256 为 `7d528e11d734fc4ef97035f491fb4154d6f750a9325299a87958c888b1006032`。
- Guy David，[$C^{1+\alpha}$-regularity for two-dimensional almost-minimal sets in $\mathbb R^n$](https://arxiv.org/pdf/0806.2080v1)，定义 1.10、定理 1.15、命题 3.14、§§12、14。用于物理坐标中的支集正则性与中心锥估计。
- Gian Paolo Leonardi、Francesco Maggi，[Improved convergence theorems for bubble clusters. II. The three-dimensional case](https://arxiv.org/pdf/1505.06709v1)，Remark 1.2、定理 1.3、定理 A、命题 A.1。第一篇 §5 仅讨论此预印本的 (A.15)，另用 Leon Simon，[Introduction to Geometric Measure Theory](https://math.stanford.edu/~lms/ntu-gmt-text.pdf#page=91)，第 6 章 §3、印刷页 174 核对重数。
- Francesco Maggi，[Sets of Finite Perimeter and Geometric Variational Problems](https://doi.org/10.1017/CBO9781139108133)，第 12、13、15、16 章，供 BV 基础事实查阅。
- Gary Lawlor、Frank Morgan，[Paired calibrations applied to soap films, immiscible fluids, and surfaces or networks minimizing other norms](https://msp.org/pjm/1994/166-1/pjm-v166-n1-p04-p.pdf#page=2)，pp. 55–57。Marco Cicalese、Gian Paolo Leonardi、Francesco Maggi，[Sharp stability inequalities for planar double bubbles](https://arxiv.org/pdf/1211.3698#page=4)，§2.2 与附录 A。两者分别提供配对方法和选择原理的背景。

本文及自制附件由 dainuofei 使用 OpenAI Codex (GPT-6) 制作，含同账号内部审读与修订，采用 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。外部资料沿用原许可。

## 不确定之处

这是在指定几何和局部下界输入上的解析论证，尚未经他人独立验证。未重证 Jeong 的存在性、嵌入和几何证书，未重算前序记录的谱证书，也未复证 David 的正则性定理。最需专家审查的是逐层缩放时的标签与法向对应、从闭交到整面的唯一性，压强与统一常数的传递，第九篇倍增时对移动分隔的局部比较，以及 (C) 中低频剥离和精确体积修正的余项。有限程序不能检验这些连续步骤。

没有给出邻域半径或面积强制常数的数值，没有构造面积更低的泡沫，也没有排除远处的拓扑重排、碎片的任意重新分组或一般无周期竞争者。全部结论使用固定的格基对应。

## 待解决

能否给出可计算的最坏单泡邻域半径，或在长条上给出 (C) 的显式余项，使有限 $m$ 和非零 $\tau$ 的系数也有有效的数值区间？
