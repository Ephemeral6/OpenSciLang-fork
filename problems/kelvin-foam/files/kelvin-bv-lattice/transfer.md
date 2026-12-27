# 三　将面积下界转给原竞争者

[返回主文](../../entries/kelvin-bv-lattice.md) · [一　选择与校准](selection.md) · [二　恢复标记](recovery.md) · [四　标记误差](labels.md)

格应变一律记 $H$ 或 $T$，对应父稿的对称无迹矩阵 $S$。课题的比面积写作 $\mathcal S$。除明确标出的依赖外，本篇使用[选择引理](selection.md)及其几何条件。引理的[几何证明](recovery.md)不使用本篇任何结论。

## 1. 距离与两个层次的输入

在参考环面 $M$ 上，给定每泡体积 1 的目标分隔 $Z$ 和任意分隔 $X$，定义
$$
 b_i(a;X,Z)=|(Z_i+a)\setminus X_i|,\qquad
 D_p(X,Z)=\min_{a\in M}\|(b_i(a;X,Z))_i\|_{\ell^p},\quad p=1,2,\infty .
$$
各范数不除泡数。允许三个极小平移不同，每次对全部标签用同一平移，不作重标。各 $b_i$ 都在 $[0,1]$ 中。逐项有
$$
 2b_i(a;X,Z)=|X_i\triangle(Z_i+a)|-(|X_i|-1).
$$
故 $D_1=\min_a d(X,Z+a)$，因为最后一项之和为零。它逐项消失需要等体积。对体积不等的中间分隔只用上述单边量，尤其不交换 $X,Z$。若 $D_\infty=0$，则每个平移目标腔都包含于对应实占集合中，分隔覆盖且总量相同强迫逐项相等。这里 $D_1(X,\mathcal C)$ 就是变格子研究的 $D_N$。与 $H$ 无关的拉回比较，等于把双方都用 $e^H$ 推到物理环面再比。

令 $G=\mathbb Z^3/\mathcal L$，$N=|G|$。其特征标为 $\chi_\theta(j)=e^{i\pi\theta\cdot j}$，$\theta\cdot\mathcal L\subset2\mathbb Z$，取模 2 的代表于 $[-1,1]^3$，端点只取其一。记
$$
 \rho=\min(\{1\}\cup\{|\theta|:\theta\ne0\}),\qquad
 \lambda_\theta=4\sum_{l=1}^3\sin^2(\pi\theta_l/2),\qquad
 g=\frac1N\sum_{\theta\ne0}\lambda_\theta^{-1}.
$$
$n=8N$，每泡体积 1 时，$\mathcal S_H(X)=2P_H(X)/n=P_H(X)/(4N)$，$\mathcal S_*=F/4$。设
$$
 \mathcal D(X,Z)=\rho^2 D_2(X,Z)^2+\frac{D_\infty(X,Z)^2}{1+g}.
 \tag{14}
$$
特别地 $D_2^2\ge D_1^2/(8N)$。$N=1$ 时 $\rho=1,\ g=0$。

* **固定子格的主结论只需 (P7)。** 假定对 $U=(I+\psi)\mathcal C$、$\psi$ 周期且 Lipschitz 常数很小、全部腔体积为 1、$|H|$ 很小，有
$$
 \mathcal S_H(U)-\mathcal S_*
 \ge c_7\left(|H|^2+\rho^2(D_1(U,\mathcal C)/N)^2\right).              \tag{15}
$$
输入见 [变格子研究，统一邻域 §4 (P7)](../kelvin-moving-lattice/stability.md)。只走这条路线时 $c_7>0$ 可以依赖子格。
* **一致邻域和非零应变的加强结论**另用同一研究的 [变分 §0–1](../kelvin-moving-lattice/variation.md)、[规范 (G5)–(G7)](../kelvin-moving-lattice/gauge.md) 和 [体积界、强凸性 (P4)–(P5)](../kelvin-moving-lattice/stability.md)。第 3 节列出具体输入。基本胞的七个压强变量、对所有体积的位移下界已见该研究[非周期推论 §1 (I1)](../kelvin-moving-lattice/infinite.md)，闭球值的强凸性和导数已见[有限应变 §4](../kelvin-moving-lattice/period.md)。这里另外证明在足够小应变下可用体积差的小邻域代替梯度闭球，给出实际物理压强及容许拓扑变化的比较。这条路线本身可推出所需的 (15)。

## 2. 只用 (15) 的固定子格转移

**结论。** 对每个固定子格，存在 $\delta_{\mathcal L}>0$，使 $|H|+D_\infty(X,\mathcal C)\le\delta_{\mathcal L}$ 时，任意逐泡体积 1 的有限周长分隔 $X$ 都满足原系数的 (15)。特别可改用更小的 $|H|+D_1(X,\mathcal C)$ 邻域。降低系数后，取等恰在 $H=0$ 且 $X$ 是按标记的参考平移时。

证明时取第一篇中的 $m$ 充分大并固定，取 $\delta_{\mathcal L}=m^{-4}$。先平移对齐。选择得到 $E$，令 $e=d(E,X)$。由 (3)，$P_H(E)$ 一致有界，$E$ 以小 Lipschitz 位移趋近参考。这里只固定子格。其体积向量与目标的差满足
$$
 \sum_i\big||E_i|-1\big|\le 2e .
$$
还需知道体积偏差本身趋零，这由 (3) 给出，亦可用 $e\le d(E,\mathcal C)+8N m^{-4}=o(1)$。

**在选择之后校正。** 在参考环面腔邻接图上取生成树。每条树边选一张膜的内点，用支集限于小邻域的光滑场，穿过该面且通量归一化。取邻域避开全部别的面，故体积导数列恰为相应的有向关联列。树有 $8N-1$ 条边，删去一行后的方阵 $B$ 可逆，依次删叶即可验证。流的复合记 $\Phi_\tau$。在 $E$ 上删同行后的体积增量 $V_E(\tau)$ 各行是 $\det D\Phi_\tau-1$ 在对应腔上的积分。导数在零处随 $d(E,\mathcal C)\to0$ 趋于 $B$，二阶导数在一小参数盒上一致有界。取小盒使 $\|I-B^{-1}D V_E\|\le1/2$。对所需增量 $w$，压缩映射 $\tau\mapsto\tau+B^{-1}(w-V_E(\tau))$ 在半径 $2\|B^{-1}\|\,|w|$ 的闭球内有不动点。末行由总量给出。于是
$$
 E'=\Phi_\tau E,\qquad |E'_i|=1,\qquad
 |\tau|\le C_{\mathcal L} e,\qquad
 |P_H(E')-P_H(E)|+d(E',E)\le C_{\mathcal L}e.                  \tag{16}
$$
面积用物理复合 $e^H\Phi_\tau e^{-H}$ 的余子式界，距离用流扫过的体积，均由 $C|\tau|$ 乘有界周长控制。该距离估计也可对指标光滑逼近后沿逆流积分。实际位移仍有小 Lipschitz 常数。这里只需一棵树，任何球内替换早已在不限制体积的类中完成。校正论点与 [Jeong，Proposition 6.2，pp. 48–50](https://hexagonmath.org/pdf/2612.02396v2#page=48) 相同，使用位置不同。

用 (3)、(16) 和对 $E'$ 的 (15)，
$$
 P_H(X)-NF\ge 4c_7\!\left(N|H|^2+\frac{\rho^2}N D_1(E',\mathcal C)^2\right)
                   +(m-C_{\mathcal L})e .
$$
$|D_1(E',\mathcal C)-D_1(X,\mathcal C)|\le(1+C_{\mathcal L})e$，而 $D_1\le8N$。故把右端的距离换回 $X$ 至多损失 $64 c_7(1+C_{\mathcal L})e$。取 $m$ 大到吸收并保留 $me/2$ 即可。不存在先假定原竞争者有小梯度的环节。

## 3. 一致结论所用的强凸输入

以下常数 $c,C_0$ 可逐式改变，均与覆盖和标签数无关。写 $Y$ 为变格子研究中线性规范的共同面位移，$D$ 表示参考面切向导数。用到的输入如下。

1. 每个如 (3) 的小 Lipschitz 位移可按 (G5) **保持每个像腔**重新选点，得到 $\|DY\|_\infty=o(1)$ 的规范位移，反向小梯度规范场也可实现。线性的是规范条件和法向到向量的提升，规范空间含常平移，与基本胞平移和周期复制相容。保像的重参数化不要求线性。(G5) 还给 $\|Y-\psi\|_\infty\le C_0\operatorname{Lip}\psi$，不能由此照搬 $\psi$ 的振幅阶。面面积和闭腔体积由 (G6)–(G7) 计算，包含不保体积的场。写 $A_N(H,Y)$ 为面积，$v_i(Y)=V_i(Y)-1$ 为体积偏差，$\sum_i v_i=0$。
2. 取参考压强 $p$，按八泡复制，法向 $\nu_{ij}$ 从 $i$ 到 $j$，$\operatorname{div}_\Sigma\nu_{ij}=p_i-p_j$。用无迹对称对数应变时，外因子行列式恒为一，$v$ 对 $H$ 无依赖。可取变分 §1 的共同常数，任何统一平移压强的结果相同。按 (P5) 先选足够大的固定 $K_0>0$，再选梯度和应变范围，写
$$
 \phi_q(v)=-q\cdot v+\tfrac{K_0}2\|v\|_2^2,\qquad
 \mathcal B_N^q(H,Y)=A_N(H,Y)+\phi_q(v(Y)).
$$
$\mathcal B_N^p$ 在 $(0,0)$ 驻定。对某固定小的 $|H|,\|DY\|_\infty$ 范围和任意规范增量 $(L,W)$，
$$
 c(N|L|^2+\|DW\|_2^2)
 \le \mathrm d^2\mathcal B_N^p[(L,W),(L,W)]
 \le C_0(N|L|^2+\|DW\|_2^2).                                    \tag{17}
$$
(P5) 对不保体积的规范场也成立，这里舍去了两个附加强制项。由 (P4)，$\sum_i|\mathrm d^2 V_i[W,W]|\le C_0\|DW\|_2^2$，故对 $\|q-p\|_\infty$ 足够小仍有 (17)，放宽固定常数即可。面积对应的上界也成立。这些是在逐面 Lipschitz 场的线段上使用的微分。
3. 规范空间含逐张面内紧支的固定投影竖直鼓包。这由规范 (G1) 的零边迹给出。在基本胞取七个这样的鼓包 $Z_j$，分别在树边上且归一化，$\mathrm d v(0)Z_j$ 为相应关联列。由 (P4) 在小梯度场上仍是零和空间的一组基，逆一致有界。

[第四篇 §1](labels.md) 证明小梯度规范位移 $Y,U$ 给出的标记像 $E,Z$ 满足
$$
                   \mathcal D(E,Z)\le C_0\|D(Y-U)\|_2^2 .       \tag{18}
$$
不要求 $E$ 体积正确，$Z$ 的每泡体积为 1。由 (17) 从驻点沿线段积分，取 $U=0$，(18) 即给出 (15) 的小位移输入。这里没有用一般 BV 分隔的稳定性。

## 4. 在基本胞取得真正的内点

固定 $N=1$。先在 §2 的八泡半径内取固定 $0<\eta<\delta_{\mathbb Z^3}/2$，在 $D_1(X,\mathcal C)\le\eta$ 的逐泡等体积 BV 分隔中极小化 $P_T$，$T$ 是指定的小应变。直接法得极小元 $X_T$。写 $\mu(T)=P_T(X_T)$。由 (17) 的上界和驻定性，试 $\mathcal C$ 得 $\mu(T)\le F+C_0|T|^2$。取 $\eta$ 足够小再取 $T$ 小，第 2 节给
$$
 D_1(X_T,\mathcal C)\le C_0|T|.
$$
此处只调用已对固定八泡证明的 (15)。因而极小元在距离约束的内部。$T=0$ 取 $X_0=\mathcal C$。

对 $T\to0$ 的非零序列，在 $X_T$ 上用 (2)，例如 $m=(|T|+D_\infty(X_T,\mathcal C))^{-1/4}$。再对选出的 $E$ 用 (16)。矫正后的 $E'$ 仍满足 $D_1(E',\mathcal C)<\eta$。于是
$$
 \mu(T)\le P_T(E')\le \mu(T)-(m-C_0)d(E,X_T).
$$
充分小时必有 $d(E,X_T)=0$。$T=0$ 时对 $\mathcal C$ 以任意充分大的 $m$ 作同一比较，也得到所选极小元与参考一致。因此 $e^T X_T$ 自身有物理标准锥的局部正则性，对齐后有小 Lipschitz 表示。此推论对任意极小元成立。用 (G5) 得基本周期规范表示 $Y_T$，$\|D Y_T\|_\infty=o(1)$。减去骨架均值，这是一个共同平移。由 (17) 在原点展开又有
$$
                  \|D Y_T\|_2\le C_0 |T|.
$$
指定 $X_T$ 为这样平移后的代表。向任何超胞复制时用该小位移将各**整腔提升**送到目标，记成 $X_T^{\mathcal L}$，各泡体积仍为 1。直接把八个指标函数作周期延拓会把多个标签合在一起。小位移一致趋零，故 $\sup_{\mathcal L}D_\infty(X_T^{\mathcal L},\mathcal C)\to0$。例如每个整腔的差集包含在参考腔壁的趋零厚度邻域内。

**压强。** 在 $Y_T$ 附近，沿任一有限组规范方向的微小变化都能在前述小梯度球内实现，而且保持 $D_1<\eta$。利用七个 $Z_j$ 和有限维隐函数定理，每个 $\ker\mathrm d v(Y_T)$ 内的规范方向能成为严格保体积的可行初速。故存在唯一零和向量 $\lambda(T)$ 使对所有规范增量 $W$，
$$
 \partial_Y\mathcal B_1^p(T,Y_T)[W]=\lambda(T)\cdot\mathrm d v(Y_T)[W].
$$
确实，左边消灭核，取七列决定线性泛函。由 (17) 上界的极化及原点驻定，左边在七列上是 $O(|T|+\|D Y_T\|_2)$，故 $|\lambda(T)|\le C_0 |T|$。定
$$
 q(T)=p+\lambda(T),\qquad
 \sigma(T):L=\partial_H A_1(T,Y_T)[L]\quad(L=L^t,\ \operatorname{tr}L=0).
$$
取 $\sigma(T)$ 也是无迹对称矩阵，冒号表示 Frobenius 内积。这样 $\partial_Y\mathcal B_1^{q(T)}(T,Y_T)=0$，$\sigma(0)=0$。在超胞中复制 $q(T)$ 和 $Y_T$，对任意规范增量先取基本胞平移平均，一阶微分的位移部分仍为零，格子部分为 $N\sigma(T)$。这一步没有令不同种类的腔压强相等，也未假定非零应变时格子驻定。

## 5. 格应变与标记的共同下界

**一致结论。** 存在与子格无关的 $\delta_X>0$、$0<\delta_T<\delta_X/2$ 和 $c>0$，使
$$
 |H|+D_\infty(X,\mathcal C)\le\delta_X,\qquad |T|\le\delta_T
$$
时，任意标记有限周长分隔 $X$，记 $v_X=(|X_i|-1)_i$，都有
$$
 \boxed{\begin{aligned}
 P_H(X)+\phi_{q(T)}(v_X)
 &\ \ge\ N\mu(T)+N\sigma(T):(H-T) \\
 &\qquad +c\,\big\{N|H-T|^2+\mathcal D(X,X_T^{\mathcal L})\big\}.
 \end{aligned}}                                                   \tag{19}
$$
使用 $q(T)$ 的基本胞复制。式中 $X_T^{\mathcal L}$ 和 $X$ 比较的是各自拉回后的标记，不能在两个不同的物理环面上直接取差集。

**证明。** 先在小梯度规范场 $Y$ 上用 (17)，从 $(T,Y_T^{\rm per})$ 向 $(H,Y)$ 作线段积分。对 $E=(I+Y)\mathcal C$ 得
$$
 P_H(E)+\phi_{q(T)}(v_E)\ \ge\ N\mu(T)+N\sigma(T):(H-T)
       +c_1(N|H-T|^2+\|D(Y-Y_T^{\rm per})\|_2^2).                \tag{20}
$$
这里 $E$ 任意体积，整个线段不需要可行。保留一半梯度项，对另一半用 (18) 即得所需的 $\mathcal D(E,X_T^{\mathcal L})$。

取一个充分大的 $m$，将 $\delta_X$ 限制在 $m^{-4}$ 以内。对 $X$ 选择一次，(3) 和 (G5) 一致给出满足 (20) 的 $E$。以下估计处理 $e=d(E,X)$ 可能随 $N$ 增长的情况。首先
$$
 \phi_{q(T)}(v_X)-\phi_{q(T)}(v_E)
 =(-q(T)+K_0v_E)\cdot(v_X-v_E)+\tfrac{K_0}2\|v_X-v_E\|_2^2
 \ge -C_0 e .                                                     \tag{21}
$$
因为 $q(T)$ 和 $v_E$ 在 $\ell^\infty$ 一致有界，后者由 (3) 的双 Lipschitz 体积界得到。而 $\|v_X-v_E\|_1\le2e$。不需要对 $v_X$ 假定逐项上界。第二，对任一逐泡体积 1 的 $Z$ 及共同的平移 $a$，由 $0\le b_i\le1$ 得
$$
 b_i(a;X,Z)^2\le b_i(a;E,Z)^2+2|E_i\setminus X_i|.
$$
对右边求和或取最大值，误差都至多 $2e$。再分别取最优平移，得 $\mathcal D(X,Z)\le\mathcal D(E,Z)+4e$。与 (3)、(20)、(21) 合用，取 $m$ 足够大，甚至在 (19) 右端还可保留 $m e/2$。常数的次序是先固定 (17) 的范围和第 4 节的基本胞分支，再固定所有吸收误差所用的界，最后选 $m$ 和 $\delta_X$。再取 $\delta_T$ 充分小，使所有 $|T|\le\delta_T$ 满足
$$
 \sup_{\mathcal L}D_\infty(X_T^{\mathcal L},\mathcal C)<\delta_X/2 .
$$
全过程无需在 $8N$ 行体积约束上求统一右逆。

**还可读出两个较细的量。** 记 $\Delta_T$ 为 (19) 左端减 $N\mu(T)+N\sigma(T):(H-T)$，令 $\varepsilon=|H|+D_\infty(X,\mathcal C)>0$。上述吸收对足够大的所有 $m$ 成立，可直接取 $m=\varepsilon^{-1/4}$。在把 (20) 的梯度换成距离之前就有
$$
 \Delta_T\ge c_1\big(N|H-T|^2+\|D(Y-Y_T^{\rm per})\|_2^2\big)
                  +\tfrac m2 d(E,X).
$$
所以在原来的共同对齐下，存在保持参考拓扑和所有标签的 $E=(I+\psi)\mathcal C$，使
$$
 \|\psi\|_\infty\le C_0\varepsilon^{1/3},\qquad
 \operatorname{Lip}\psi=o(1),\qquad d(E,X)\le 2\varepsilon^{1/4}\Delta_T.
$$
振幅来自第二篇 §5 的 $O(h)$，指重参数化之前的环境位移 $\psi$。$E$ 不一定逐泡等体积。只用 (15) 且固定子格时，第三篇 §2 的同一个吸收也可留出 $m e/2$，从而对等体积 $X$ 可取校正过的 $E'$，有 $d(E',X)\le C_{\mathcal L}\varepsilon^{1/4}(P_H(X)-NF)$。位移振幅仍是 $O_{\mathcal L}(\varepsilon^{1/3})$，因为 (8) 覆盖整个固定环面给 $e=O_{\mathcal L}(\varepsilon)$，校正只移动 $O_{\mathcal L}(e)$。

再取 $Z=X_T^{\mathcal L}$，按第四篇 (25) 选真实向量 $a_j$，即 $Y-Y_T^{\rm per}$ 的锚面平均值。由 (24) 和逐项距离估计有
$$
 \sum_{j,b}|(Z_{j,b}+a_j)\setminus X_{j,b}|^2
        +\sum_{j,l}|a_{j+e_l}-a_j|^2
 \le C_0\Delta_T.
$$
这一步还没用整个商的 Poincaré 不等式。它同时控制同胞八个标签的相对错位和相邻胞之间的平移差，常数没有长波损失。若 $\varepsilon=0$，对齐后 $X=\mathcal C$，可取 $E=X$ 并直接用 (20)。

取 $T=0$，若 $X$ 体积正确，则
$$
 \mathcal S_H(X)-\mathcal S_*
 \ge c_2\left(|H|^2+\rho^2\frac{D_2(X,\mathcal C)^2}{N}
                   +\frac{D_\infty(X,\mathcal C)^2}{N(1+g)}\right).       \tag{22}
$$
右边为零恰在格子仅转动且分隔为一个标记平移时。若要求不等式本身也只在此时取等，把 $c_2$ 减半。该邻域按最坏单泡误差取，一致于所有有限覆盖。不能随意改成 $D_1/N$ 的统一邻域，见[第四篇 §3](labels.md)。

## 6. 固定小应变下的含义

在 (19) 的邻域内取 $H=T$。即 $|T|\le\delta_T$ 且 $|T|+D_\infty(X,\mathcal C)\le\delta_X$ 时，每个逐标签体积为 1 的竞争者满足
$$
 P_T(X)-N\mu(T)\ge c\,\mathcal D(X,X_T^{\mathcal L}).             \tag{23}
$$
由 §5 留出的余量，$X_T^{\mathcal L}$ 在此邻域内部。因此在此域内，各超胞每基本胞的最小值同为 $\mu(T)$，最小元按标记只差共同平移。去掉邻域会使 (23) 失效，取 $T=0$ 交换两个整腔标签的[例子](labels.md)就有面积差零而 $\mathcal D>0$。用 $N=1$ 也知第 4 节任取的极小元在平移意义下唯一。对任一**预先固定的充分小正半径** $r$，只要 $|T|$ 相应充分小，就有 $\mu(T)=m_r(T)$，其中 $m_r$ 是 [变格子研究，有限应变 §§1–4](../kelvin-moving-lattice/period.md) 的基本胞小梯度闭球最小值。事实上 $\|DY_T\|_\infty<r$，且 (20) 对该闭球中全部可行场成立。故在这个应变范围内，最小元确在梯度约束内点。这里没有断言可让 $r$ 比 $|T|$ 任意快地趋零。

若再接受 [dainuofei，半径与极限 §3 (L4)](../kelvin-moving-lattice/limit.md)，即可原样转移其应变二阶导数。取任一上述固定 $r$，在小应变开球上两个函数相同。用 $T_d,T_o$ 表示对角和非对角部分，$\eta_d,\eta_o$ 沿用该文定义，则 BV 邻域内的最小比面积满足
$$
 \min_X \mathcal S_T(X)=\frac{\mu(T)}4
 =\mathcal S_*+\frac{F}{12}
       \big(\eta_o|T_o|^2+\eta_d|T_d|^2\big)+o(|T|^2).
$$
这里在 $|T|+D_\infty(X,\mathcal C)\le\delta_X$ 内逐泡保体积，余项可同时用于所有有限覆盖，因为最小值函数完全相同。因子来自该文的 $Z=F/3$、二阶 Taylor 系数及比面积除数 4。二阶公式来自 (L4)，本节给出其对容许改变拓扑的局部极小值的解释。

对基本胞 (20) 先在 $(T,Y_T)$ 处取 $H=T, Y=Y_U$，再交换 $T,U$ 相加。两端体积正确，得到
$$
 2c_1\|D(Y_U-Y_T)\|_2^2
 \le A_1(T,Y_U)-A_1(T,Y_T)+A_1(U,Y_T)-A_1(U,Y_U)
 \le C_0 |T-U|\,\|D(Y_U-Y_T)\|_2 .
$$
最后用 (17) 的混合微分界。故 $\sigma$ 是 Lipschitz 的。七列上的体积导数和 $\partial_Y\mathcal B_1^p(T,Y_T)$ 也随 $T$ Lipschitz 变化，分别由 (P4) 的极化和 (17) 得到。七列的逆一致有界，故 $q(T)$ 在所选共同常数下也为 Lipschitz。用 (19) 取 $N=1,H=U,X=X_U$，再交换 $T,U$，两切线夹逼给 $\mathrm d\mu(T)=\sigma(T)$，$\mu$ 在对数应变上 $C^{1,1}$ 且强凸。这与先前闭球结论相容，此处给出无梯度和拓扑限制的局部极小值解释。

最后，(19) 包含体积不等的分隔，因而也确定了**物理**压强差。在任一超胞的 $X_T^{\mathcal L}$ 上取任意光滑物理环境流，拉回到参考环面，在 $H=T$ 用 (19) 并舍去非负的距离项。流足够小时仍在邻域中，对正负时间求导得
$$
 \delta P=\sum_i q_i(T)\,\delta V_i .
$$
平方罚项一阶为零，$\det e^T=1$ 使这里的 $\delta V_i$ 正是物理体积变化。故在开面的弱一阶变分意义下，有向平均曲率（散度约定）是 $q_i(T)-q_j(T)$。共同压强的加法常数在总量固定时不影响结论。角度律来自所选极小元在物理空间的标准切锥。没有对原始的 $X$ 提出压强、平衡或角度假设。

若需要区分同一标签相隔整周期的各个复制，见[第六篇](lifts.md)。若预先固定比较位移的 Lipschitz 上界，[第九篇](repair.md) 在原标记环面上将修正因子从 $\varepsilon^{1/4}$ 改进到单泡改标量的 $1/3$ 次方，并在加强输入下给出 $\Delta_T^{3/2}$ 的总改标量上界。

---

本篇引用 dainuofei 的[《给定几何和谱界，即使周期盒也能变形，曲面韦尔–费伦泡沫在任意周期的小形变下仍不能省膜》](../../entries/kelvin-moving-lattice.md)的[规范与环境实现](../kelvin-moving-lattice/gauge.md)、[统一邻域](../kelvin-moving-lattice/stability.md)及本篇各节分别列出的附加输入。

本文为 dainuofei 的[《允许改变邻接关系时，变格有限超胞中韦尔–费伦泡沫的条件性局部面积下界》](../../entries/kelvin-bv-lattice.md)的附件。作者使用 OpenAI Codex (GPT-6) 完成，推导、程序、用例与输出均采用 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。
