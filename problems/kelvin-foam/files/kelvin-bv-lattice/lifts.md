# 六　把同一标记的各个周期复制也分开

[返回主文](../../entries/kelvin-bv-lattice.md) · [一　选择与校准](selection.md) · [二　恢复标记](recovery.md) · [三　面积下界](transfer.md) · [四　标记误差](labels.md)

前面的问题在环面上提出。本篇考虑另一种更细的标记约定。一个小碎片即使跑到相差**整周期**的同名泡中，仍记作丢失。相应地，同名泡的不同复制之间的膜也要计面积。下面证明两个层次的下界都可原样转移，误差系数仍用给定子格。

## 1. 面积和标记

令 $\Lambda=2\mathcal L$。为每个参考标签 $i$ 固定一个整腔提升 $\widehat C_i\subset\mathbb R^3$，合记为 $\widehat{\mathcal C}$。设 $\widehat X_i$ 是有限体积、有限周长的集合，要求
$$
   \{\widehat X_i+\gamma:1\le i\le8N,\ \gamma\in\Lambda\}
$$
几乎处处无重叠、无空隙地分隔 $\mathbb R^3$。**不限制**直径、分量个数、相邻标签或碎片的所在周期。实际空间再整体作用 $Oe^H$。每个物理周期的单计面积定义为
$$
 \widehat P_H(\widehat X)=\tfrac12\sum_i P_{\mathbb R^3}(e^H\widehat X_i).
$$
这也等于每个物理周期中全部复制的周长测度之和的一半。对每个 $i$ 把半开基本域反向平移、求和即得，边界处的测度只分到一个域。因代表腔的周长和有限，这还给出全部复制的周长和在有界集上有限。体积也按此法求和，故 $\sum_i|\widehat X_i|=8N$。每泡体积 1 时 $\widehat{\mathcal S}_H=\widehat P_H/(4N)$。

对整腔目标 $\widehat Z$（$\widehat{\mathcal C}$ 或用基本周期位移送过去的 $\widehat X_T^{\mathcal L}$），用
$$
 \widehat b_i(a)=|(\widehat Z_i+a)\setminus\widehat X_i|,\qquad
 \widehat D_p(\widehat X,\widehat Z)=\inf_{a\in\mathbb R^3}
                       \|(\widehat b_i(a))_i\|_{\ell^p}.
$$
这里每个集合都在全空间取，$a$ 对全部腔和全部复制相同，不许逐泡另选周期。小误差时确有最优平移，因为平移连续，且当 $|a|\to\infty$ 每一项都趋于 1。还记 $\widehat d(\widehat E,\widehat X)=\tfrac12\sum_i|\widehat E_i\triangle\widehat X_i|$。

**结论。** [第三篇 §2 的固定子格结论](transfer.md)以及在加强输入下的 (19)、(22)、(23) 均成立，把 $P,\mathcal S,D_p$ 在**条件与结论中同时**改为上述带帽量。可缩小邻域，保留 (15) 的 $c_7$。加强结果的常数与子格无关，(19) 的体积偏差取 $|\widehat X_i|-1$。(23) 仍只比较 $|T|\le\delta_T$、$|T|+\widehat D_\infty(\widehat X,\widehat{\mathcal C})\le\delta_X$ 的等体积分隔，半径可再缩小。对标记集合的尾部不作一致紧性假设。

**区分两种约定的例子。** 在一个参考提升腔内取小球 $B_r$。从该腔中挖掉该球，换成 $B_r+\gamma$，其中 $0\ne\gamma\in\Lambda$。对它的所有复制做同样的操作，其余腔不动。这仍是逐泡等体积的分隔。投到原环面，一切与参考相同。在全空间 $H=0$ 时，单计面积却增加 $4\pi r^2$，且 $\widehat D_\infty=|B_r|$。确实，平移为零时可达此值。所有足够小的平移后，目标仍含原处的球。离零较远的平移在某个未动的有界提升腔上有一致正的代价，由平移连续性和有界腔没有非零平移稳定子即知。取 $r$ 充分小。若固定一个整数 $k$，只要 $\gamma\in k\Lambda$，连投到 $\mathbb R^3/(k\Lambda)$ 也看不见这次改动。因而只用某一个更大环面仍不够。

## 2. 在更大的环面选取，保留原有周期作用

先对齐 $\widehat X$，取 $|H|+\widehat D_\infty(\widehat X,\widehat{\mathcal C})\le m^{-4}$。对整数 $k\ge2$，令 $\pi_k$ 是到 $M_k=\mathbb R^3/(k\Lambda)$ 的投影。取 $8Nk^3$ 个标记
$$
   X^k_{i,\gamma}=\pi_k(\widehat X_i+\gamma),\qquad
   \gamma\in\Lambda/k\Lambda .
$$
参考也同样投影。因整族无重叠，每个集合在几乎处处意义下单射投影，体积不变，所得分隔满足第一篇 (1)。面积只有
$$
              k^{-3}P_H(X^k)\le\widehat P_H(\widehat X) .           \tag{32}
$$
可以用商上光滑测试向量场的周长定义验证。场提升到物理空间，乘以渐扩截断并在一个提升腔上分部积分，截断导数的误差因体积有限而趋零。投影会合并某些墙的两侧，未主张取等。

在 $M_k$ 上用第一篇 (2)，额外要求分隔 $U$ 满足
$$
    U_{i,\gamma+\eta}=U_{i,\gamma}+\eta\qquad(\eta\in\Lambda/k\Lambda).
$$
这是对**平移和标记同时作用**的不变性，$X^k$ 也满足。它对 $L^1$ 闭，直接法仍给出极小元 $E^k$，仍允许任意体积和空相。

需要确认第一、二篇的几何证明仍能运行。所有用到的局部替换，包含带切口接缝和 (12) 的度论构造，都可同时在 $k^3$ 个平移像上作，按上式搬运标签。度论构造也只在第一个球选一次标签，不能在各球中各自按编号大小选。物理平移是 $e^H\eta$。因不同中心在物理提升模 $e^H k\Lambda$ 的距离至少 $2e^{-|H|}$，所用小球连同外圈互不干涉。新旧面积差和罚项差都恰乘 $k^3$，消去即是同样的局部比较，特别是 (4) 的局部形式与 (6)。这里没有假定一般的单球替换有上述不变性。第一篇 (5) 只用参考场，不要求场本身在额外作用下不变。此后论证只用这些局部比较和参考几何，所以对 $k$ 一致地得到小位移表示。

还可使表示位移 $\psi_k$ 本身为 $\Lambda$ 周期。第二篇按参考分量小邻域匹配顶点、臂和面，分量的匹配唯一，平移将匹配送到匹配。面内参数化可以有多种选法，不能平均同胚来保持像集。非平凡的群元素不能保持其中一片参考对象不动，因为片的直径小于 $1.78$，该平移移动任何点至少 2。故在各轨道选一个代表，先一致地移送臂参数，再移送相应整面上的对应。这样边界仍共享。最后的环境延拓可用 $M_k$ 上逐坐标 McShane 公式及截断，平移是等距且骨架位移值不变，延拓也不变。于是
$$
 \widehat E_{k,i}=(I+\psi_k)\widehat C_i,\qquad
 E^k_{i,\gamma}=\pi_k(\widehat E_{k,i}+\gamma),\qquad
 \|\psi_k\|_\infty+\operatorname{Lip}\psi_k\le\omega(m),\quad
 \omega(m)\to0.
$$
每个 $\widehat E_{k,i}$ 仍在原站点半径 $.94$ 的球内，所以在 (32) 对这些像腔有等号。

## 3. 取极限后再用给定子格的下界

固定 $m$、给定子格和原始分隔，令 $k\to\infty$。由原环面紧性，取子列使 $\psi_k$ 一致收敛到 $\Lambda$ 周期的 $\psi$，同一小 Lipschitz 界保持。于是 $\widehat E_{k,i}$ 按 $L^1(\mathbb R^3)$ 收敛到 $\widehat E_i=(I+\psi)\widehat C_i$。例如用一致双 Lipschitz 逆及边界零体积即可。

由 (32) 和选择中的整体比较，
$$
 \widehat P_H(\widehat X)
 \ge \widehat P_H(\widehat E_k)
   +\frac m2\sum_i|\pi_k(\widehat E_{k,i})\triangle\pi_k(\widehat X_i)|.
$$
投影后的对称差在极限恢复原空间的对称差。事实上投影保持两边体积，交集比原来多出的量至多为
$$
 \sum_{0\ne\eta\in k\Lambda}|\widehat E_{k,i}\cap(\widehat X_i+\eta)|
 \le|\widehat X_i\setminus B_{2k-1}(z_i)|\longrightarrow0 ,
$$
其中 $z_i$ 为原站点，使用了 $\widehat E_{k,i}-\eta$ 彼此不交且与 $z_i$ 相距至少 $2k-.94$。此处只在固定有限的 $8N$ 项上取极限，不要求尾部收敛率。周长下半连续性给
$$
 \boxed{\quad \widehat P_H(\widehat X)
 \ge \widehat P_H(\widehat E)+m\widehat d(\widehat E,\widehat X),
 \qquad \|\psi\|_\infty+\operatorname{Lip}\psi\le\omega(m).\quad}   \tag{33}
$$
下界仍只用在 $\Lambda$ 周期的位移上。直接在 $M_k$ 上套 (22) 再取极限会把最短非零频率送到零。

**固定子格。** 把第三篇 (16) 的环境流提升到全空间。对小位移的有界像腔，面积和体积与原商相同，扫掠也可逐个在提升中作。设 $\widehat E'$ 为改正后分隔。须核实原环面 (15) 所用的 $D_1$ 与 $\widehat D_1(\widehat E',\widehat{\mathcal C})$ 相等。先有投影方向的 $D_1\le\widehat D_1$。当 $m\to\infty$，$\widehat E'$ 趋于 $\widehat{\mathcal C}$。原商最优平移必趋于零，否则由紧性得到保持参考标记的非零平移。某个参考连通开腔的有界提升就会被平移到它的一个周期复制，矛盾。故可取很小的平移代表，平移后对应的两个提升腔仍同在站点半径小于 1 的球中，投影不会减小对称差。这样即可按第三篇 §2 将 (15) 与 (33) 合用，保留原系数。

**一致结论。** 对给定子格上的小位移用第三篇 (20)。规范重新选点保持各提升像腔，因 (G5) 在每个提升上的修正一致小，不会跳到另一周期。第四篇 (24) 的扫掠可直接在全空间用紧支光滑测试函数，同一个实向量 $\bar a$ 用于所有腔。于是 (18) 对带帽距离也成立，且仍用 $\mathbb Z^3/\mathcal L$ 的 $\rho,g$。第三篇 (21) 的体积差估计以及紧随其后的逐项距离估计在全空间照用，把 $e$ 换成 $\widehat d(\widehat E,\widehat X)$ 即可。这就证明了带帽的 (19)、(22)、(23)。第四篇 (27) 的试例本身来自小的周期环境位移，取零平移的上界在提升上保持，下界由投影只能减小差集得到，引入带帽的 $d_p$ 后，同一试验路径仍有 $d_p\ge ct$、$d_\infty\le C_0t$。路径在全空间逐腔 $L^1$ 连续，取共同平移的下确界后距离也连续。再用一次中间值定理命中给定的 $\tau$，故各阶也保持。

这里保留的是**周期分隔**，只放开了各个提升腔的形状和分布。若从一开始就只记录环面标记，则用前五篇即可。

---

本篇引用 dainuofei 的[《给定几何和谱界，即使周期盒也能变形，曲面韦尔–费伦泡沫在任意周期的小形变下仍不能省膜》](../../entries/kelvin-moving-lattice.md)的[逐提升保像的规范 (G5) 与闭腔扫掠 (G6)](../kelvin-moving-lattice/gauge.md)、[小梯度比较](../kelvin-moving-lattice/stability.md)。

本文为 dainuofei 的[《允许改变邻接关系时，变格有限超胞中韦尔–费伦泡沫的条件性局部面积下界》](../../entries/kelvin-bv-lattice.md)的附件。作者使用 OpenAI Codex (GPT-6) 完成，推导、程序、用例与输出均采用 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。
