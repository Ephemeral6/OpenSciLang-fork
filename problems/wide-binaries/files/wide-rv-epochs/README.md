# 复算 Gaia 逐历元速度、光谱与光度

dainuofei 使用 OpenAI Codex (GPT-6)。[《从 Gaia 的 32 次共同过境看单线轨道怎样改变候选宽双星的视向速度差检验》](../../entries/wide-rv-epochs.md) · [假设与反证核查](tests.md)

本文、程序和自行计算的衍生统计采用 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。第三方材料保留原许可。这里不分发 Gaia 星表切片、逐次星等、速度记录、光谱、过境标识或作业链接。

**Credit: ESA/Gaia/DPAC.** 使用了欧洲空间局 [Gaia 任务](https://www.cosmos.esa.int/gaia)数据，由 [Gaia 数据处理与分析联盟 DPAC](https://www.cosmos.esa.int/web/gaia/dpac/consortium) 处理。各国机构，特别是参与 Gaia 多边协议的机构，为 DPAC 提供资助。遵循 [DR4 致谢与引用说明](https://gea.esac.esa.int/archive/documentation/GDR4/Miscellaneous/sec_credit_and_citation_instructions/)，参见 Gaia Collaboration 等的[任务论文](https://arxiv.org/abs/1609.04153)及 [DR4 发布论文](https://arxiv.org/abs/2612.06191)。下载的原数据适用 [Gaia Data License](https://www.cosmos.esa.int/web/gaia-users/license) 所列 [CC BY-NC 3.0 IGO](https://creativecommons.org/licenses/by-nc/3.0/igo/) 及 [ESA 科学档案条款](https://www.cosmos.esa.int/web/esdc/terms-and-conditions)。

## 先离线核对

工作目录为仓库根。Python 3 标准库即可从公开衍生表检查分母、跨版分组、最少删点数与临界宽度是否一致、正反校正、谱形和光变摘要。不需要下载任何 Gaia 产品。

~~~sh
P=problems/wide-binaries/files
F="$P/wide-rv-epochs"
python3 -B "$F/check.py" "$F" --files "$P"
python3 -B tools/hub.py replay wide-rv-epochs --auto-mutate --strict --json
~~~

[check.py](check.py) 应给出 12/2257、五倍下 4 对，1641997 的反号、零、正号校正最少舍去 29、20、0 次，888354 第二星 G 全段峰约 0.410694 d。

[claim.json](claim.json) 从 [joint.csv](joint.csv) 取五组端点。下端大于上端编码空集。令 $v_1^*\in A$、$v_2^*\in B$、$v_2^*-v_1^*\in C$。重跑检查 $A,B$ 非空且 $B-A$ 与 $C$ 有交。对每例另用 $B,C$ 非空且 $A$ 与 $B-C$ 有交核对期望值。对五个实算例再查 $A,C$ 非空且 $B$ 与 $A+C$ 有交，并从历元直接做线性规划。另有 14 组合成对照，涵盖空集、反号、单点、端点相接和各侧分离。上面第二条命令实测通过 19 例，检出 7 个手写变体和 6 个自动变体，未检出及无效变体均为 0。

离线核对只能检查已发表统计及相互关系。重算光谱峰、相位、区间与频率扫描需要下一节的私有工作副本。

## 从档案复算

实算使用 Python 3.12.13、NumPy 2.5.5，禁用字节码，数值库限为单线程，无随机抽样。取数需要 curl（实测 8.7.1）。下列示例沿用上节变量。DATA 放在附件目录外，OUT 选尚不存在的目录。已有同格式缓存直接从校验命令开始。仅在确实缺少输入时运行带 --download 的一行。

~~~sh
set -eu
DATA=.cache/epochs-private
OUT=.cache/epochs-results
python3 -B "$F/fetch.py" "$DATA" --files "$P" --download
python3 -B "$F/fetch.py" "$DATA" --files "$P"
env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
    python3 -B "$F/run.py" "$DATA" "$OUT" --files "$P"
python3 -B "$F/check.py" "$OUT" --files "$P"
env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
    python3 -B "$F/audit.py" "$DATA" "$OUT" --files "$P"
for f in "$OUT"/*.csv; do cmp "$f" "$F/$(basename "$f")"; done
~~~

另可用 SciPy 1.18.1 解原始线性规划，用 Matplotlib 3.11.2 从公开的折点表作图。作图不需要原始观测，输出路径应尚不存在。

~~~sh
python3 -B "$F/lp_check.py" "$DATA" "$OUT" --files "$P"
python3 -B "$F/plot.py" .cache/amplitude.png
~~~

- [data.py](data.py) 的 FIELDS 明列所需列与产品。[fetch.py](fetch.py) 只向 [Gaia ESA Archive](https://gea.esac.esa.int/archive/) 发匿名、只读、串行请求。小表用同步 TAP，限定整数源号，SB1 另限解型。逐历元产品用 [DataLink](https://www.cosmos.esa.int/web/gaia-users/archive/datalink-products)，Gaia DR4，DATAMODEL_GAIA，CSV，VALID_DATA=false，保留无效记录作分母。RVS 按 8、11、11 颗分批，光度只需 888354 两星。对临时服务错误做有限次重试，失败后可稍晚沿用原目录续传。已有文件只校验，不覆盖。RVS 每批核对独立摘要，保存在 DATA 的 .part 文件中。最终还按全表核验。
- [inputs.csv](inputs.csv) 是 2026-12-26 UTC 所用的 9 份投影摘要。列按 FIELDS，保留原字段字符串，按整行字符串元组字典序排序，Python csv.writer 的默认引号规则、UTF-8、LF，含表头，SHA-256 不含 ZIP 容器。与服务端行序无关。若摘要不符，请先核对档案版本、列值和序列化。先用此前匿名查询的缓存模拟不同返回行序，通过了解包、选列和摘要检查。另用下载程序从档案重取。服务曾返回 HTTP 503，光谱传输也有中断，沿用原目录续取，最终九份规范化文件均与缓存逐字节相同。
- [run.py](run.py) 先查键、分母、输入摘要和原判定表，再输出下列 16 张表。以缓存和重取数据分别重算，16 张表与图均逐字节相同。换数值库后若末位不同，应核对浮点运算和峰值排序。普通双精度计算不构成区间证明。
- [audit.py](audit.py) 不导入主算法，改用另一种解开普勒方程的方法、平面多边形裁切、直接端点计数和二分、逐频率正规方程、分组虚拟变量、另一套模板移速和原生光谱像素作对读。两套计算共用观测、判据以及输出中的运动余量，独立性仅限于算法实现。具体范围见[核查说明](tests.md)。

## 项目依据与定位

| 记录 | 使用内容 |
|---|---|
| UknownPerson [《引力极弱的地方，牛顿引力定律还成立吗？》](../../entries/wide-binaries.md) | 课题要求与物理解释边界 |
| Ephemeral6 [《数据题：在较高加速度的间距箱里，星表实测的 u 分布与牛顿“仅投影”预期一致吗？》](../../entries/wide-calibrate-close.md) | 高加速度组背景 |
| dainuofei [《Gaia 双星在 250 至 1500 au 的三个间距箱中，高速对均多于仅投影预期》](../../entries/wide-high-acc.md) | [原配对键](../wide-high-acc/pairs.csv)及[筛选分母](../wide-high-acc/flow.csv) |
| dainuofei [《让两颗星各用自己的距离并允许测量误差后，4762 对中仍有 35 对在给定条件下无法束缚》](../../entries/wide-orbit-feasibility.md) | [EDR3 天体测量及光度输入](../wide-orbit-feasibility/sample.csv) |
| dainuofei [《Gaia DR4 补回缺测后，原样本的高速双星从 147 对降到 125 对》](../../entries/wide-dr4-paired.md) | 按位置、自行与星等检查跨版对应 |
| dainuofei [《给定误差下，Gaia 视向速度差排除 41 对候选双星的束缚解，收紧另 7 对的间距界》](../../entries/wide-rv-bounds.md) | [逐对判定](../wide-rv-bounds/decisions.csv)、[差值](../wide-rv-bounds/differential.csv)、[跨版](../wide-rv-bounds/both_releases.csv)、[同星](../wide-rv-bounds/same_star.csv)及[力学界](../wide-rv-bounds/methods.md) |

row1 是 [El-Badry、Rix 与 Heintz](https://academic.oup.com/mnras/article/506/2/2269/6131876) 的 [Zenodo v1 主表](https://zenodo.org/records/4435257)一基行号，star=1,2 保持原序。原表按 CC BY 4.0 发布。本次不重做 FITS 选样。前文 P 的 4762 对中 DR4 主表双测 2807 对，内有 2257 对 DR3 双测。从这 2257 对的差值和半宽重算 12 个跨版冲突。在 4762 对中按前文的完整有解与无解标记查出两次 SB1 翻转，另取前文待检的 888354。没有把“DR4 主表超限且有 DR3 双测”也有 12 对当作选样条件。

本次只需 15 对的两端旧源号，均以整数读写。限定 [DR3 邻居边](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_cross_match/ssec_dm_dr3_neighbourhood.html)，这 30 颗各仅一条边且新旧源号相同。29 条为 probable_match，例外是 731066 第一星。核对星等差在 $[-0.25,0.35]$。在 EDR3 ICRS 单位视线上加 1.5 年的东、北切向自行位移并归一化，和 [DR4 主表](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_main_source_catalogue/ssec_dm_gaia_source.html)方向比较，弦长折算的最大角差约为 0.6934 mas。这里只检查固定对象，不能把同号匹配推广到全表。

## 速度和时间

[motion.py](motion.py) 用 $v_2-v_1$，远离太阳系质心为正，单位 km/s。[DR3 主表](https://gea.esac.esa.int/archive/documentation/GDR3/Gaia_archive/chap_datamodel/sec_dm_main_source_catalogue/ssec_dm_gaia_source.html) 与 [DR4 有效单星解](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_all--source_catalogues/ssec_dm_all_source_rvs.html)比较，DR4 主表在两例 SB1 第一星另采用系统速度。参考 [Katz 等](https://arxiv.org/abs/2206.05902)、[Sartoretti 等](https://arxiv.org/abs/2612.05093)和 [Blomme 等](https://arxiv.org/abs/2612.04042)。观测时标均为 TCB 质心儒略日减 2455197.5。早段取 $t<2705$，约在 2017 年 5 月 29 日分界，晚段取其余。两段同属 DR4。单线速度和光谱各用本表的 obs_time_rv，同一过境的 CCD 组合可不同。过境号高位给出的机载时刻只用于匹配。

1. 按[单线字段](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_spectroscopy/ssec_dm_rvs_epoch_parameters_single.html)查 rv_validity_flag 和 rv_invalid_reason。无效原因 bit 9 为离群风险，bit 11 为未给出速度，各位可重叠。主检验用有效值及 radial_velocity_error。额外剔除 outlier_status 属于 1、4、5、6、9、11、13、15 的记录，未提供的标记不当作阳性。两套标记含义不同。
2. 复算前文 [方法第 3、5 节](../wide-rv-bounds/methods.md)的两个全局必要界。取半夹角 $h$，两星切向速度沿短弧分量为 $t_i$，角平分线方向的速度差为 $\cos h\,\Delta-\sin h(t_1+t_2)$。视差 $p_i$ 用 mas，距离 $1000/p_i$ pc，自行用 mas/yr，角自行乘 $K/p_i$ 得到切向速度，$K=149597870.7/31557600$。质量由各自绝对 G 星等按 [Chevalier 等表 4](https://arxiv.org/pdf/2307.16719#page=9)计算。对视差、自行与 G 流量逐列放宽，取总质量上界 $M_+$、横向间距下界 $s_-$（au），以投影修正上界加逃逸速度除以 $\cos h$ 限制 $|\Delta|$。D0 固定方向、五倍逐列、质量倍率 1.1。历元用 D，角位置也放宽、八倍逐列、质量倍率 2。只用必要界，未重新优化协方差椭球。
3. 令 $W=2(132712440018/149597870.7)M_+$、$\tau=6/K$、$r_*=s_--\tau\sqrt{4W/s_-}$。逐对查 $r_*>s_-/2$。给两星共用的加速度余量 $A_*=\tau W/r_*^2$，每星视线转动余量 $B_i=\tau 1000^2/[648000000/(\pi p_i^+)-1000\tau]$，此处 $p_i^+$ 是八倍视差上端。取 $J=A_*+B_1+B_2$，$J_i=A_*+B_i$。与前文逐对核对 D0、D、J。用于历元检验的 D、J、$J_i$ 各加 $10^{-8}$ 再向上取到小数点后六位。这里忽略光行时，假设六年内速度和外二体模型成立。未对内轨道施加此外运动界。
4. 共交检验统一写成 $[x_j-k s_j-a,x_j+k s_j+a]$。单星取 $a=b+J_i$，配对取 $a=2b+J$ 且 $s_j$ 为两项误差之和。端点相接算相交。若另限绝对值 $\le D$，则 kmin 是 0、所有 $(|x_i-x_j|-2a)/(s_i+s_j)$ 和 $(|x_i|-a-D)/s_i$ 的最大值。单星不取最后一项。空集留空。先截到必要范围再扫描端点，起点先于同值终点计入。要找比例范围，把 $x_i$ 写成 $\Delta_i+\alpha u_i$，每个下端与每个上端作线性比较，同时加区间 $[-D,D]$。无需假设两星速度误差统计独立。
5. [SB1 参数](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_non--single_stars/ssec_dm_nss_two_body_orbit.html)仅取 solution_type=SB1，核对无额外扫描角正余弦项。近心点时刻相对于 J2017.5，将 $t-2739.375-T_p$ 除以周期 $P$ 取相位。二分解 $E-e\sin E=2\pi\,\mathrm{phase}$，用 $K_1[(1-e^2)\cos E\cos\omega-\sqrt{1-e^2}\sin E\sin\omega]/(1-e\cos E)$ 得 $u$。角度列由度转弧度，见 [ESA 式 11.80](https://gea.esac.esa.int/archive/documentation/GDR4/Data_analysis/chap_cu4nss/sec_cu4nss_spectroSB1/ssec_cu4nss_spectroSB1_model.html)。

## 把轨道半振幅也作为未知量

[scaling.py](scaling.py) 中的元组 $(x,u,s,p)$ 表示 $x+u\alpha\pm(sk+p)$。单星用 $(v_1,-u(t_1),\sigma_1,0.5+J_1)$ 和 $(v_2,0,\sigma_2,0.5+J_2)$。差值用 $(v_2-v_1,u(t_1),\sigma_1+\sigma_2,1+J)$，追加 $(0,0,0,D)$。$k\ge0$。每个下端不大于每个上端，等价于对所有有序对 $i\ne j$ 都有

$$
k\ge \frac{(u_i-u_j)\alpha+x_i-x_j-p_i-p_j}{s_i+s_j}.
$$

固定区间至多一个，分母总为正。同斜率直线只留截距最大的，再按斜率递增逐条并入上包络。新交点若不在末段起点右边，删去末段重新求交。零直线也参加。对本次四组样本逐一检查最小值两侧的斜率异号、所有不等式成立、原区间交于一点。先把浮点速度、误差、模型偏移和外放的运动余量按二进制实值转为有理数，再求包络、交点和大小关系。此举消除优化舍入，不消除最初计算轨道和几何量的误差。

- 图只截取 $0\le\alpha\le2$，表中最小值遍及实轴。对 1641997 的 38 次与 32 次逐段比较了**完整**上包络，含两侧无界段。固定 $k=r$ 求每次统一额外半宽 $\eta$ 时，将 $s$ 改成 1，$p$ 改成 $p+rs$（此处右边用原误差），把新倍数看作 $\eta$。原先已有解就取零。
- 联合检验使用两个常数 $v_1^*,v_2^*$。对每个 $(\alpha,k)$ 求三组交集 $A,B,C$。差集 $B-A=[B_l-A_h,B_h-A_l]$ 必须与 $C$ 相交，且 $A,B$ 均非空。这也是这组三类条件的充分条件。第一星单独的最小值是联合约束的下界，构造联合可行点后即取到。程序也检查了 $\alpha=1$ 时第一星的临界点和 $k=5$ 时两端。
- [lp_check.py](lp_check.py) 不用包络程序。沿用 [audit.py](audit.py) 的星历计算和过境匹配，读入已给的 $D,J,J_i$。直接对 $(v_1^*,v_2^*,\alpha,k,\eta)$ 约束，分别最小化倍数、在固定倍数下求比例两端、以及单星的最小额外半宽。用 HiGHS 与四行统计及联合结论对读，数值容差 $10^{-6}$。联合检验未另求两星共同放宽的 $\eta$。

## 光谱与光度

[spectra.py](spectra.py) 对太阳系质心系[逐次谱](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_spectroscopy/ssec_dm_rvs_epoch_spectrum.html)不再加质心修正。974 条均按同星同过境联结，均为归一法 3。去掉污染标志的 4 条，再查发射线、疑似双线、无效原因 bit 8 或 15、流量与误差均有限且误差为正的像素少于 480，未再损失。各谱按可用像素误差中位数的逆平方加权。全段经验模板使用下述分析窗，不含两端各 1 nm。整数扫描峰为诊断量，步长不代表测量精度。

- 参考星要求无 SB1、两版单星值相差不超过 3、DR4 单星误差不超过 1.2，共 9 颗。对每个目标排除同对全部参考星。逐谱减去高斯平滑背景（标准差 9 像素，截至两侧各 32 像素，有效核重超过 0.8），同星加权合成，按其 DR4 单星速度移回，在 847 至 869 nm 归一到单位二范数，按星等权平均。
- 网格为 $846+0.025i$ nm，$i=0,\dots,960$。线性插值移动模板，$\lambda_\mathrm{rest}=\lambda/(1+v/299792.458)$。取目标与模板的内积，除以可用像素上模板平方和开根，平方和下限取完整掩模归一后的 0.10。noCa 另去掉观测系各钙线两侧 1.32 nm，模板静止系两侧 0.4 nm 置零。先算 $[-400,400]$ 上的分数，再在 $[-300,300]$ 上找加权合峰，步长 1。对齐时把每次分数改在 $v+u_j$ 线性插值。每次删一谱、每次删一参考、等权、早晚、未去混叠及去混叠分别比较。plain 只指 deblended_ccds=0。
- [Sartoretti 等图 1](https://discovery.ucl.ac.uk/id/eprint/10150688/2/Seabroke_Gaia%20Data%20Release%203_AAM2.pdf#page=2)给出 Ca II 三重线真空波长 850.035、854.444、866.452 nm。以 $v=c(\lambda/\lambda_0-1)$ 取 $|v|<720$。每个试探位置用宽、窄高斯核的平均流量之差作吸收分数，标准差 70、16，有效核重均超过 0.75 才计入，否则贡献为零。另用原归一化流量，在指定速度两侧以 5 为步长插值，比较 $|v|\le10$ 与 $30\le|v|\le65$。先按谱加权再按位置与三条线等权。中心取同伴 DR4 单星值、目标自己的两版值或参考星自身速度，分开报告。
- 移速检验在同一组谱和同一掩模内比较重叠峰的最大分数。两颗 SB1 另扫比例 −1.50 至 1.50，步长 0.01。888354 第二星仅用 8 条有效速度拟合固定光度周期的常数、正余弦项，取后两项在其余 61 条谱的时刻预报移速。只比较正、反、不移，不用这批谱择周期。四个试用周期来自整段、早、晚 G 峰及档案，前三者用扫描表打印的十位小数。

[photometry.py](photometry.py) 使用[光度](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_photometry/ssec_dm_epoch_photometry.html)和[调制表](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_variability/ssec_dm_vari_rotation_modulation.html)。逐带要求 transit_proc_flags=564、时刻和星等有限、流量误差有限且为正，G 至少 6 个 CCD。564 只用于固定本次处理组合。星 1 由 130 次留 129 次 G，星 2 由 133 次留 133 次 G、107 次 BP、102 次 RP。星等不加权。ESA [已知问题](https://www.cosmos.esa.int/web/gaia/dr4-known-issues)提示历元光度误差须重新标定、部分变源表字段可能有异常，未用它们构造显著性。

拟合 $m=a+b\cos(2\pi f(t-2705))+c\sin(2\pi f(t-2705))$。每段重算跨度 $T$，按 $[0.1,10)$ d$^{-1}$、步长 $1/(12T)$ 扫描。最高粗峰左右各一步等分为 2000 小段取最优。次峰在粗网格离主峰至少 $2/T$。逐频率先去均值，再把正弦对余弦正交化，最优点直接最小二乘复核。$R^2$ 相对同段常数，半幅为 $\sqrt{b^2+c^2}$。跨段 $Q=1-\sum_{\rm test}(m-\widehat m_{\rm train})^2/\sum_{\rm test}(m-\bar m_{\rm train})^2$。分组时给每组独立截距，先对星等和两列基函数分别减组均值，再算组内 $R^2$。

## 输出索引

表中空白表示缺测或不适用，0 代表实际计数或结果。删点数均取最少值，区间与分数用未舍入量计算。

| 表 | 读法 |
|---|---|
| [contrasts.csv](contrasts.csv) | 15 对的 DR3、DR4 单星、DR4 主表差值和半宽，D0 为前文主界。slack3、slack5 扣除两版半宽与运动余量，正数表示冲突，side 记录另作同星诊断时的标记侧。 |
| [stars.csv](stars.csv) | 30 颗的有效率与失效位。drop3、drop5 检查单星常数。kept 前缀表示另去 RV 离群标记，bmin5 是五倍时所需偏差半宽下限。matched_kmin 只用双侧有效的过境，仍分别检验单星。 |
| [pairs.csv](pairs.csv) | common、matched 分别是全部配上和双侧有效次数。gate3、gate5 含 D，high3、low3 为整条区间高于、低于必要带的个数。max_dt_s 为最大标记时差，单位秒。 |
| [orbits.csv](orbits.csv) | 2 个 SB1。count_minus 两列为有效数减档案考虑数、采用数。within 固定 $\gamma$，只用 $k\sigma+b$。worst 列为绝对残差最大那次的单星半宽及校正差与半宽，含运动余量。rest 允许校正后的常数自由。 |
| [scales.csv](scales.csv) | 1641997 的三种方向与两种宽度。low、high 为全体共交端点。alpha 两端为连续比例界，no_gate 取消 D，omit 为任删一次后下端的最小值和上端的最大值。 |
| [amplitudes.csv](amplitudes.csv) | 第一星全部、只在共同过境、两星差值的最优比例和倍数。k_one 固定比例 1，low、high 是指定倍数的端点，无解留空。extra 为超出原半宽还需统一加的 km/s。 |
| [joint.csv](joint.csv) | 1641997 的五组比例与误差倍数。al、ah 为第一星交集的下界、上界，bl、bh 为第二星，cl、ch 为受 D 限制的差值。joint 以 1 表示联合可行。 |
| [profiles.csv](profiles.csv) | 1641997 在图窗内的端点与各段交点，保留八位小数。[plot.py](plot.py) 由两张表画出[比较图](amplitude.png)。 |
| [peaks.csv](peaks.csv) | 30 颗、两掩模，SB1 加对齐行。omit 为逐谱留一，omit_ref 为逐参考留一。near4 只在 12 颗标记星上比较峰离哪个单星目录值近，1 表示更近 DR4。 |
| [calcium.csv](calcium.csv)、[cores.csv](cores.csv) | 三条线的吸收峰及其极差，另列归一化线心减两肩，core_blue 与 core_red 分别减蓝肩、红肩，后者均为无量纲流量差。 |
| [scans.csv](scans.csv)、[anchor.csv](anchor.csv) | G 全频搜索、另一段冻结外推及只传递频率的重拟合。目录分段周期范围、与全段峰的差和累计周差。linear_error_cycles 仅作 $T\sigma_P/P^2$ 灵敏度估算。 |
| [period_tests.csv](period_tests.csv)、[runs.csv](runs.csv) | 固定各光度周期与全段双倍周期的拟合。G2minus1 取同次过境 G 星等差，时间用星 2。半幅单位 mag，RV2 为 km/s。分组间隔单位 d，单点组无组内贡献。 |
| [tracking.csv](tracking.csv) | 两例 SB1 及 888354 的移速合峰。gain、reverse 是预报方向、反方向相对于未移动的峰高比，best_scale 只对 SB1 作网格扫描。omit_spectrum 每次拿掉一条测试谱，分子分母都重找峰高。omit_rv 对 888354 每次拿掉一条有效速度重新拟合，固定全部测试谱。各列给出最小值和最大值。 |
