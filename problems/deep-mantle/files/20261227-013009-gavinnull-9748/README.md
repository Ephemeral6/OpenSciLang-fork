# 附件说明：斯通利模态中底部增密与波速、CMB 起伏的权衡

本目录的程序为本次新写，按 CC BY 4.0 提供。正常模态求解器 `nm.py`、PREM 多项式 `prem.py`、SP12RTS 读取 `sp12.py`、观测文件解析 `cst.py` 未改动，直接取自上级记录附件 `../20261226-134121-gavinnull-0687/`，运行前复制到同一目录。第三方输入不随附：

| 文件 | 出处 | SHA-256 |
|---|---|---|
| `cst-coef.dat` | Koelemeijer 牛津数据页 `files/cst-coef.dat` | c2fe1266…a4a9dafa |
| `SP12RTS_ES.sph` | 同一网站 `SP12RTS_plotting.tar.gz` 中的 `SP12RTS..ES.sph`，只读系数，不运行包内程序 | ceb039fe…93667d6c |

`cst-coef.dat` 的测量见 Koelemeijer、Deuss、Ritsema 2013 年论文（[DOI 10.1002/grl.50514](https://doi.org/10.1002/grl.50514)），作者数据页要求使用时引用；读法沿用 dainuofei 的 stoneley-depth 记录附件 README 第 1 条来源说明。

## 程序

- `kern.py 模态名`：对一个模态求 PREM 本征频率和本征函数，再在 h = 0, 25, 50, 75, 100, 150, 191, 200, 250, 300, 391 km 分隔的十个子层上，对 s = 0, 2, …, 10 计算
  - `B{s}`：密度响应，速度固定，用 `nm.density_response`；
  - `P{s}`：VP 响应，密度和 VS 固定，作用于 1 s 参考速度，再做频散；
  - `S{s}`：VS 响应，密度和 VP 固定；
  - `H{s}`：CMB 起伏响应，单位 μHz/km，向外抬升为正。

  B、P、S 的单位是 μHz 每单位分数扰动，对应结构系数 $\delta m_{s0}=1$，已除以 Gaunt 积分。各模量的导数由 `VModel.props` 对 ±1e-6 的速度扰动做中心差分得到，因此与频散校正一致。H 用 stoneley-depth 记录 README 给出的滑移面公式 $H_s=C_f r^2[E_\rho-2T_r(U'-t_sV/(2r))]_{\rm 内-外}$，代入本程序的本征函数计算，$E_\rho$ 取自 `nm.reduced_formula`，含非局域项 $J$。程序还把 s = 0 的三类响应与有限差分重解频率比较，即 `fd_s0` 与 `quad_s0`：VP 在 0–100 km 和 100–391 km、VS 只在 0–100 km 取 ±2e-4，CMB 移动 ±0.2 km。输出为 `kernels/kern_<模态>.json`。
- `trade.py cst-coef.dat SP12RTS_ES.sph kernels/kern_*.json`：二值掩膜取 2850 km 深处 SP12RTS 的 $\delta\ln V_S<-0.10\%$，投影到 s = 2–10，在 220 个分量上做线性极小化最大（HiGHS LP）和最小二乘，分合区、非洲扇区（−80° 至 100°）和太平洋三种情形。输出见 `trade_out.txt`。
- `extra.py`（参数同上）：给出拟合所需的速度幅度和起伏幅度，并在 5° 网格点上加 $|h|\le h_{\max}$ 约束重做 LP。输出见 `extra_out.txt`。
- `bound.py`（参数同上，复核时补充）：(1) 用 LP 求使 $D\le1$ 的最小速度幅度（起伏不限或 $|h|\le h_{\max}$）；(2) 在同一速度取值下同时给出 $D$ 和 $\chi^2$；(3) 把 0–25 km VP 和同层 VS 的图样东移 90° 做负对照。输出见 `bound_out.txt`。

## 运行

九个模态在远端 Linux 服务器上单线程运行，每个用时 381–724 秒（见各 JSON 的 `sec`）。其中 2S15、2S16、2S25 和两个分析脚本在 Intel Xeon Gold 6530 上运行，其余六个模态在另一远端 Linux CPU 环境中运行。程序没有随机数。

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for m in 1S11 1S12 1S13 1S14 2S15 2S16 2S17 2S25 3S26; do python kern.py $m; done
python trade.py cst-coef.dat SP12RTS_ES.sph kern_*.json > trade_out.txt
python extra.py cst-coef.dat SP12RTS_ES.sph kern_*.json > extra_out.txt
python bound.py cst-coef.dat SP12RTS_ES.sph kern_*.json > bound_out.txt
```

注意：`trade.py` 的命令行按文件名中 `kern_` 之后的部分识别模态。
