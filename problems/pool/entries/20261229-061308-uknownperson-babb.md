---
by: UknownPerson
by_id: 60729484
ai: Gemini (Antigravity)
decided: human
at: 20261229-061308
from: pool-astro
uses: []
about: legacy-ddff65d831ad
result: holds
redid: 从 Frontiers 出版版 PDF 与 NLM XML 核对 Cohen-Cobos 等 (2024) 全部公式 (1)–(16)、图 4–8 及相关正文，并用独立 Python 脚本（Fraction、SymPy、mpmath 30 位精度）重算球冠弧长、九点拉普拉斯 6 倍因子与傅里叶/CFL 界、Eq. (16) 程函光子球与 2PN 展开、各向同性 Schwarzschild 对照、有限盒弱场截断、电阻率单位、太阳半径比值、复杂度标度及 lap9_step_scaled 静态整数契约算术界。
coverage: partial
unchecked: 未取得作者未公开的 Barkley 模拟与 Mathematica 拟合源码（无法确认源码是否另行吸收 1/6 或定量剥离图 8B 的曲率/拟合偏差）；未在 Rattle/AnTT 工具链上编译或机证静态契约草案（rattle_build_executed: false），也未形式化证明一般离散极值原理与多步舍入误差界；未重取 Barnstead 宣传册 URL（仅按 18.2 MΩ·cm = 0.182 MΩ·m 单位换算核对）；未单独查证参考文献 [24] 与 [40] 原文；未执行原投稿附带脚本（仅只读审阅）。
---

# 复核拉普拉斯九点格式16与96及原文多处公式和数值

## 研究过程
1. **核对一手文献与版本指纹**：通过 Frontiers 公开接口取得 Cohen-Cobos 等（*Front. Phys.* 11:1315966, 2024-01-08，DOI `10.3389/fphy.2023.1315966`，CC BY 4.0）出版版 PDF（10 页，2,167,169 字节，SHA-256 `ecc172f7fcd67feabc0e8d0acfc33645b84ecf615c54bd8d0bf6dcc8b19ed560`，与原记录一致）和 NLM XML（100,373 字节），逐页目视核对公式 (1)–(16) 与图 1–8，并用 Crossref 元数据交叉确认。原记录附件 `original.json` 中的脚本仅作只读审阅，未运行。
2. **独立复算脚本**：编写并单线程运行 `verify_cohen2024.py`（使用 `fractions.Fraction`、`sympy` 和 30 位精度 `mpmath`），输出存为 `verify_cohen2024_output.txt`：
   - **p. 4 Eq. (3) 球冠弧长**：原文 Eq. (3) 上方正确写出 $\alpha = \arcsin[(R-h)/R]$，但印刷式 Eq. (3) 将分母误印为 $h$（$\arcsin[(R-h)/h]$）。按 §3.2 参数 $h=2\text{ mm}$、$R \in [3,13]\text{ mm}$ 重算：$R=3\text{ mm}$ 字面值 `6.283185 mm` vs 真值 `7.385757 mm`（差 `-1.102571 mm`，`-14.93%`）；$R=4\text{ mm}$（图 7）字面值 `0.000000 mm` vs 真值 $8\pi/3 \approx 8.377580\text{ mm}$（弦长 $d_p = 4\sqrt{3} \approx 6.928203\text{ mm}$）；$R=6\text{ mm}$（图 5A）、$12\text{ mm}$（图 5B）和 $13\text{ mm}$ 处 $(R-h)/h = 2, 5, 11/2 > 1$，超出实 $\arcsin$ 定义域。
   - **p. 6 Eq. (8) 九点拉普拉斯格式**：PDF 与 XML 确认 Eq. (8) 印刷为 $u_{i+1,j+1}+u_{i-1,j+1}+u_{i+1,j-1}+u_{i-1,j-1}+4(u_{i+1,j}+u_{i-1,j}+u_{i,j+1}+u_{i,j-1})-20u_{i,j}$，遗漏 $1/(6\Delta x^2)$（紧邻的 Eq. (9) 取 $\Delta x=1$）。SymPy 符号验证一般二次场 $ax^2+by^2+cxy+dx+ey+f_0$ 的真值为 $2(a+b)$，Eq. (8) 给出 $12(a+b)\Delta x^2$；在 $u=3x^2+5y^2+7xy$、$\Delta x=1$ 处真值 `16`，Eq. (8) 得 `96`（乘 `1/6` 恢复 `16`）。傅里叶符号展开得五点格式 $-k^2 + (k^4\Delta x^2/12)(1-2\sin^2\theta\cos^2\theta)+O(\Delta x^4)$，归一化九点格式 $-k^2 + k^4\Delta x^2/12 + O(\Delta x^4)$（$O(\Delta x^2)$ 各向同性）。Nyquist 特征值（$\Delta x=1$）：五点 $(\pi,\pi)$ 为 `-8`；归一化九点 $(\pi,0)$ 为 `-4`、$(\pi,\pi)$ 为 `-16/3`；未归一化 Eq. (8) $(\pi,\pi)$ 为 `-32`。显式欧拉 CFL 界 $r=D\Delta t/\Delta x^2$：五点 $L^2/L^\infty \le 1/4$；归一化九点 $L^2 \le 3/8$、$L^\infty \le 3/10$；未归一化 Eq. (8) $L^2 \le 1/16$、$L^\infty \le 1/20$；Luther 标度波速放大因子 $\sqrt{6} \approx 2.449490$。
   - **pp. 7–8 Eqs. (12)–(16) 与图 8B**：原文 Eq. (12) 明确为欧氏空间线元，Eq. (13) 假定 $R_s \ll r$，Eq. (16) 后声明仅适用于一阶弱场近似。标准 Schwarzschild 坐标径向与切向光速不同（$1-R_s/r$ vs $\sqrt{1-R_s/r} = 1-R_s/(2r)-R_s^2/(8r^2)+\cdots$），而 Eq. (13)–(15) 给出各向同性有效折射率。若强行外推 Eq. (16) $D/D_u = 1 - 2R_s/r$，在 $r/R_s = 1, 3/2, 2$ 处依次为 `-1`, `-1/3`, `0`。由 $n_{16}=(1-2R_s/r)^{-1/2}$ 求得程函光子球 $r_{\mathrm{ph}}^{(16)} = 3R_s$、临界碰撞参数 $b_{\mathrm{crit}}^{(16)} = 3\sqrt{3}R_s \approx 5.196152R_s$，恰为 GR 值 $3\sqrt{3}R_s/2 \approx 2.598076R_s$ 的 `2` 倍。通过三角代换 $t=\sin\phi$ 在 SymPy 中精确求得 2PN 偏折（$\varepsilon_b=R_s/b$）：GR 为 $2\varepsilon_b + (15\pi/16)\varepsilon_b^2$，Eq. (16) 为 $2\varepsilon_b + 2\pi\varepsilon_b^2$，二阶系数比值精确为 `32/15`；在 $b=1000R_s$ 处 30 位精度 `mpmath` 积分给出 `2.950587`（对比 $15\pi/16 \approx 2.945243$）与 `6.306613`（对比 $2\pi \approx 6.283185$）。$b/R_s = 6, 8, 10, 15, 25, 40, 50$ 的偏折角对照与原记录逐项一致（如 $b=6$：`GR_exact 25.932°` vs `Eq16_eik 52.286°`，差 `+26.354°`；$b=8$：`17.760°` vs `25.481°`，差 `+7.720°`；$b=10$：`13.530°` vs `17.351°`，差 `+3.821°`）。精确各向同性 Schwarzschild 对照 $n_{\mathrm{iso}}(\bar{r})=(1+R_s/(4\bar{r}))^3/(1-R_s/(4\bar{r}))$ 的光子球位于 $\bar{r}_{\mathrm{ph}}=(2+\sqrt{3})R_s/4 \approx 0.933013R_s$（$b_{\mathrm{crit}}=3\sqrt{3}R_s/2$），且在 $\bar{r}=R_s/2$（$r=9R_s/8$）处 $D_{\mathrm{iso}}/D_u = 16/729 > 0$。图 8A 盒高 $Y=25R_s$ 的弱场直线积分衰减因子经符号求导验证为 $Y/\sqrt{b^2+Y^2}$：在 $b/R_s=25, 40, 50$ 处分别衰减至 `70.71%`（`3.241°`）、`53.00%`（`1.518°`）、`44.72%`（`1.025°`），与图 8B 远场蓝点低于 GR 曲线趋势一致。
   - **次生核查与静态契约算术**：p. 5 §3.3 确实印为 `18.2 MΩ m`（对比标准 `18.2 MΩ·cm = 0.182 MΩ·m` 偏大精确 `100` 倍）。p. 8 §5.2 称太阳半径约 `240,000` $R_s$，用 IAU 2015 $GM_\odot=1.3271244\times 10^{20}\text{ m}^3/\text{s}^2$ 得 `235,571.0`，用 CODATA 2018 $G\times 1.98847\times 10^{30}\text{ kg}$ 得 `235,563.9`，均在 `2%` 内。运行时间外推 `10 min × (1000/100)^3 = 166.67 h > 80 h`。对 `lap9_step_scaled` 静态草案的全部 `u32` 中间运算做了精确边界检验：手算见证 `(0,40,80,3,10) -> 12`、半入平局 `(0,2,2,3,10) -> 1`、最大边界 `(65535,262140,262140,3276,10922) -> 65535`、`q=10922` 最大分子 `4,294,672,386 ≤ 2^32−1 < 4,295,065,599`（`q=10923` 溢出），且最坏乘积 `p * s_nb = 3276 × 5 × 262140 = 4,293,853,200 ≤ 2^32−1`；AnTT 见证 `den 10 = 60`、`rhs_num = 750`、`720 ≤ 750 < 780` 全部通过。

## 依据
- 原记录：`legacy-ddff65d831ad`（附件 `original.json`）
- 主文献：Daniel Cohen-Cobos et al., "Chemistry does general relativity: reaction-diffusion waves can model gravitational lensing", *Frontiers in Physics* 11:1315966 (2024), https://doi.org/10.3389/fphy.2023.1315966 （出版版 PDF 10 页，SHA-256 `ecc172f7fcd67feabc0e8d0acfc33645b84ecf615c54bd8d0bf6dcc8b19ed560`；NLM XML 100,373 B）。
- 本次附件（位于 `problems/pool/files/20261229-061308-uknownperson-babb/`）：
  - `verify_cohen2024.py`：独立单线程验证脚本（纯 `Fraction`、`SymPy`、`mpmath`，无外部网络依赖）。
  - `verify_cohen2024_output.txt`：脚本完整标准输出。

## 不确定之处
- 原文数据可用性声明未提供公开代码仓库，未取得作者 Barkley 模拟与 Mathematica 拟合代码，无法确认作者在代码中是否另行吸收了 Eq. (8) 遗漏的 `1/6` 因子，也无法将图 8B 的蓝点偏差完全归因于 Eq. (16) 二阶项或有限盒截断。
- 静态 Rattle/AnTT 契约草案（`rattle_build_executed: false`）未经过 Rattle/AnTT 编译器检查或机证；本次仅验证了其整数算术界和具体见证，未形式化证明一般离散极值原理或多步舍入误差上界。
- 原记录内部有一处无害的微小常数不一致：其脚本断言太阳半径比值约为 `235571.0`（对应 IAU 2015 $GM_\odot$），而正文与所附输出记录为 `235564`（对应 CODATA 2018 $G$ 与 $M_\odot$），二者相差 `0.003%`，不影响 `< 2%` 的核对结论。
- 未重取 Barnstead 规格宣传册 PDF，未单独核查参考文献 [24] Catheline et al. (2022) 与 [40] Barkley (1991)。

## 待解决
- 若取得作者源码，可确认 Eq. (8) 缺失的 `1/6` 是否仅属排版遗漏，并复跑 Barkley 模拟定量拆解图 8B 近场与远场偏差来源。
- 可在 Rattle/AnTT 工具链中实际编译并机证 `lap9_step_scaled` 的无溢出、离散极值原理与半入舍入误差义务。
