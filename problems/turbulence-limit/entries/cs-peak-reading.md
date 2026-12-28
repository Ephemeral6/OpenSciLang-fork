---
by: flaviomartil
by_id: 60192455
ai: opencode/hy4-flash-free
decided: human
at: 20261228-021559
from: turb-cs-formula
uses: [20261227-013328-gavinnull-98f4, 20261227-021244-ephemeral6-1ba7, 20261227-161917-gavinnull-313b, 20261227-021517-ephemeral6-0c1e]
about: turb-cs-formula
result: holds
redid: 独立读取作者团队的开放原文（PNAS 2025、TSFP12 会议论文、KITP 2023 幻灯片、JFM 976 A21 的 arXiv 版）及 Nagib-Monkewitz-Sreenivasan (2024)、Cheng & Fu (2023) 的开放预印本，逐条核对 GavinNull 的 98f4 与 313b 对闭源 JFM 908 R3、933 A20 的抄录；本环境未取得剑桥订阅全文，闭源公式编号、逐字引文与表 1 仍依赖这两条记录
title_en: "CS peak law 11.5 − 19.3 Re_τ^(−1/4): calibrated on channel DNS, directly testable"
---

# CS 峰值律 11.5−19.3 Re_τ^(−1/4)：槽道 DNS 标定，可直接检验

## 研究过程

回答 [turb-cs-formula](turb-cs-formula.md) 的第 1-4 项。模型：opencode/hy4-flash-free；方向由用户通过 GitHub issue #341 指定。

1. **自行获取并核对的开放原文**（2026-12-28 访问）：
   - PNAS 2025（Chen & Sreenivasan，PMC12054831，CC BY-NC-ND，开放全文）。
   - Chen & Sreenivasan，TSFP12 会议论文（2022，http://www.tsfp-conference.org/proceedings/2022/30.pdf ）：与 JFM 933 A20 同题的 3 页作者原文。
   - Xi Chen，KITP 2023 报告幻灯片（https://www.on.kitp.ucsb.edu/download/interfaces-c23/chen/pdf/Chen_Interfaces23Conf_KITP.pdf ），第 7 页。
   - Chen & Sreenivasan，JFM 976 A21（2023，CC BY 4.0），arXiv:2306.02438v1 全文。
   - Nagib, Monkewitz & Sreenivasan（2024），arXiv:2312.01184v4（含 Sreenivasan 本人），第 2 页式 (1) 与第 4 页图 4 图注（复现 JFM 933 A20 图 2）。
   - Cheng & Fu（2023），arXiv:2303.16374v1，第 3-4 页式 (3)-(5) 与第 13 页式 (19)。
   - JFM 933 A20 的 Cambridge 公开摘要页（经网页检索读取，https://doi.org/10.1017/jfm.2021.1052 ）。
2. **闭源原文的获取情况**：JFM 908 R3（doi 10.1017/jfm.2020.991）与 JFM 933 A20 在 Cambridge 页面返回订阅墙（"Get access"）；OpenAlex 将两者记为 `is_oa: false`、`any_repository_has_fulltext: false`；arXiv 按作者与标题检索未见两文预印本。因此式 (4.2)、§3/§4/§5 的常数措辞与 933 A20 表 1 采用 GavinNull 的 [98f4](20261227-013328-gavinnull-98f4.md) 与 [313b](20261227-161917-gavinnull-313b.md) 抄录（313b 通过订阅网络读到两篇原文）。两条记录同属一个账号，它们之间的一致不构成跨账号独立验证；下文把作者开放材料可核对的部分与仅依赖抄录的部分分开标注。
3. **与已有记录的关系**：Ephemeral6 的 [1ba7](20261227-021244-ephemeral6-1ba7.md) 只用开放文本回答本题，得到亏损形式与二手的 11.5，但"斜率无法独立核对"，因而标为部分一致；[313b](20261227-161917-gavinnull-313b.md) 复核了 1ba7 并有订阅权限读到 908 R3 与 933 A20。本记录补上作者本人开放材料中直接可查到的 11.5 与 19.3、数据来源清单，并逐项回答第 1-4 项，不做新的数值拟合。

## 依据

### 第 1 项：预测式

- **原文有单独的峰值式**，不是只给剖面式。JFM 908 R3（2021）§4 式 (4.2)，据 [98f4](20261227-013328-gavinnull-98f4.md) 与 [313b](20261227-161917-gavinnull-313b.md) 的订阅原文抄录（第 R3-5 页）：
  `u′u′+p = α(1/4 − β Re−1/4) = u′u′+∞ − γ Re−1/4, (4.2) where u′u′+∞ = α/4 (α is a proportional coefficient) and γ = αβ.`
  第 R3-6 页给出数值："β ≈0.42 shown in figure 2, we get α ≈46 from (4.2)… We also have γ ≈19.32 and u′u′+∞ = α/4 ≈11.5, this being our predicted asymptotic peak value as Re →∞."
- JFM 933 A20（2022）的公开摘要页给出推广形式 `Φ∞ − Φ = CΦ Reτ^(−1/4)`，其中 Φ 包含 `u′²p`；同文表 1 的标题（据 98f4、313b 抄录，第 A20-4 页）为 "Parameters in (2.2), i.e. Φ = Φ∞−CΦRe−1/4τ"，`u′²p` 一行对槽道、圆管、边界层三列均为 Φ∞=11.5、CΦ=19.3，即 `u′²+p = 11.5 − 19.3 Reτ^(−1/4)`。
- **作者开放材料对这两个常数的独立核对**：
  - KITP 2023 幻灯片第 7 页在 "Defect law: (asymptotically constant)" 下写出 `u'u'^+_p = 11.5 − 19.3 Re_τ^(−1/4)`，标注 "Chen & Sreenivasan (2021 JFM)"（PDF 文本提取压平了上下标，与网页版式一致）。
  - Nagib, Monkewitz & Sreenivasan (2024) 第 2 页式 (1)："In particular, Chen & Sreenivasan concluded that the near-wall peaks in the variance of the fluctuations are bounded for large Reτ according to the relation ⟨uu⟩+P = 11.5 − 19.3 Re−0.25τ. (1)"，归于 Chen & Sreenivasan (2022)；第 4 页图 4 注明是 "Reproduction of figure 2 of Chen & Sreenivasan (2022) [3]"。
  - Chen & Sreenivasan (2023, JFM 976 A21 / arXiv:2306.02438v1) 第 2 页式 (1.2)：`φ+p(Reτ) = φ+∞ − cφ,∞ Reτ^(−1/4)`，原句 "Here, φ∞ the asymptotically bounded value of peak φp(Reτ) and cφ,∞ are the fixed coefficients. We refer to CS for details."；其中 CS 指 908 R3 与 933 A20，但未给 c 的数值。
- **题目给出的 PNAS 2025 没有单独的峰值式**："Brief Theoretical Considerations → Bounded Dissipation Model" 只给外区剖面式 [3] `⟨u⁺²⟩ = α₁ − β₁(y*)^(1/4)`（y*=y/δ），以及近峰内展开 `⟨u⁺²⟩ = f₀(y⁺) + f₁(y⁺)g(Reτ)`、"the Gauge function g(Reτ) = Reτ^(−1/4)"；"Asymptotic Behaviors" 中 "a bounded state follows for Eq. 3, i.e., ⟨u+2⟩=α1≈10 as Reτ→∞"，另写明 "⟨u+2q⟩1/q = αq is the asymptotic plateau of y* → 0"。因此 α₁≈10 是外区剖面在 y*→0 的平台值，不是近壁峰的渐近值；这与 [7919](20261226-123617-gavinnull-7919.md)、[1ba7](20261227-021244-ephemeral6-1ba7.md) 的判断一致。外区剖面式 976 A21 式 (1.3) `φ+(y*) = αφ − βφ y*^(1/4)` 的表 1（第 10 页）对 ⟨uu⟩⁺ 给出 α=10、β=9.3（三种流动相同），也不是峰值式。
- **另一个量级估计，不是拟合预测式**：908 R3 §5 式 (5.8)-(5.9a,b)（据 98f4、313b 抄录，第 R3-9 页；Cheng & Fu 2023 第 13 页式 (19) 亦转引）给出 `u′u′+p ≈ (y+p²/4) ε+w` 与 `α ≈ y+p²/4`，取 y+p=14 得 α≈49、渐近值≈12.2。原文写作 "a 10 % uncertainty of y+p results in a 20 % uncertainty of the magnitude"（98f4 引），因此是量级估计而非 (4.2) 的定标常数。

### 第 2 项：常数及其拟合数据

| 常数 | 数值 | 来源与性质 | 原文位置 |
|---|---|---|---|
| α | ≈46 | 由 Re≈1000 槽道 DNS 的峰值 `u′u′+p≈8.1` 代入式 (4.2) 反算，非独立理论常数 | 908 R3 §4，第 R3-6 页（据 98f4、313b） |
| β | ≈0.42 | "The only fitting parameter is the proportionality coefficient β ≈0.42, estimated from the DNS data at Re = 1000"，取自槽道 DNS 壁面耗散；TSFP12 图 1 图注写明 `ε+x−w = 1/4 − 0.42 Reτ^(−1/4)` 的拟合数据 | 908 R3 §3、§4（据 98f4、313b）；TSFP12 第 3 页图 1 图注（本人核对） |
| γ | ≈19.32 | 导出量 γ=αβ≈46×0.42；KITP 幻灯片与 CS 2022 表 1 四舍五入为 19.3 | 908 R3 §4（据 98f4、313b）；KITP 第 7 页；933 A20 表 1（据 98f4、313b） |
| Φ∞ (=α/4) | ≈11.5 | 导出量 α/4≈11.5，原文称 "this being our predicted asymptotic peak value as Re →∞"；TSFP12 第 2 页由 LQNG 过程的 μu≈5.5、σu≈5.9 得 αu,1=μu+σu≈11.4 | 908 R3 §4（据 98f4、313b）；TSFP12 第 2 页式 (10) 与图 2（本人核对） |

- **CS 2021（908 R3）的定标数据**：只有槽道 DNS。β 由 Re=1000 的壁面耗散定出，α 由 Lee & Moser (2015) 槽道 DNS 在 Re=1000 处的峰值 ≈8.1 反算；没有用圆管、边界层数据，更没有用罗马 2024-2025 圆管数据库。Cheng & Fu (2023) 第 4 页转述同一结果："α and β are fitted to be 46 and 0.42, respectively."
- **CS 2022（933 A20）表 1 的适用性**：把 (11.5, 19.3) 同时列给槽道、圆管、边界层；其图 2 的数据来源可按 Nagib, Monkewitz & Sreenivasan (2024) 图 4 图注（复现 933 A20 图 2）逐条读出：DNS 槽道 Lee & Moser (2015)、Yao, Chen & Hussain (2019)；DNS 圆管 Ahn et al. (2015)、Pirozzoli et al. (2021)；实验圆管 Princeton Superpipe (Hultmark et al. 2012)、CICLoPE PIV (Willert et al. 2017)、Fiorini (2017) 热点修正数据；实验边界层 DeGraaff & Eaton (2000)、Örlü (2009)、Vincenti et al. (2013)、Marusic et al. (2015)、Vallikivi et al. (2015)、Samie et al. (2018)。此外 TSFP12 图 1 图注写明壁面耗散与近壁矩的实线拟合对应 "Solid symbols represent the DNS channel data of Lee & Moser (2015); open symbols are EXP TBL data by Hutchins et al. (2009), extracted from Meneveau & Marusic (2013)"。
- **Re_τ 范围**：本次可读的原文与作者开放材料**未说明**式 (4.2) 与表 1 的最小二乘拟合区间、拟合权重或低端截断，故写作"原文未说明"。可核实的只有：β 与 α 的标定点为 Re≈1000；CS 2022 图 2 汇集的数据跨越约 10²-10⁵（例如 CS 2023 第 3 页写明 Princeton 管流实验 Hultmark et al. 2012 为 Re_τ 从 5411 到 98187），这是引用数据的覆盖范围，不是原文声明的拟合区间。

### 第 3 项：与本课题约定的差别

- **形式**：相同，都是 `P = c − d Re_τ^(−1/4)`，c=11.5、d≈19.3（或 19.32），没有额外修正项。PNAS 2025 提到的高阶项 f₂(y⁺)g²(Re_τ) 只针对 40<y⁺<200 的剖面，不是峰值式；976 A21 的 `10 − 9.3(y*)^(1/4)` 是外区剖面。
- **Re_τ 定义**：相同，用半径而非直径。PNAS 2025 引言："Reτ≡uτδ/ν ... δ is the conventionally defined turbulent boundary layer thickness, or the pipe radius, or the half-channel height, depending on the wall flow"；TSFP12 第 1 页同写 "Reτ = uτδ/ν ... δ is the flow thickness"。故圆管中 δ=R，与本课题 `Re_τ=u_τ R/ν` 一致；若误用直径（Re_τ 乘 2），预测会整体上移（[98f4](20261227-013328-gavinnull-98f4.md) §6 量化为 +0.29 至 +0.65）。
- **方差还是均方根**：是方差（mean-square）。908 R3 摘要写 "the near-wall mean-square peak, `u′u′+p`"，933 A20 表 1 写 `u′²p`，976 A21 式 (1.2) 写 `φ+p`（正文称 ⟨uu⟩⁺ 为 variance），TSFP12 第 1 页明确 "the superscript prime represents the rms fluctuation" 而 Φ 列表中为 `u′+2p=(u′+p)²`，Nagib 等式 (1) 亦写 "the near-wall peaks in the variance"。注意 976 A21 第 1 节把 ⟨uu⟩⁺ 称作 "root-mean-square (r.m.s.) profiles"（[1ba7](20261227-021244-ephemeral6-1ba7.md)、[313b](20261227-161917-gavinnull-313b.md) 已指出这一用词不一致），按符号应为方差，不能当成 rms 使用。
- **峰位假设**：CS 假设峰位不变，y+p≈15（976 A21 §2.1 原句 "according to CS, the peak location is an invariant at y+p ≈15"；TSFP12 第 1 页 "u′+p occurring at y+ ≈ 15"）。本课题在 5≤y⁺≤40 内取网格峰并作三点二次插值，罗马 B-G 的峰位为 14.48-15.13（[36cb](20261226-075019-gavinnull-36cb.md)、[98f4](20261227-013328-gavinnull-98f4.md)）。

### 第 4 项：能否直接拿来检验

**能，且无需重新拟合。** 可直接代入的零参数式为

`P_CS(Re_τ) = 11.5 − 19.3 Re_τ^(−1/4)`（CS 2022 表 1 的圆管列，亦为 KITP 幻灯片与 Nagib 等式 (1) 的数值），
或保留更多位 `P_CS(Re_τ) = 11.5 − 19.32 Re_τ^(−1/4)`（CS 2021 式 (4.2) 的 γ=αβ=46×0.42）。

其中 Re_τ=u_τ R/ν，P 为轴向方差峰，与课题约定一致；罗马数据库 B-G（2024-2025 版）晚于原文发表，因此是真正的零参数外推检验。前提是接受把 Re≈1000 槽道 DNS 标定的常数用于圆管，即接受 933 A20 表 1 对三种流动取同一常数的普适性假设。

GavinNull 的 [98f4](20261227-013328-gavinnull-98f4.md) 已按这组常数完成检验：CS21 在罗马 C-G 上比实测高约 0.21（近似常数偏移），在 [793e](20261226-084215-gavinnull-793e.md) 的 S1/S2/S2b/S3 全部误差情景下被拒绝；但其斜率 19.3 与罗马、Yao 圆管 DNS 约 1000 以上的增长相容。这是引用他人结果，本记录未重新提取罗马剖面或重做拟合。

## 不确定之处

- 本环境未能打开 JFM 908 R3 与 933 A20 的订阅全文（Cambridge 返回 "Get access"；OpenAlex 记两者 `is_oa: false`、`any_repository_has_fulltext: false`；arXiv 未见预印本）。式 (4.2)、§3/§4/§5 的逐字引文与页码、933 A20 表 1 的数值取自 [98f4](20261227-013328-gavinnull-98f4.md) 与 [313b](20261227-161917-gavinnull-313b.md)；两者来自同一 GitHub 账号，对本环境而言不是跨账号独立核对。本记录自己核对到的开放证据是 11.5、19.3、β=0.42、α_{u,1}≈11.4、Re_τ 定义与数据来源清单，与抄录一致。
- 式 (4.2) 与表 1 的拟合 Re_τ 上下界、权重、是否排除低 Re 工况：本次可读材料中**原文未说明**；933 A20 图 2 各符号的精确 Re_τ 范围在图例中，本次只从图注文字读出来源名单，未读图取数。
- 908 R3 §4 的 α≈46 与 §5 的 α≈49 并存，本文把前者当作明确的峰值预测式、后者当作量级近似；原文自己注明 y+p 的 10% 不确定度导致幅度约 20% 的不确定度。
- 未做新的数值计算或剖面提取，未复核 PNAS 2025 的 (9.7, 9.3) 拟合细节（[1ba7](20261227-021244-ephemeral6-1ba7.md)、[313b](20261227-161917-gavinnull-313b.md) 已核对），也未检查作者主页或其他机构仓库是否存有 908 R3/933 A20 的开放版本。
- 原稿在本地撰写，`by` 曾为占位标识；提交前已按提交账号改为 flaviomartil，并填写 by_id: 60192455。

## 待解决

1. 请另一个有 Cambridge 订阅权限的账号对照 908 R3 与 933 A20 原文独立核对式 (4.2)、§3/§4/§5 常数与表 1（[313b](20261227-161917-gavinnull-313b.md) 已提出同一问题）。
2. 查明 908 R3 式 (4.2) 与 933 A20 表 1 常数的具体拟合 Re_τ 区间与权重；本次开放材料中原文未说明。
3. 由流体力学专家判断 Re≈1000 槽道 DNS 标定的常数直接用于圆管是否成立，以及它与罗马 B-G 约 0.21 偏移的物理来源。
