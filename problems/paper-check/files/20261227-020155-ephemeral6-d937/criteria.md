# 判据（运行检查程序之前写下）

被验证记录：20261226-084343-gavinnull-74bb（GavinNull），对象是 Wang 等 Universe 12 (2026) 209 表 A2 的 "Vc (MHz)"、"BW (MHz)"、"BW/Vc" 三列。

记印数为 x（"Vc"列）、y（"BW"列）、r（"BW/Vc"列），都按 0.01 印出，各取 ±0.005 区间。

读法 A（按表头）：νc = x，BW = y，r 应 ≈ y/x。
读法 B（两 MHz 列互换）：νc = y，BW = x，r 应 ≈ x/y。
读法 C（MHz 表头无误、比值列实为 Vc/BW）：νc = x，BW = y，r 应 ≈ x/y。

1. 比值：区间 [x±0.005]/[y±0.005]（或其倒数）与 [r±0.005] 相交 → 该行比值相容。
2. 频段：L = νc − BW/2、H = νc + BW/2 都在 [704, 4032] MHz 内（容差 0.0075 MHz）→ 该行频段相容。
3. 新增、与被验证记录不同的两项独立检验（论文自身陈述）：
   a. §3.1.2：“Events with smaller f_BW values are classified as apparently spectrally concentrated, while events with substantially larger f_BW values are classified as broadband.” 若 f_BW = r（读法 A、B），broadband 的 r 应整体大于 ASC；若读法 C 成立，f_BW = 1/r，broadband 的 r 应整体小于 ASC。以 broadband 最小 r 与 ASC 最大 r 的大小关系（以及两组中位数）判断方向。
   b. §3.1.5：IP-ASC 的相对带宽 “concentrated at larger relative bandwidth values”。读法 A、B 下 IP-ASC 的 r 中位数应大于 MP-ASC；读法 C 下应小于。
4. 照录核对：MP-ASC 的 α_app 范围应为 −4.56 至 1.45（§3.2.2），组别计数应为 335/17/18/2（表 1），用以检查解析无误；这一项与列互换无关。
5. 与被验证记录比较：各组读法 A、B 的比值/频段/两项计数、越界行数、两可行编号、读法 B 的 L/H 范围全部相同 → 一致。
6. 正对照：图 2 示例 ν5 = 912、ν95 = 2184 → BW = 1272、νc = 1548、f = 0.82；按读法 B 的排列 (x, y, r) = (1272, 1548, 0.82) 须相容，按读法 A 须不相容。
   负对照（错误注入）：在已判读法 B 全部相容的表中，把随机 10 行（种子固定）的 x、y 再互换一次，读法 B 的检查须恰好检出这 10 行中比值不为 1.00 的那些行。
7. 结论只针对刊印表格与论文定义、文字之间的一致性，不判断原始测量或作者程序中错在何处。
