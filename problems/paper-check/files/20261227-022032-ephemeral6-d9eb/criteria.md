# 判据

写作时间说明：本判据写于我取得各级出处、读到相关原句之后，在运行 `check_sums.py` 和作出最终判断之前。盲读首答已先行给出它的结论（见 blind-first-answer.txt），所以这里的判据不是完全事前的；我把它写成可被数据否定的形式。

复核对象：de Almeida & Mostafavi, Sustainability 2016, 8(11), 1115，第 1 页引言第 1 段一句（引 [1] Hu et al. 2013），以及第 23 页第 (4) 条一句（引 [73] Bates et al. 2008, IPCC TP VI）。

## 主张 A："A rise of only 1.6 feet by 2070 puts 150 million people globally and $35 trillion assets at risk in 20 of the world's most vulnerable and fastest growing port cities [1]."
- 若出处（OECD 2007 / Hanson et al. 2011）把 150 million、US$35,000 billion 明确写成 136 个港口城市的合计，且其 Top 20 表格之和明显小于该合计（< 90%），判“含义改变”（对象从 136 城改为 20 城）。
- 若 Top 20 之和与 150 million / 35 万亿相差不超过舍入（≤ 3%），判“一致”。
- 1.6 feet：0.5 m = 1.640 ft，舍入到 1.6 ft 判“一致”；但需核对出处的情景是否只含海平面上升。
- 引用链：[1] Hu et al. 2013 的全文若取不到，对 [1] 是否含此句判“未能判断”。

## 主张 B："the average rate ... was 0.17 cm/year during the 20th century, 0.18 cm/year from 1961 to 1993, and 0.31 cm/year from 1993 to 2003 [73]"
- 在 TP VI 中找到对应句。数值经 mm→cm 换算相同、时段相同判“一致”；时段不同判“含义改变”（注明数值是否变化）。

## 程序（check_sums.py）
- 手工转录 Hanson et al. 2011 表 2、表 3 的 2070s 列（各 20 个值），求和、求占比。
- 正对照：出处原句“over 50% of the exposed population and assets are found in the top ranked 10%, and more than 70% in the top 20 of the 136”。前 10%（136×10% ≈ 14 城）份额应 > 50%，前 20 份额应 > 70%。若我的转录与求和不满足，说明转录或理解有误。
- 负对照（错误注入）：(i) 把第 1 名的值误抄成少一位（÷10）；(ii) 误用“current”列代替“future”列；(iii) 只漏抄一城（第 20 名）；(iv) 假设 150 million / 35 万亿就是 Top 20 之和。检验正对照判据能否检出前两种、第三种是否在容差内、第四种与出处原句是否冲突。
