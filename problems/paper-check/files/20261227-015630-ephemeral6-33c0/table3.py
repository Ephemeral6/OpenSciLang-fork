# Moodie et al., Energies 2021, 14, 2370：表 3、表 4 与第 4.1–4.3 节文字陈述的一致性检查
# 数值抄自出版社 HTML 全文表 3、表 4（单位：吨；STB）。只依赖标准库。
import sys
T3 = {  # 模型: (超临界, 油中, 水中, 合计) 单位 t
 "BC":(8.98e5,1.88e6,2.61e5,3.04e6),"C1":(1.28e6,1.24e6,2.79e5,2.80e6),"C2":(1.37e6,1.24e6,3.24e5,2.94e6),
 "C3":(1.18e6,1.41e6,2.80e5,2.87e6),"C4":(1.35e6,1.27e6,2.89e5,2.90e6),"C5":(1.08e6,1.63e6,3.18e5,3.03e6),
 "C6":(1.16e6,1.54e6,2.81e5,2.99e6),"C7":(1.28e6,1.48e6,2.77e5,3.04e6),"C8":(7.30e5,2.05e6,2.97e5,3.08e6),
 "C9":(9.46e5,1.89e6,2.66e5,3.10e6),"C10":(1.03e6,1.83e6,2.50e5,3.11e6),"C11":(5.14e5,2.22e6,2.75e5,3.01e6),
 "C12":(7.27e5,2.17e6,2.53e5,3.15e6),"C13":(7.48e5,2.06e6,2.69e5,3.08e6),"C14":(2.84e5,2.34e6,2.28e5,2.85e6),
 "C15":(5.08e5,2.43e6,2.52e5,3.19e6),"C16":(5.77e5,2.11e6,2.22e5,2.91e6)}
PCT = {"BC":(30,62,9),"C1":(46,44,10),"C2":(47,42,11),"C3":(41,49,10),"C4":(46,44,10),"C5":(36,54,10),
 "C6":(39,52,9),"C7":(42,49,9),"C8":(24,67,10),"C9":(31,61,9),"C10":(33,59,8),"C11":(17,74,9),
 "C12":(23,69,8),"C13":(24,67,9),"C14":(10,82,8),"C15":(16,76,8),"C16":(20,73,8)}
T4 = {"BC":(2.16e7,0),"C1":(2.68e7,5.14e6),"C2":(2.57e7,4.08e6),"C3":(2.32e7,1.59e6),"C4":(2.77e7,6.03e6),
 "C5":(2.20e7,3.56e5),"C6":(2.04e7,-1.23e6),"C7":(2.60e7,4.39e6),"C8":(1.89e7,-2.77e6),"C9":(1.77e7,-3.96e6),
 "C10":(2.30e7,1.38e6),"C11":(2.63e7,4.69e6),"C12":(2.90e7,7.40e6),"C13":(2.26e7,9.84e5),"C14":(2.60e7,4.33e6),
 "C15":(1.51e7,-6.54e6),"C16":(1.75e7,-4.17e6)}

def check(t3, pct, t4, label):
    out = []
    # A. 内部算术（判据：三相之和与合计相差 ≤ 0.6%，即三位有效数字舍入可容许范围；百分比相差 ≤ 0.6 个百分点）
    bad_sum = [m for m,(a,b,c,t) in t3.items() if abs(a+b+c-t)/t > 0.006]
    bad_pct = [m for m,(a,b,c,t) in t3.items() if any(abs(100*x/t-p) > 0.6 for x,p in zip((a,b,c),pct[m]))]
    # 表 4：delta 与 (总量 − BC) 相差不超过两者舍入半宽之和 0.005e7*2
    bad_d = [m for m,(o,d) in t4.items() if abs((o - t4["BC"][0]) - d) > 0.1e6 + 1e-6]
    out.append(("A1 三相之和=合计", not bad_sum, bad_sum))
    out.append(("A2 百分比可由吨数复算", not bad_pct, bad_pct))
    out.append(("A3 表4 差值=总量−BC", not bad_d, bad_d))
    tot = {m:v[3] for m,v in t3.items()}
    mx = max(tot.values())
    # B. 文字陈述
    above = sorted([m for m in tot if tot[m] > tot["BC"]], key=lambda m:-tot[m])
    out.append(("S1 §4.1 'BC 预测的储存 CO2 质量最大'", tot["BC"] >= mx, f"BC={tot['BC']:.3g}; 高于 BC: {above}"))
    for i,name in enumerate(("超临界","油中","水中")):
        best = max(t3, key=lambda m:t3[m][i])
        out.append((f"S1' BC 在{name}一相最大", best=="BC", f"最大为 {best} {t3[best][i]:.3g}"))
    out.append(("S2 §4.1 总量在 2.8–3.2 Mt", 2.75e6 <= min(tot.values()) and mx < 3.25e6, (min(tot.values()), mx)))
    oil = [v[1] for v in t3.values()]
    out.append(("S3 §4.1 油中 1.2–2.4 Mt", 1.15e6 <= min(oil) and max(oil) < 2.45e6, (min(oil), max(oil))))
    out.append(("S4 §4.1 C1 超临界 46%、油 44%", pct["C1"][:2]==(46,44), pct["C1"]))
    out.append(("S5 §4.1 C14 超临界 10%、油 82%", pct["C14"][:2]==(10,82), pct["C14"]))
    wfr = {m:100*v[2]/v[3] for m,v in t3.items()}
    out.append(("S6 §4.1 水中占比 8%–10%（按表 3 百分比列）", all(8<=pct[m][2]<=10 for m in pct),
                f"表列范围 {min(p[2] for p in pct.values())}–{max(p[2] for p in pct.values())}%；复算 {min(wfr.values()):.2f}–{max(wfr.values()):.2f}%"))
    oilp = {m:v[0] for m,v in t4.items()}
    seq = [oilp[f"C{i}"] for i in range(1,10)]
    ups = [f"C{i+2}" for i in range(8) if seq[i+1] > seq[i]]
    out.append(("S7 §4.2 C1–C9 产油递减，例外 C4、C7", ups==["C4","C7"], ups))
    rank = sorted(oilp, key=lambda m:oilp[m]); 
    lo, hi = min(oilp.values()), max(oilp.values()); mid = (lo+hi)/2
    out.append(("S8 §4.2 BC 产油位于范围中部（距区间中点不超过全距的 10%）", abs(oilp["BC"]-mid) <= 0.1*(hi-lo),
                f"范围 {lo:.3g}–{hi:.3g}，中点 {mid:.4g}，BC {oilp['BC']:.3g}；按排名为升序第 {rank.index('BC')+1}/17"))
    out.append(("S9 §4.2 最低流动性(C15,C16)产油最低", set(rank[:2])=={"C15","C16"}, rank[:3]))
    out.append(("S10 §4.3 C15、C16 储存 CO2 少于 C1、C2（按合计）",
                max(tot["C15"],tot["C16"]) < min(tot["C1"],tot["C2"]), {m:tot[m] for m in ("C1","C2","C15","C16")}))
    sc = {m:v[0] for m,v in t3.items()}
    out.append(("S10' 同上（按超临界相）", max(sc["C15"],sc["C16"]) < min(sc["C1"],sc["C2"]), {m:sc[m] for m in ("C1","C2","C15","C16")}))
    out.append(("S11 §5 最高流动性(C1)总储存量较低（C1 为最小）", tot["C1"]==min(tot.values()), min(tot,key=tot.get)))
    print(f"== {label} ==")
    for k,ok,info in out: print(("通过 " if ok else "不成立 ")+k, "|", info)
    return {k:ok for k,ok,_ in out}

if __name__ == "__main__":
    r = check(T3, PCT, T4, "原表")
    # 负对照（错误注入）：检查程序能否检出人为改动
    import copy
    t = copy.deepcopy(T3); t["C5"] = (1.08e6,1.63e6,3.18e5,3.30e6)           # 改合计
    r1 = check(t, PCT, T4, "注入1：C5 合计改为 3.30e6")
    t = copy.deepcopy(T3); t["BC"] = (8.98e5,2.04e6,2.61e5,3.20e6)          # 若 BC 确为最大
    p = copy.deepcopy(PCT); p["BC"] = (28,64,8)
    r2 = check(t, p, T4, "注入2：假设 BC 合计 3.20e6（油中 2.04e6）")
    d = copy.deepcopy(T4); d["C6"] = (2.04e7, 1.23e6)                     # 差值符号错
    r3 = check(T3, PCT, d, "注入3：表4 C6 差值符号取反")
    print("\n汇总：注入1 被 A1/A2 检出:", (not r1["A1 三相之和=合计"]) and (not r1["A2 百分比可由吨数复算"]),
          "| 注入2 使 S1 通过:", r2["S1 §4.1 'BC 预测的储存 CO2 质量最大'"],
          "| 注入3 被 A3 检出:", not r3["A3 表4 差值=总量−BC"])
